"""Background pre-rendering of a whole series of scans.

The first pass through a series is limited by render time, so playing a long
day back smoothly means warming the figure cache first. A job renders every
frame with one fixed set of parameters and reports progress, so the page can
show a progress bar while the user keeps browsing.

There are two backends:

``thread``
    Renders in this process. Simple and always available, but renders go
    through ``plotting.render_sweep``, which is serialised by its own lock,
    so frames are rendered strictly one at a time. A job never competes with
    an interactive request; it yields the lock between frames.

``slurm``
    Submits an array job to the LOTUS batch cluster (see ``batch.py``), which
    renders many frames at once and leaves the web process free. Worth it for
    anything longer than a handful of frames, and it is the only way to
    pre-render the field sets the server refuses for want of memory, since a
    task gets its own allocation.

Both report through the same ``PrerenderJob``, so the routes and the page do
not know which one ran.
"""

from __future__ import annotations

import threading
import time
import uuid
from dataclasses import dataclass, field
from typing import Optional

from . import batch
from .config import PRERENDER_BACKEND
from .plotting import RenderError, render_sweep, sweep_inventory

#: Finished jobs are kept this long so the page can read the final state.
_RETAIN_SECONDS = 900

#: At most this many jobs at once, to bound the work a page can start. A
#: thread job occupies the render lock for its whole run, so only a couple
#: are tolerable; a batch job costs this process nothing while it waits.
_MAX_ACTIVE = 2
_MAX_ACTIVE_SLURM = 8

#: How often a running batch job is chased up with the scheduler. Progress
#: itself is counted from the filesystem on every poll, which is cheap; this
#: is only needed to notice a job that died without finishing its frames.
_SLURM_POLL_SECONDS = 6.0


def choose_backend() -> str:
    """Which backend a new job will use."""
    if PRERENDER_BACKEND == "thread":
        return "thread"
    if PRERENDER_BACKEND == "slurm":
        return "slurm"
    return "slurm" if batch.available() else "thread"


@dataclass
class PrerenderJob:
    """State of one pre-render run."""

    id: str
    key: str
    total: int
    done: int = 0
    failed: int = 0
    status: str = "running"        # running | finished | cancelled | error
    message: str = ""
    started: float = field(default_factory=time.time)
    finished: Optional[float] = None
    backend: str = "thread"
    slurm_id: Optional[str] = None
    n_tasks: int = 1
    _cancel: threading.Event = field(default_factory=threading.Event)
    _checked: float = 0.0          # when the scheduler was last asked

    def as_dict(self) -> dict:
        elapsed = (self.finished or time.time()) - self.started
        rate = self.done / elapsed if elapsed > 0 and self.done else 0.0
        remaining = self.total - self.done
        return {
            "id": self.id,
            "total": self.total,
            "done": self.done,
            "failed": self.failed,
            "status": self.status,
            "message": self.message,
            "percent": round(100.0 * self.done / self.total, 1) if self.total else 0.0,
            "elapsed_s": round(elapsed, 1),
            "eta_s": round(remaining / rate, 0) if rate > 0 and remaining else 0,
            "backend": self.backend,
            "slurm_id": self.slurm_id,
            "n_tasks": self.n_tasks,
            "where": (
                f"LOTUS job {self.slurm_id}, {self.n_tasks} task"
                f"{'s' if self.n_tasks != 1 else ''}"
                if self.backend == "slurm" and self.slurm_id
                else "this server"
            ),
        }


_jobs: dict = {}
_jobs_lock = threading.Lock()


def _reap_locked() -> None:
    cutoff = time.time() - _RETAIN_SECONDS
    for job_id in [
        j.id for j in _jobs.values()
        if j.finished is not None and j.finished < cutoff
    ]:
        _jobs.pop(job_id, None)
    # Old batch job directories are kept a while for their task logs, but
    # not forever. Doing it here means it happens whenever jobs are started,
    # without a timer of its own.
    try:
        batch.prune()
    except Exception:                               # noqa: BLE001
        pass            # housekeeping must never stop a job from starting


def active_jobs() -> list:
    with _jobs_lock:
        return [j for j in _jobs.values() if j.status == "running"]


def get_job(job_id: str) -> Optional[PrerenderJob]:
    with _jobs_lock:
        job = _jobs.get(job_id)
    if job is None:
        job = _adopt(job_id)
    if job is not None and job.backend == "slurm" and job.status == "running":
        _refresh_slurm(job)
    return job


def _adopt(job_id: str) -> Optional[PrerenderJob]:
    """Rebuild a batch job this process never started, from its directory.

    The web process does not outlive its jobs. On a shared machine it is
    killed or restarted often, and a LOTUS job carries on rendering into the
    shared figure cache regardless - so without this the work still happens
    but the page loses sight of it: the progress bar freezes, the status poll
    404s, and the user reasonably concludes nothing was pre-rendered. Only
    batch jobs can be adopted; a thread job died with the process that ran it.
    """
    spec = batch.load_job(job_id)
    if spec is None or not spec.get("slurm_id"):
        return None
    job = PrerenderJob(
        id=job_id,
        key=spec.get("key", ""),
        total=len(spec.get("frames", [])),
        backend="slurm",
        slurm_id=spec["slurm_id"],
        n_tasks=int(spec.get("n_tasks", 1)),
        started=float(spec.get("submitted") or time.time()),
    )

    done = spec.get("finished")
    if done:
        # It ran to completion under some earlier process. Its markers are
        # gone, so take the counts it recorded rather than letting
        # _refresh_slurm count zero and call a finished job a failure.
        job.done = int(done.get("done", job.total))
        job.failed = int(done.get("failed", 0))
        job.status = "finished"
        job.finished = float(done.get("at") or time.time())
        job.message = (
            f"All {job.total} scans cached."
            if not job.failed else
            f"{job.total - job.failed} of {job.total} scans rendered; "
            f"{job.failed} failed."
        )

    with _jobs_lock:
        # Another request may have adopted it while we were reading.
        return _jobs.setdefault(job_id, job)


def _refresh_slurm(job: PrerenderJob) -> None:
    """Bring a batch job's state up to date.

    Counting markers is cheap, so it happens on every poll. Asking the
    scheduler is not, so it happens only every few seconds - and only to
    catch the case where the job stopped without finishing its frames,
    which the markers alone cannot distinguish from "still going".
    """
    job.done, job.failed = batch.progress(job.id)

    if job.done >= job.total:
        job.status = "finished"
        job.finished = time.time()
        job.message = (
            f"All {job.total} scans cached."
            if not job.failed else
            f"{job.total - job.failed} of {job.total} scans rendered; "
            f"{job.failed} failed. {batch.first_error(job.id)}"
        )
        batch.cleanup(job.id)
        return

    now = time.time()
    if now - job._checked < _SLURM_POLL_SECONDS:
        return
    job._checked = now

    state = batch.state(job.slurm_id) if job.slurm_id else None
    if state is None or not batch.is_terminal(state):
        # Set the message on every refresh rather than only when it is
        # empty: a note left over from submission or queueing would
        # otherwise sit there claiming the job was waiting for nodes while
        # the frame count beside it climbed.
        job.message = (
            "Queued on LOTUS, waiting for nodes."
            if state == "PENDING" and not job.done else ""
        )
        return

    # The scheduler says it is over, but the frames are not all accounted
    # for, so something went wrong on the nodes.
    job.finished = now
    if state == "CANCELLED":
        job.status = "cancelled"
        job.message = f"Cancelled after {job.done} of {job.total} scans."
    else:
        job.status = "error"
        detail = batch.first_error(job.id) or batch.log_tail(job.id, 3)
        job.message = (
            f"LOTUS job {job.slurm_id} ended {state} after {job.done} of "
            f"{job.total} frames. {detail}".strip()
        )


def find_job_by_key(key: str) -> Optional[PrerenderJob]:
    with _jobs_lock:
        for job in _jobs.values():
            if job.key == key and job.status == "running":
                return job
        known = set(_jobs)

    # Nothing in memory: a job for these settings may still be running on
    # the cluster from before this process started. Adopting it is better
    # than submitting a duplicate of work already queued.
    for job_id in batch.live_job_ids():
        if job_id in known:
            continue
        spec = batch.load_job(job_id)
        if not spec or spec.get("key") != key:
            continue
        job = get_job(job_id)
        if job is not None and job.status == "running":
            return job
    return None


def cancel_job(job_id: str) -> bool:
    job = get_job(job_id)
    if job is None or job.status != "running":
        return False
    job._cancel.set()
    if job.backend == "slurm":
        # The marker tells tasks already running to stop at the next frame
        # boundary, so part-rendered work is kept; scancel takes care of the
        # ones still queued.
        batch.request_cancel(job.id)
        if job.slurm_id:
            batch.scancel(job.slurm_id)
        job.status = "cancelled"
        job.finished = time.time()
        job.done, job.failed = batch.progress(job.id)
        job.message = f"Cancelled after {job.done} of {job.total} scans."
    return True


def start_job(key: str, targets: list, render_kwargs: dict) -> PrerenderJob:
    """Begin rendering ``targets`` in the background.

    ``targets`` is a list of ``(path, scan_type)`` pairs, one per scan.
    Whoever renders a target also renders every sweep inside it. If a job for
    the same ``key`` is already running it is returned unchanged rather than
    duplicated.
    """
    existing = find_job_by_key(key)
    if existing is not None:
        return existing

    backend = choose_backend()
    limit = _MAX_ACTIVE_SLURM if backend == "slurm" else _MAX_ACTIVE

    with _jobs_lock:
        _reap_locked()
        running = [j for j in _jobs.values() if j.status == "running"]
        if len(running) >= limit:
            job = PrerenderJob(id=uuid.uuid4().hex[:12], key=key,
                               total=len(targets), backend=backend)
            job.status = "error"
            job.message = (
                f"{len(running)} pre-render jobs are already running. "
                f"Wait for one to finish or cancel it."
            )
            job.finished = time.time()
            _jobs[job.id] = job
            return job

        job = PrerenderJob(id=uuid.uuid4().hex[:12], key=key,
                           total=len(targets), backend=backend)
        _jobs[job.id] = job

    if backend == "slurm":
        try:
            job.slurm_id, job.n_tasks = batch.submit(
                job.id, targets, render_kwargs, key
            )
            job.message = (
                f"Submitted to LOTUS as job {job.slurm_id} "
                f"({job.n_tasks} task{'s' if job.n_tasks != 1 else ''})."
            )
            return job
        except Exception as exc:                    # noqa: BLE001
            # Falling back keeps the button working on a host with no
            # scheduler, or when the queue rejects the job; it is slower,
            # not broken.
            job.backend = "thread"
            job.message = f"LOTUS unavailable ({exc}); rendering here instead."

    thread = threading.Thread(
        target=_run_job, args=(job, targets, render_kwargs),
        name=f"prerender-{job.id}", daemon=True,
    )
    thread.start()
    return job


def _run_job(job: PrerenderJob, targets: list, render_kwargs: dict) -> None:
    try:
        for path, scan_type in targets:
            if job._cancel.is_set():
                job.status = "cancelled"
                job.message = f"Cancelled after {job.done} of {job.total} scans."
                break
            try:
                # Sweeps expanded here for the same reason the batch worker
                # does it: counting them costs a file open, which belongs
                # with the render and not in the request that started it.
                n_sweeps = max(1, sweep_inventory(path)["n_sweeps"])
                for sweep in range(n_sweeps):
                    if job._cancel.is_set():
                        break
                    render_sweep(path, scan_type=scan_type, sweep=sweep,
                                 **render_kwargs)
            except RenderError as exc:
                job.failed += 1
                if not job.message:
                    job.message = str(exc).splitlines()[0]
            except Exception as exc:  # noqa: BLE001 - one bad file must not stop the run
                job.failed += 1
                if not job.message:
                    job.message = f"{type(exc).__name__}: {exc}"
            job.done += 1
        else:
            job.status = "finished"
            if job.failed:
                job.message = (
                    f"{job.total - job.failed} of {job.total} scans rendered; "
                    f"{job.failed} failed."
                )
            else:
                job.message = f"All {job.total} scans cached."
    except Exception as exc:  # noqa: BLE001
        job.status = "error"
        job.message = f"{type(exc).__name__}: {exc}"
    finally:
        job.finished = time.time()
