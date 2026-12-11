"""Export a time series of rendered scans as an MP4.

The scan page's time slider steps through a series by swapping server-rendered
PNGs. This turns the same series, at the same settings, into a movie file.

Rendering a cold frame takes a second or two, so a couple of hundred frames is
minutes of work - too long to hold a request open. Export therefore runs as a
background job with the same shape as a pre-render: start it, poll it, then
download the result. Frames already in the figure cache come back immediately,
so an export straight after a pre-render is quick.

Frames are fed to ffmpeg over a pipe rather than written out as numbered PNGs,
so a long series needs no scratch space beyond the finished MP4.
"""

from __future__ import annotations

import os
import queue
import shutil
import subprocess
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .plotting import RenderError, render_sweep

#: Finished movies are kept this long before being deleted, so a user who
#: starts an export, wanders off and comes back still finds it.
_RETAIN_SECONDS = 6 * 3600

#: Exports are heavier than a pre-render (they hold a frame in memory and an
#: encoder open), so fewer run at once.
_MAX_ACTIVE = 2

#: Beyond this a movie stops being something to watch in a browser, and the
#: export is long enough that it should be a deliberate choice.
MAX_FRAMES = 2000

_jobs: dict = {}
_jobs_lock = threading.Lock()


def ffmpeg_path() -> Optional[str]:
    """The ffmpeg binary, or None.

    Conda puts it in the base environment rather than the activated one, so
    it is often missing from PATH even though it is installed; look there
    before giving up.
    """
    found = shutil.which("ffmpeg")
    if found:
        return found
    candidates = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        candidates.append(Path(prefix).parent.parent / "bin" / "ffmpeg")
        candidates.append(Path(prefix) / "bin" / "ffmpeg")
    candidates.append(Path.home() / "miniforge3" / "bin" / "ffmpeg")
    candidates.append(Path.home() / "anaconda3" / "bin" / "ffmpeg")
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    return None


def available() -> bool:
    return ffmpeg_path() is not None


@dataclass
class MovieJob:
    """State of one export."""

    id: str
    key: str
    total: int
    name: str = "movie.mp4"
    done: int = 0
    failed: int = 0
    status: str = "running"        # running | finished | cancelled | error
    message: str = ""
    path: Optional[str] = None
    started: float = field(default_factory=time.time)
    finished: Optional[float] = None
    _cancel: threading.Event = field(default_factory=threading.Event)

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
            "name": self.name,
            "percent": (round(100.0 * self.done / self.total, 1)
                        if self.total else 0.0),
            "elapsed_s": round(elapsed, 1),
            "eta_s": round(remaining / rate, 0) if rate > 0 and remaining else 0,
            "size_mb": (round(os.path.getsize(self.path) / 1e6, 1)
                        if self.path and os.path.exists(self.path) else None),
        }


def _reap_locked() -> None:
    cutoff = time.time() - _RETAIN_SECONDS
    for job_id in [
        j.id for j in _jobs.values()
        if j.finished is not None and j.finished < cutoff
    ]:
        job = _jobs.pop(job_id, None)
        if job is not None and job.path:
            try:
                os.unlink(job.path)
            except OSError:
                pass


def get_job(job_id: str) -> Optional[MovieJob]:
    with _jobs_lock:
        _reap_locked()
        return _jobs.get(job_id)


def find_job_by_key(key: str) -> Optional[MovieJob]:
    with _jobs_lock:
        _reap_locked()
        for job in _jobs.values():
            if job.key == key and job.status in ("running", "finished"):
                return job
    return None


def cancel_job(job_id: str) -> bool:
    job = get_job(job_id)
    if job is None:
        return False
    job._cancel.set()
    return True


def start_job(key: str, targets: list, render_kwargs: dict,
              out_dir: Path, name: str, fps: float = 4.0) -> MovieJob:
    """Begin encoding ``targets`` into an MP4 in the background.

    ``targets`` is a list of ``(path, scan_type)`` pairs in playback order.
    An export already running or finished for the same ``key`` is returned
    rather than repeated, so a double click does not encode twice.
    """
    existing = find_job_by_key(key)
    if existing is not None:
        return existing

    with _jobs_lock:
        _reap_locked()
        running = [j for j in _jobs.values() if j.status == "running"]
        job = MovieJob(id=uuid.uuid4().hex[:12], key=key,
                       total=len(targets), name=name)
        if not available():
            job.status = "error"
            job.message = ("ffmpeg was not found, so MP4 export is "
                           "unavailable on this server.")
            job.finished = time.time()
        elif len(running) >= _MAX_ACTIVE:
            job.status = "error"
            job.message = (f"{len(running)} export{'s' if len(running) != 1 else ''} "
                           f"already running. Wait or cancel one.")
            job.finished = time.time()
        elif not targets:
            job.status = "error"
            job.message = "No renderable scans in this series."
            job.finished = time.time()
        elif len(targets) > MAX_FRAMES:
            job.status = "error"
            job.message = (f"{len(targets)} frames is more than the "
                           f"{MAX_FRAMES}-frame limit. Narrow the series first.")
            job.finished = time.time()
        _jobs[job.id] = job
        if job.status != "running":
            return job

    thread = threading.Thread(
        target=_run_job, args=(job, targets, render_kwargs, out_dir, fps),
        name=f"movie-{job.id}", daemon=True,
    )
    thread.start()
    return job


def _encode(job: MovieJob, frames: "queue.Queue", out_path: Path,
            fps: float) -> None:
    """Feed PNG frames to ffmpeg until the queue yields None."""
    command = [
        ffmpeg_path(), "-hide_banner", "-loglevel", "error", "-y",
        "-framerate", f"{fps:g}",
        "-f", "image2pipe", "-vcodec", "png", "-i", "-",
        # yuv420p and even dimensions are what makes the result playable in
        # a browser and in QuickTime rather than only in VLC.
        "-vcodec", "libx264", "-pix_fmt", "yuv420p",
        "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
        "-movflags", "+faststart",
        str(out_path),
    ]
    proc = subprocess.Popen(command, stdin=subprocess.PIPE,
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    try:
        while True:
            frame = frames.get()
            if frame is None:
                break
            try:
                proc.stdin.write(frame)
            except BrokenPipeError:
                break
    finally:
        # Close stdin to signal end of stream, then wait - not communicate(),
        # which flushes stdin and raises on one already closed, swallowing
        # the return code check below with it.
        try:
            if proc.stdin and not proc.stdin.closed:
                proc.stdin.close()
        except (BrokenPipeError, OSError):
            pass
        stderr = b""
        try:
            if proc.stderr:
                stderr = proc.stderr.read()
                proc.stderr.close()
        except OSError:
            pass
        proc.wait()
        if proc.returncode != 0 and job.status == "running":
            job.status = "error"
            job.message = ("ffmpeg failed: "
                           + stderr.decode("utf-8", "replace")[-400:].strip())


def _run_job(job: MovieJob, targets: list, render_kwargs: dict,
             out_dir: Path, fps: float) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{job.id}.mp4"

    # A bounded queue so a fast cache does not read the whole series into
    # memory ahead of the encoder.
    frames: "queue.Queue" = queue.Queue(maxsize=8)
    encoder = threading.Thread(target=_encode,
                               args=(job, frames, out_path, fps),
                               name=f"movie-enc-{job.id}", daemon=True)
    encoder.start()

    try:
        for path, scan_type in targets:
            if job._cancel.is_set():
                job.status = "cancelled"
                break
            try:
                image = render_sweep(path, scan_type=scan_type, **render_kwargs)
            except (RenderError, Exception) as exc:   # noqa: BLE001
                # One unreadable scan should not abandon the movie; skip the
                # frame and say so at the end.
                job.failed += 1
                job.message = f"{Path(path).name}: {exc}"
                continue
            frames.put(image)
            job.done += 1
    finally:
        frames.put(None)
        encoder.join()

    if job.status == "running":
        if job.done == 0:
            job.status = "error"
            job.message = job.message or "No frames could be rendered."
        else:
            job.status = "finished"
            job.path = str(out_path)
            note = f", {job.failed} frame(s) skipped" if job.failed else ""
            job.message = f"{job.done} frames at {fps:g} fps{note}."
    if job.status != "finished":
        try:
            out_path.unlink()
        except OSError:
            pass
    job.finished = time.time()
