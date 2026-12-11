"""Running pre-render jobs on the LOTUS batch cluster.

The figure cache is a plain directory of content-hashed files written
atomically (a temporary file, then a rename), so any number of processes can
fill it at once without coordinating. That is what makes fanning a series out
across the cluster worth doing: the in-process backend renders one frame at a
time behind ``plotting._RENDER_LOCK``, whereas an array job renders as many
frames at once as it has tasks.

The compute nodes mount the same home directory, group workspace and conda
environment as the server, so a task needs nothing shipped to it beyond the
list of frames to render.

Progress is read from the filesystem rather than from SLURM: each task
touches a marker file per frame it finishes. That keeps the common case -
"how far along is it?" - off the scheduler entirely, and means the answer
stays right even for frames that were already cached.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import time
from pathlib import Path
from typing import Optional

from .config import JOB_DIR, RENDER_CACHE, SLURM

#: How long to let a scheduler command run before giving up on it. These are
#: called from request handlers, so they must not hang the page.
_TIMEOUT = 30

#: SLURM states that mean the job is over.
_TERMINAL = {
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED",
}


class BatchError(RuntimeError):
    """Raised when a job cannot be submitted to the cluster."""


def available() -> bool:
    """Is there a batch scheduler to submit to?"""
    return shutil.which("sbatch") is not None


def is_terminal(state: Optional[str]) -> bool:
    """Has a job in this state stopped for good?"""
    return state in _TERMINAL


def _normalise(state: str) -> str:
    """Reduce a reported state to the bare keyword.

    SLURM decorates these: a cancelled job is reported as "CANCELLED by
    12345", and sacct truncates an over-wide column with a trailing "+", so
    the same job comes back as "CANCELLED+". Taking it at face value would
    leave a finished job looking like it was still running for ever.
    """
    return state.strip().split()[0].rstrip("+").upper() if state.strip() else ""


def _run(argv: list) -> subprocess.CompletedProcess:
    # argv, never a shell string: nothing here is interpolated into a command
    # line, so a path with a space or a quote in it cannot change the command.
    return subprocess.run(
        argv, capture_output=True, text=True, timeout=_TIMEOUT, check=False,
    )


# ------------------------------------------------------------------ layout

def job_dir(job_id: str) -> Path:
    return Path(JOB_DIR) / job_id


def write_job(job_id: str, frames: list, params: dict, n_tasks: int,
              key: str = "") -> Path:
    """Lay out a job directory for the array tasks to read.

    ``key`` and ``submitted`` are not needed by the tasks; they are here so
    the web process can pick a job back up after a restart. It is killed
    often enough on a shared machine that losing a running job's progress
    bar - while the cluster carries on rendering - is a routine event, not
    an edge case. See :func:`load_job`.
    """
    directory = job_dir(job_id)
    (directory / "done").mkdir(parents=True, exist_ok=True)
    (directory / "failed").mkdir(parents=True, exist_ok=True)
    (directory / "logs").mkdir(parents=True, exist_ok=True)
    (directory / "job.json").write_text(json.dumps({
        "frames": [{"path": p, "scan_type": s} for p, s in frames],
        "params": params,
        "n_tasks": n_tasks,
        "key": key,
        "submitted": time.time(),
    }, indent=1))
    return directory


def load_job(job_id: str) -> Optional[dict]:
    """What was recorded about a job, or None if there is no such job.

    Returns the ``job.json`` contents plus the SLURM id, so a fresh web
    process can rebuild the state it lost when the old one died.
    """
    directory = job_dir(job_id)
    try:
        spec = json.loads((directory / "job.json").read_text())
    except (OSError, ValueError):
        return None
    try:
        spec["slurm_id"] = (directory / "slurm_id").read_text().strip()
    except OSError:
        spec["slurm_id"] = None
    try:
        spec["finished"] = json.loads(
            (directory / "finished.json").read_text())
    except (OSError, ValueError):
        spec["finished"] = None
    return spec


def job_ids() -> list:
    """Every job directory currently on disk, newest first."""
    try:
        entries = [p for p in Path(JOB_DIR).iterdir() if p.is_dir()]
    except OSError:
        return []
    entries.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return [p.name for p in entries]


def live_job_ids() -> list:
    """Jobs that were submitted and have not recorded an outcome yet.

    Two stat calls each, rather than parsing every ``job.json`` on disk:
    this is walked on every scan page load, looking for a job to re-attach
    to, and finished directories hang around for a week for their logs.
    """
    out = []
    for job_id in job_ids():
        directory = job_dir(job_id)
        if ((directory / "slurm_id").is_file()
                and not (directory / "finished.json").is_file()):
            out.append(job_id)
    return out


def progress(job_id: str) -> tuple:
    """``(done, failed)`` counted from the marker files the tasks leave."""
    directory = job_dir(job_id)
    try:
        done = sum(1 for _ in (directory / "done").iterdir())
    except OSError:
        done = 0
    try:
        failed = sum(1 for _ in (directory / "failed").iterdir())
    except OSError:
        failed = 0
    return done, failed


def first_error(job_id: str) -> str:
    """One failure message, for the page to show alongside the count."""
    try:
        for entry in sorted((job_dir(job_id) / "failed").iterdir()):
            return entry.read_text().strip().splitlines()[0]
    except (OSError, IndexError):
        pass
    return ""


def request_cancel(job_id: str) -> None:
    """Ask tasks to stop at the next frame boundary.

    Tasks check for this file between frames, so a cancel is clean: whatever
    has been rendered stays cached. ``scancel`` on top of it stops the ones
    that have not started.
    """
    try:
        (job_dir(job_id) / "cancel").write_text("")
    except OSError:
        pass


# -------------------------------------------------------------- scheduler

def task_count(n_frames: int) -> int:
    """How wide to make the array for this many frames."""
    per_task = max(1, int(SLURM["frames_per_task"]))
    wanted = (n_frames + per_task - 1) // per_task
    return max(1, min(wanted, int(SLURM["max_tasks"])))


def _script(job_id: str, directory: Path, n_tasks: int) -> str:
    """The sbatch script for one job.

    Every value substituted in comes from the server's own configuration,
    never from a request, so there is nothing here an interactive user can
    steer.
    """
    webapp = Path(__file__).resolve().parent.parent
    lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name=camra-prerender-{job_id}",
        f"#SBATCH --account={SLURM['account']}",
        f"#SBATCH --partition={SLURM['partition']}",
    ]
    if SLURM["qos"]:
        lines.append(f"#SBATCH --qos={SLURM['qos']}")
    lines += [
        f"#SBATCH --time={SLURM['time']}",
        f"#SBATCH --mem={SLURM['mem']}",
        "#SBATCH --ntasks=1",
        f"#SBATCH --array=0-{n_tasks - 1}",
        f"#SBATCH --chdir={webapp}",
        f"#SBATCH -o {directory}/logs/%A_%a.out",
        f"#SBATCH -e {directory}/logs/%A_%a.err",
        "",
        "set -u",
        f"source {SLURM['conda_base']}/etc/profile.d/conda.sh",
        f"conda activate {SLURM['conda_env']}",
        "",
        "# The server refuses renders it cannot fit in its own small budget;",
        "# a task has the whole of its allocation, so raise the ceiling to",
        "# match. This is why the cluster can pre-render field sets the web",
        "# process declines.",
        f"export CAMRA_RENDER_BUDGET_GB={_budget_gb()}",
        f"export CAMRA_RENDER_CACHE={RENDER_CACHE}",
        f"export CAMRA_JOB_DIR={JOB_DIR}",
        "",
        f"exec python -m camra_browser.render_worker {directory}",
        "",
    ]
    return "\n".join(lines)


def _budget_gb() -> float:
    """Render-memory ceiling for a task, from its SLURM allocation.

    Three quarters of the allocation: the estimate in ``_check_memory_budget``
    is approximate and the interpreter itself needs room, so a task that is
    close to the line should be refused rather than killed by the scheduler.
    """
    raw = str(SLURM["mem"]).strip().upper()
    try:
        if raw.endswith("G"):
            total = float(raw[:-1])
        elif raw.endswith("M"):
            total = float(raw[:-1]) / 1024.0
        elif raw.endswith("T"):
            total = float(raw[:-1]) * 1024.0
        else:
            total = float(raw) / 1024.0        # SLURM's bare unit is megabytes
    except ValueError:
        return 3.0
    return round(max(total * 0.75, 1.0), 2)


def submit(job_id: str, frames: list, params: dict, key: str = "") -> tuple:
    """Submit an array job for ``frames``. Returns ``(slurm_id, n_tasks)``."""
    if not available():
        raise BatchError("sbatch is not available on this host")
    if not SLURM["account"]:
        raise BatchError(
            "no SLURM account configured; set CAMRA_SLURM_ACCOUNT"
        )

    n_tasks = task_count(len(frames))
    directory = write_job(job_id, frames, params, n_tasks, key)
    script = directory / "submit.sh"
    script.write_text(_script(job_id, directory, n_tasks))
    script.chmod(0o755)

    result = _run(["sbatch", "--parsable", str(script)])
    if result.returncode != 0:
        # Nothing was queued, so leave no job directory behind to be pruned
        # later or mistaken for a run that happened.
        shutil.rmtree(directory, ignore_errors=True)
        raise BatchError(
            (result.stderr or result.stdout or "sbatch failed").strip()
        )
    # --parsable gives "<jobid>" or "<jobid>;<cluster>".
    slurm_id = result.stdout.strip().split(";")[0]
    if not slurm_id:
        raise BatchError("sbatch returned no job id")
    (directory / "slurm_id").write_text(slurm_id)
    return slurm_id, n_tasks


def state(slurm_id: str) -> Optional[str]:
    """Overall state of an array job, or None if it cannot be determined.

    While tasks are queued or running ``squeue`` knows about them; once they
    have all finished only the accounting database does.
    """
    result = _run(["squeue", "-j", slurm_id, "-h", "-o", "%T"])
    if result.returncode == 0:
        states = {_normalise(s) for s in result.stdout.split() if s.strip()}
        states.discard("")
        if states:
            # Anything still queued or running means the job is not over.
            live = states - _TERMINAL
            return sorted(live)[0] if live else sorted(states)[0]

    # A wide State column, because sacct truncates and the truncation is
    # what hides "CANCELLED by <uid>" behind "CANCELLED+".
    result = _run(["sacct", "-j", slurm_id, "-X", "-n", "-P", "-o", "State"])
    if result.returncode != 0:
        return None
    states = {_normalise(s) for s in result.stdout.splitlines() if s.strip()}
    states.discard("")
    if not states:
        return None
    live = states - _TERMINAL
    if live:
        return sorted(live)[0]
    for bad in ("OUT_OF_MEMORY", "FAILED", "TIMEOUT", "CANCELLED"):
        if bad in states:
            return bad
    return "COMPLETED"


def scancel(slurm_id: str) -> None:
    _run(["scancel", slurm_id])


def cleanup(job_id: str, keep_logs: bool = True) -> None:
    """Remove a finished job's state. Logs are kept for diagnosis.

    The outcome is written down first. Progress is counted from the marker
    files, so once they are gone a later process adopting this job
    (:func:`load_job`) would count nothing done and, seeing the scheduler
    report COMPLETED, conclude the job had failed outright.
    """
    directory = job_dir(job_id)
    done, failed = progress(job_id)
    try:
        (directory / "finished.json").write_text(json.dumps({
            "done": done, "failed": failed, "at": time.time(),
        }))
    except OSError:
        pass            # worst case the job cannot be adopted later
    for name in ("done", "failed"):
        shutil.rmtree(directory / name, ignore_errors=True)
    if not keep_logs:
        shutil.rmtree(directory, ignore_errors=True)


#: Finished job directories are kept this long for their task logs, then
#: removed. Without this they accumulate for the life of the deployment.
_PRUNE_AFTER_SECONDS = 7 * 24 * 3600


def prune(max_age: float = _PRUNE_AFTER_SECONDS) -> int:
    """Delete job directories older than ``max_age``. Returns how many."""
    root = Path(JOB_DIR)
    if not root.is_dir():
        return 0
    cutoff = time.time() - max_age
    removed = 0
    for directory in root.iterdir():
        try:
            if not directory.is_dir() or directory.stat().st_mtime >= cutoff:
                continue
            # Never remove one whose tasks might still be writing to it.
            slurm_file = directory / "slurm_id"
            if slurm_file.is_file():
                slurm_id = slurm_file.read_text().strip()
                if slurm_id and not is_terminal(state(slurm_id)):
                    continue
            shutil.rmtree(directory, ignore_errors=True)
            removed += 1
        except OSError:
            continue
    return removed


def log_tail(job_id: str, lines: int = 20) -> str:
    """Last few lines of the first task's error log, for a failed job."""
    try:
        logs = sorted((job_dir(job_id) / "logs").glob("*.err"))
    except OSError:
        return ""
    for log in logs:
        try:
            text = log.read_text().strip()
        except OSError:
            continue
        if text:
            return "\n".join(text.splitlines()[-lines:])
    return ""
