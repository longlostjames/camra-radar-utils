"""One array task of a pre-render job.

Run on a compute node as::

    python -m camra_browser.render_worker <job-dir>

The job directory holds ``job.json``: the frames to render, the render
parameters, and how many tasks the array was submitted with. A task takes
every ``n_tasks``-th frame starting at its own index, so the work is spread
without the tasks having to talk to each other.

Frames are *interleaved* rather than given out in contiguous blocks. Render
cost varies a lot across a day - a file with rain in it takes far longer than
a clear one - so consecutive frames are the ones most likely to be alike, and
dealing them round-robin keeps one task from drawing the whole storm.

Each finished frame leaves a marker file behind. That is the progress signal
the web page reads, and it is what makes a re-submitted job cheap: a frame
already in the cache is a cache hit inside ``render_sweep`` and the marker
appears immediately.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print("usage: python -m camra_browser.render_worker <job-dir>",
              file=sys.stderr)
        return 2

    directory = Path(argv[0])
    try:
        spec = json.loads((directory / "job.json").read_text())
    except (OSError, ValueError) as exc:
        print(f"cannot read job: {exc}", file=sys.stderr)
        return 2

    frames = spec["frames"]
    params = spec["params"]
    n_tasks = max(1, int(spec.get("n_tasks", 1)))

    import os
    task = int(os.environ.get("SLURM_ARRAY_TASK_ID", "0"))

    # Imported here, not at module scope: pulling in Py-ART and matplotlib
    # costs seconds, and a task that cannot read its job file should fail
    # before paying that.
    from .plotting import render_sweep, set_map_downloads, sweep_inventory

    # Compute nodes have no route off site, so a missing base-map layer can
    # only be drawn without. Said explicitly rather than left to the SLURM
    # environment sniffing in map_downloads_allowed(), because this is the
    # process that must never stall on a download: the cost would be one
    # timeout per task, across the whole array.
    set_map_downloads(False)

    done_dir = directory / "done"
    failed_dir = directory / "failed"
    cancel = directory / "cancel"

    mine = list(range(task, len(frames), n_tasks))
    print(f"task {task}/{n_tasks}: {len(mine)} of {len(frames)} frames",
          flush=True)

    rendered = errors = 0
    for index in mine:
        if cancel.exists():
            print(f"task {task}: cancelled after {rendered} frames", flush=True)
            break
        frame = frames[index]
        started = time.time()
        try:
            # Sweeps are expanded here, not by the web process: counting
            # them means opening the file, and doing that for a whole day's
            # scans inside the request blocked the server for minutes. This
            # task has to open the file regardless.
            n_sweeps = max(1, sweep_inventory(frame["path"])["n_sweeps"])
            for sweep in range(n_sweeps):
                if cancel.exists():
                    break
                render_sweep(frame["path"], scan_type=frame["scan_type"],
                             sweep=sweep, **params)
            rendered += 1
            print("task %d: frame %d ok in %.1fs  %s (%d sweeps)"
                  % (task, index, time.time() - started,
                     Path(frame["path"]).name, n_sweeps), flush=True)
        except Exception as exc:                    # noqa: BLE001
            # One unreadable or oversized file must not cost the rest of the
            # series; record it and carry on.
            errors += 1
            message = f"{type(exc).__name__}: {exc}"
            _write(failed_dir / str(index), message)
            print(f"task {task}: frame {index} FAILED {message}",
                  file=sys.stderr, flush=True)
        # Marker written either way: "done" counts frames attempted, which is
        # what the progress bar advances on.
        _write(done_dir / str(index), "")

    print(f"task {task}: {rendered} rendered, {errors} failed", flush=True)
    return 0


def _write(path: Path, text: str) -> None:
    try:
        path.write_text(text)
    except OSError:
        pass            # a lost marker only slows the progress bar down


if __name__ == "__main__":
    sys.exit(main())
