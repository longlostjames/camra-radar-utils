"""Development / local server entry point.

For shared deployment behind a real web server, point WSGI at
``camra_browser.app:app`` instead, e.g.::

    gunicorn -w 4 -b 0.0.0.0:8000 camra_browser.app:app
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path

from .app import create_app
from .config import INDEX_DB

#: Filesystem types on which SQLite is unusably slow for this index. Not a
#: throughput problem - the file itself reads at hundreds of MB/s - but the
#: page-by-page access pattern, where every page costs a round trip. A
#: single ``SELECT COUNT(*)`` over the index measured 0.01 s on local disk
#: against 8 s on an NFS home directory, and a page view makes several such
#: queries, so the browser is left waiting a minute for anything at all.
_NETWORK_FS = {
    "nfs", "nfs4", "cifs", "smb3", "lustre", "gpfs", "beegfs", "panfs",
    "fuse.sshfs", "9p", "afs",
}


def _filesystem_type(path: Path) -> str:
    """The type of the filesystem ``path`` sits on, or "" if unknown.

    Read from /proc/mounts rather than guessed from the path, and matched
    on the longest mount point that is a prefix, so a workspace mounted
    inside a home directory is not mistaken for the home directory.
    """
    target = str(path.resolve())
    best, kind = "", ""
    try:
        with open("/proc/mounts") as handle:
            for line in handle:
                parts = line.split()
                if len(parts) < 3:
                    continue
                mount, fstype = parts[1], parts[2]
                stem = mount.rstrip("/")
                if (target == mount or target.startswith(stem + "/")) \
                        and len(mount) >= len(best):
                    best, kind = mount, fstype
    except OSError:
        return ""
    return kind


#: Spare room insisted on in the scratch directory, over and above the
#: index itself. /tmp on a JASMIN sci node is a 2 GB tmpfs - RAM - with a
#: few hundred megabytes free, and filling it would hurt every other user
#: of the machine, not just this process.
_CACHE_HEADROOM = 1 << 30      # 1 GiB


def _local_cache_dir(need_bytes: int = 0) -> Path | None:
    """A writable local-disk directory with room to spare, or None.

    Deliberately not ``tempfile.gettempdir()``: TMPDIR on a JASMIN sci
    node points at ~/.tmp, which is on the very NFS mount being escaped,
    so a "local" copy placed there would be exactly as slow as the
    original. Each candidate is checked against /proc/mounts for its
    filesystem type and against statvfs for free space.

    JASMIN's own scratch areas are deliberately not candidates. They are
    not mounted on the sci nodes, and they would not help if they were:
    /work/scratch-pw* is a parallel filesystem whose own documentation
    warns it is "not so great for lots of small files", which is exactly
    what a SQLite page-by-page scan is, and every network filesystem
    reintroduces the per-page round trip this copy exists to avoid.
    """
    candidates = []
    env = os.environ.get("TMPDIR")
    if env:
        candidates.append(Path(env))
    candidates += [Path("/var/tmp"), Path("/tmp")]
    for directory in candidates:
        try:
            if not directory.is_dir() or not os.access(directory, os.W_OK):
                continue
            if _filesystem_type(directory) in _NETWORK_FS:
                continue
            stats = os.statvfs(directory)
            if stats.f_bavail * stats.f_frsize < need_bytes + _CACHE_HEADROOM:
                continue
        except OSError:
            continue
        return directory
    return None


def _serving_index(index: Path, quiet: bool = False) -> Path:
    """Where to read the index from, copying it off a network filesystem.

    The copy is a read cache and nothing else: the browser never writes to
    the index, and ``build_index.py`` goes on writing to the real path, so
    the two cannot diverge except by the copy going stale - which is why it
    is refreshed whenever the original is newer, and why the path and its
    age are printed rather than silently substituted.
    """
    if not index.exists():
        return index
    kind = _filesystem_type(index)
    if kind not in _NETWORK_FS:
        return index

    cache_dir = _local_cache_dir(index.stat().st_size)
    if cache_dir is None:
        print(f"WARNING: the index is on {kind} and no local scratch "
              f"directory was found, so pages will be slow to load.",
              file=sys.stderr)
        return index

    cache = cache_dir / f"camra_index_serving_{os.getuid()}.sqlite"
    source = index.stat()
    try:
        fresh = (cache.exists()
                 and cache.stat().st_mtime >= source.st_mtime
                 and cache.stat().st_size == source.st_size)
        if not fresh:
            if not quiet:
                print(f"Index is on {kind}; copying {source.st_size / 1e6:.0f} MB "
                      f"to {cache} for serving ...", flush=True)
            # Via a temporary name in the same directory, so an interrupted
            # copy cannot leave a truncated database looking usable.
            staging = cache.with_suffix(".partial")
            shutil.copy2(index, staging)
            # /var/tmp is shared with every other user of the node. The
            # index holds only paths and sizes, but there is no reason to
            # leave it readable by them.
            os.chmod(staging, 0o600)
            os.replace(staging, cache)
        elif not quiet:
            print(f"Index is on {kind}; serving the local copy at {cache}.",
                  flush=True)
        return cache
    except OSError as exc:
        print(f"WARNING: could not cache the index locally ({exc}); "
              f"serving from {index}, which will be slow.", file=sys.stderr)
        return index


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", default="127.0.0.1",
                        help="interface to bind (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=5000)
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--index", help="path to the SQLite index")
    parser.add_argument(
        "--no-index-cache", action="store_true",
        help="read the index in place even when it is on a network "
             "filesystem (slow; for checking the real file)",
    )
    args = parser.parse_args(argv)

    index = Path(args.index) if args.index else Path(INDEX_DB)
    if not args.no_index_cache:
        index = _serving_index(index)

    app = create_app({"INDEX_DB": str(index)})
    app.run(host=args.host, port=args.port, debug=args.debug,
            threaded=True, use_reloader=args.debug)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
