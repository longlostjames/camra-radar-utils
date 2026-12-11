#!/usr/bin/env python3
"""Build the CAMRa data browser index.

Examples
--------
Fast index of every campaign (seconds)::

    python build_index.py

Fast index of one campaign::

    python build_index.py --campaign kasbex

Add sweep geometry by reading NetCDF headers. Incremental and resumable, so it
is safe to interrupt and rerun::

    python build_index.py --deep --campaign kasbex

Deep-scan everything (~20 minutes for the full tree)::

    python build_index.py --deep
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from camra_browser.config import (  # noqa: E402
    CAMPAIGNS, DATA_ROOT, INDEX_DB, SOURCES,
)
from camra_browser.index import build_index, deep_scan, connect  # noqa: E402
from camra_browser.queries import index_stats  # noqa: E402


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--campaign", "-c", action="append", choices=list(CAMPAIGNS),
                        help="limit to this campaign (repeatable)")
    parser.add_argument("--source", "-s", action="append", choices=list(SOURCES),
                        help="limit to this holding (repeatable); "
                             "default: all of " + ", ".join(SOURCES))
    parser.add_argument("--data-root", type=Path, default=DATA_ROOT,
                        help=f"processed data tree (default: {DATA_ROOT})")
    parser.add_argument("--db", type=Path, default=INDEX_DB,
                        help=f"index database (default: {INDEX_DB})")
    parser.add_argument("--deep", action="store_true",
                        help="also read NetCDF headers for sweep geometry")
    parser.add_argument("--deep-only", action="store_true",
                        help="skip the filesystem pass; only do the deep scan")
    parser.add_argument("--force", action="store_true",
                        help="re-read NetCDF headers even if already scanned")
    parser.add_argument("--limit", type=int,
                        help="deep-scan at most this many files (for testing)")
    parser.add_argument("--quiet", "-q", action="store_true")
    args = parser.parse_args(argv)

    def progress(message: str) -> None:
        if not args.quiet:
            print(message, flush=True)

    started = time.time()

    if not args.deep_only:
        progress("Indexing "
                 + ", ".join(args.source or list(SOURCES)))
        build_index(
            db_path=args.db,
            data_root=args.data_root,
            campaigns=args.campaign,
            sources=args.source,
            progress=progress,
        )
        progress(f"Filesystem pass done in {time.time() - started:.1f}s")

    if args.deep or args.deep_only:
        deep_started = time.time()
        deep_scan(
            db_path=args.db,
            campaigns=args.campaign,
            limit=args.limit,
            force=args.force,
            sources=args.source,
            progress=progress,
        )
        progress(f"Deep scan done in {time.time() - deep_started:.1f}s")

    with connect(args.db, read_only=True) as conn:
        stats = index_stats(conn)
    progress(
        f"Index: {stats['n_data']} data files, {stats['n_quicklook']} quicklooks, "
        f"{stats['n_deep']} deep-scanned -> {args.db}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
