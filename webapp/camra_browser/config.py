"""Configuration for the CAMRa data browser.

All site-specific paths live here so the app can be redeployed by changing
environment variables rather than code.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

# Repository root (two levels up from this file: camra_browser/ -> webapp/ -> repo)
REPO_ROOT = Path(__file__).resolve().parent.parent.parent

#: Root of the processed-data tree. One subdirectory per campaign.
DATA_ROOT = Path(
    os.environ.get(
        "CAMRA_DATA_ROOT",
        "/gws/pw/j07/ncas_obs_vol2/cao/processing/ncas-radar-camra-1",
    )
)

#: Where CAMRa data can be browsed from. The same instrument's output lives in
#: three places on JASMIN, and they are *not* copies of one another - they hold
#: different periods, in different directory layouts, and in the archive's case
#: a different file format. So this is a choice of which holding to look at,
#: not a choice of mirror.
#:
#: ``layout`` selects the directory parser in ``scanner.py``; ``reader``
#: selects how ``plotting.py`` opens a file.
SOURCES = {
    "gws": {
        "label": "GWS (processing)",
        "note": "Working tree on the group workspace, by campaign.",
        "root": DATA_ROOT,
        "layout": "campaign",
        "reader": "cfradial",
    },
    "chil-atmos": {
        "label": "Chilbolton workspace",
        "note": "CFARR-era reprocessing, by campaign. CAMRa was the Chilbolton "
                "Facility for Atmospheric and Radio Research's until 01/04/2014, "
                "so this holding is named for the instrument as it was then.",
        # Instrument level, not the processing root, so the "campaign" layout
        # parser sees the same <campaign>/<L1_vX.Y.Z>/<date>/ shape it reads
        # under DATA_ROOT. The workspace holds other instruments beside this
        # one, and they are not CAMRa's to browse.
        "root": Path(os.environ.get(
            "CAMRA_CHIL_ATMOS_ROOT",
            "/gws/ssde/j25a/chil_atmos/processing/cfarr-radar-camra-1",
        )),
        "layout": "campaign",
        "reader": "cfradial",
    },
    "ceda-cao": {
        "label": "CEDA — NCAS CAO",
        "note": "Archived releases of the modern processed data.",
        "root": Path(os.environ.get(
            "CAMRA_CEDA_CAO_ROOT",
            "/badc/ncas-cao/data/ncas-radar-camra-1",
        )),
        "layout": "ceda-cao",
        "reader": "cfradial",
    },
    "ceda-chilbolton": {
        "label": "CEDA — Chilbolton",
        "note": "The 1999-2013 CAMRa archive, in the older CF-1.0 format.",
        "root": Path(os.environ.get(
            "CAMRA_CEDA_CHILBOLTON_ROOT",
            "/badc/chilbolton/data/radar-camra",
        )),
        "layout": "ceda-chilbolton",
        "reader": "chilbolton-cf",
    },
}

#: The source used when a request does not name one.
DEFAULT_SOURCE = os.environ.get("CAMRA_DEFAULT_SOURCE", "gws")


def source_or_default(name: str) -> str:
    """Validate a source id coming from a URL."""
    return name if name in SOURCES else DEFAULT_SOURCE


def campaign_default_source(campaign: Optional[str]) -> str:
    """Which holding a campaign opens on when the URL does not say.

    Most campaigns live only on the GWS working tree, but one whose data
    was reprocessed elsewhere should open where its current output is
    rather than on a superseded copy that happens to share a version
    number.
    """
    chosen = (CAMPAIGNS.get(campaign or "") or {}).get("default_source")
    return chosen if chosen in SOURCES else DEFAULT_SOURCE

#: Directory holding the ``*_project.yml`` campaign metadata files.
CAMPAIGN_YAML_DIR = Path(
    os.environ.get("CAMRA_CAMPAIGN_DIR", REPO_ROOT / "campaigns")
)

#: Instrument metadata YAML.
INSTRUMENT_YAML = Path(
    os.environ.get("CAMRA_INSTRUMENT_YAML", REPO_ROOT / "instrument_metadata.yml")
)

#: SQLite index location.
INDEX_DB = Path(
    os.environ.get("CAMRA_INDEX_DB", REPO_ROOT / "webapp" / "camra_index.sqlite")
)

#: Cache directory for on-the-fly rendered figures.
RENDER_CACHE = Path(
    os.environ.get("CAMRA_RENDER_CACHE", REPO_ROOT / "webapp" / "_render_cache")
)

#: Where pre-render jobs keep their state (one subdirectory per job).
JOB_DIR = Path(os.environ.get("CAMRA_JOB_DIR", RENDER_CACHE / "_jobs"))

#: Where exported MP4s are written before being downloaded.  They are
#: deleted a few hours after the export finishes, so this does not grow.
MOVIE_DIR = Path(os.environ.get("CAMRA_MOVIE_DIR", RENDER_CACHE / "_movies"))

#: Whether a process may fetch missing Natural Earth layers for the PPI base
#: maps:
#:   "auto"   - yes, unless running inside a SLURM job
#:   "always" - yes (for a compute node that does have a route off site)
#:   "never"  - no; a missing layer just means no overlay
#:
#: The split matters because the two places a render happens have different
#: networks. The web server runs on a sci VM with outbound access, so it can
#: fetch the coastline the first time somebody asks for it. LOTUS compute
#: nodes have no route off site, where the same call would not fail quickly -
#: it would hang the render until the connection timed out.
MAP_DOWNLOAD = os.environ.get("CAMRA_MAP_DOWNLOAD", "auto")

#: How long to let that download run before giving up and drawing without a
#: coastline. Only ever paid once per layer per process.
MAP_DOWNLOAD_TIMEOUT = float(os.environ.get("CAMRA_MAP_DOWNLOAD_TIMEOUT", "60"))

#: Which pre-render backend to use:
#:   "auto"   - the batch cluster if sbatch is on PATH, otherwise threads
#:   "slurm"  - always the batch cluster (fails loudly if it is not there)
#:   "thread" - always in-process
PRERENDER_BACKEND = os.environ.get("CAMRA_PRERENDER_BACKEND", "auto")

#: Settings for the LOTUS (SLURM) pre-render backend. An account is required
#: on LOTUS; the rest have working defaults. Note that the compute nodes see
#: the same home, GWS and conda environment as the server, which is what lets
#: a job write straight into the shared figure cache.
SLURM = {
    "account": os.environ.get("CAMRA_SLURM_ACCOUNT", "chil_atmos"),
    "partition": os.environ.get("CAMRA_SLURM_PARTITION", "standard"),
    # LOTUS rejects a job with no QoS, so this has to be set, not just
    # implied by the partition.
    "qos": os.environ.get("CAMRA_SLURM_QOS", "standard"),
    "time": os.environ.get("CAMRA_SLURM_TIME", "01:00:00"),
    "mem": os.environ.get("CAMRA_SLURM_MEM", "24G"),
    # Frames per array task. Starting a task costs ten-odd seconds of conda
    # activation and Py-ART import, so a task renders several frames rather
    # than one.
    "frames_per_task": int(os.environ.get("CAMRA_SLURM_FRAMES_PER_TASK", "8")),
    # Upper bound on array width, so one click cannot occupy the queue.
    "max_tasks": int(os.environ.get("CAMRA_SLURM_MAX_TASKS", "32")),
    "conda_base": os.environ.get("CONDA_BASE", str(Path.home() / "miniforge3")),
    "conda_env": os.environ.get("CONDA_ENV", "cao_3_11"),
}

#: Campaigns to index, in display order. Maps directory name -> display info.
#: Directories under DATA_ROOT that are not listed here (scratch copies such as
#: ``woest_v1.0.1_discard`` or ``20230602_woest``) are ignored.
CAMPAIGNS = {
    "woest": {
        "label": "WOEST",
        "long_name": "WesCon - Observing the Evolving Structures of Turbulence",
        "yaml": "woest_project.yml",
    },
    "kasbex": {
        "label": "KASBEX",
        "long_name": "Ka- and S-band Experiment",
        "yaml": "kasbex_project.yml",
    },
    "ccrest-m": {
        "label": "CCREST-M",
        "long_name": (
            "Characterising CiRrus and icE cloud acrosS the specTrum - Microwave"
        ),
        "yaml": "ccrest-m_project.yml",
    },
    "dymecs": {
        "label": "DYMECS",
        "long_name": "Dynamical and microphysical evolution of convective storms",
        "yaml": "dymecs_project.yml",
        # DYMECS ran in 2011-2012, when CAMRa was CFARR's, so its files go
        # out as cfarr-radar-camra-1 and the reprocessing that produced
        # them lives on the Chilbolton workspace. Opening the campaign on
        # the GWS instead would show the superseded ncas-named run, which
        # carries the same version number and so cannot be told apart by
        # the version alone. An explicit ?source= still wins.
        "default_source": "chil-atmos",
    },
    "picasso": {
        "label": "PICASSO",
        "long_name": (
            "Parameterizing ice clouds using airborne observations and "
            "triple-frequency Doppler radar data"
        ),
        "yaml": "picasso_project.yml",
    },
}

#: Campaigns that exist only in an archive holding, and so are never scanned
#: from DATA_ROOT. The 1999-2013 Chilbolton archive is not organised by
#: campaign at all - it is one continuous record - so it is presented as a
#: single pseudo-campaign rather than being split up.
ARCHIVE_CAMPAIGNS = {
    "chilbolton-archive": {
        "label": "Chilbolton archive",
        "long_name": "Routine and project CAMRa observations, 1999-2013",
    },
}

#: Path components that mark a file as a superseded / scratch copy. These are
#: indexed but hidden from the default views.
SUPERSEDED_DIRS = {"prev", "recent", "discard", "temp", "old"}

#: Recognised processing levels, lower-cased.
LEVELS = ("l0a", "l0b", "l1", "l1a", "l1b", "l1c", "l2")

#: Human-readable names for the scan types encoded in filenames.
SCAN_TYPE_LABELS = {
    "ppi": "PPI (plan position indicator)",
    "rhi": "RHI (range-height indicator)",
    "vpt": "VPT (vertically pointing)",
    "fix": "Fixed beam",
    "man": "Manual / bespoke",
    "srhi": "Sector RHI",
    "cal": "Calibration",
}

#: Default colour maps and limits, matching the house style used by the
#: ``make_*_quicklooks.py`` scripts.
#:
#: The key order is also the panel order in a rendered figure, whatever order
#: the fields are ticked in on the page, so it starts with DEFAULT_FIELDS to
#: keep the familiar arrangement.
FIELD_STYLES = {
    "DBZ_H":  {"cmap": "HomeyerRainbow",    "vmin": -20, "vmax": 50,  "label": "Reflectivity factor", "units": "dBZ"},
    "VEL_HV": {"cmap": "balance",           "vmin": None, "vmax": None, "label": "Doppler velocity", "units": "m s-1"},
    "ZDR":    {"cmap": "HomeyerRainbow",    "vmin": -5,  "vmax": 5,   "label": "Differential reflectivity", "units": "dB"},
    "LDR":    {"cmap": "SpectralExtended",  "vmin": -35, "vmax": 5,   "label": "Linear depolarisation ratio", "units": "dB"},
    "DBZ_V":  {"cmap": "HomeyerRainbow",    "vmin": -20, "vmax": 50,  "label": "Reflectivity factor (V)", "units": "dBZ"},
    "VEL_H":  {"cmap": "balance",           "vmin": None, "vmax": None, "label": "Doppler velocity (H)", "units": "m s-1"},
    "VEL_V":  {"cmap": "balance",           "vmin": None, "vmax": None, "label": "Doppler velocity (V)", "units": "m s-1"},
    "SPW_HV": {"cmap": "SpectralExtended",  "vmin": 0,   "vmax": 6,   "label": "Spectral width", "units": "m s-1"},
    "PHIDP":  {"cmap": "twilight",          "vmin": -180, "vmax": 180, "label": "Differential phase", "units": "degree"},
    "CXC":    {"cmap": "SpectralExtended",  "vmin": 0,   "vmax": 1,   "label": "Co-polar cross correlation", "units": "1"},
    "SNR_H":  {"cmap": "SpectralExtended",  "vmin": -35, "vmax": 70,  "label": "Signal-to-noise ratio (H)", "units": "dB"},
    "SNR_V":  {"cmap": "SpectralExtended",  "vmin": -35, "vmax": 70,  "label": "Signal-to-noise ratio (V)", "units": "dB"},
    "SNR_X":  {"cmap": "SpectralExtended",  "vmin": -35, "vmax": 70,  "label": "Signal-to-noise ratio (X)", "units": "dB"},
    "DDV":    {"cmap": "balance",           "vmin": -5,  "vmax": 5,   "label": "Differential Doppler velocity", "units": "m s-1"},
    "PHI_HV": {"cmap": "twilight",          "vmin": -180, "vmax": 180, "label": "Co-polar phase", "units": "degree"},
}

#: Fields plotted by default on the scan detail page.
DEFAULT_FIELDS = ("DBZ_H", "VEL_HV", "ZDR", "LDR")

#: Default QC threshold applied when QC_* companion fields are present.
DEFAULT_QC_THRESHOLD = 7

#: Approximate memory budget for a single render, in bytes. Some files in the
#: tree are several hundred megabytes; rendering every field from one of those
#: would exhaust memory and the process would be killed. When the estimated
#: cost exceeds this, the render is refused with a message asking for fewer
#: fields instead.
RENDER_MEMORY_BUDGET = int(
    float(os.environ.get("CAMRA_RENDER_BUDGET_GB", "3.0")) * 1024**3
)
