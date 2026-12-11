"""Load and normalise campaign metadata from the ``campaigns/*_project.yml`` files.

Each file is a one-element list whose single key is the AMOF/CFARR tracking tag::

    - AMOF_20250508133639:
        project_name: KASBEX (...)
        amof_admin: {...}
        grant: {...}
        principal_investigator: {...}
        co-investigators: [{name: {...}}, ...]
        facility_instruments: [{instrument_id: {...}}, ...]

Sections are optional and vary between campaigns, so every accessor tolerates
missing keys.
"""

from __future__ import annotations

import functools
import re
from pathlib import Path
from typing import Any, Optional

import yaml

from .config import (
    ARCHIVE_CAMPAIGNS, CAMPAIGN_YAML_DIR, CAMPAIGNS, INSTRUMENT_YAML,
)


def _looks_like_acronym(text: str) -> bool:
    """True for short, mostly-capitalised strings such as ``CCREST-M``."""
    stripped = text.strip()
    if not stripped or len(stripped.split()) > 1 or len(stripped) > 16:
        return False
    letters = [c for c in stripped if c.isalpha()]
    if not letters:
        return False
    return sum(c.isupper() for c in letters) / len(letters) >= 0.6


def _split_name_and_expansion(project_name: str, label: str = "") -> tuple:
    """Separate a project_name into ``(acronym, expansion)``.

    Both orders occur in the campaign YAML files::

        PICASSO (Parameterizing ice clouds using airborne observations ...)
        Ka- and S-band Experiment (KASBEX)

    The campaign label from the configuration decides which half is the
    acronym; failing that, fall back to a shape heuristic.
    """
    if not project_name:
        return "", ""
    match = re.match(r"^\s*(.+?)\s*\((.*)\)\s*$", project_name.strip(), re.S)
    if not match:
        return project_name.strip(), ""

    outside = " ".join(match.group(1).split())
    inside = " ".join(match.group(2).split())

    def normalise(text: str) -> str:
        return re.sub(r"[^a-z0-9]", "", text.lower())

    if label:
        target = normalise(label)
        if normalise(inside) == target:
            return inside, outside
        if normalise(outside) == target:
            return outside, inside

    if _looks_like_acronym(inside) and not _looks_like_acronym(outside):
        return inside, outside
    return outside, inside


def _as_named_list(value: Any) -> list:
    """Normalise ``[{name: {...}}, ...]`` or ``[...]`` into ``[{'name':..}, ...]``."""
    out = []
    if not value:
        return out
    if isinstance(value, dict):
        value = [value]
    for item in value:
        if isinstance(item, dict):
            # Either {'Chris Westbrook': {...}} or {'name': 'x', ...}
            if "name" in item and not any(
                isinstance(v, dict) for v in item.values()
            ):
                out.append(dict(item))
                continue
            for key, details in item.items():
                entry = {"name": key}
                if isinstance(details, dict):
                    entry.update(details)
                out.append(entry)
        elif item:
            out.append({"name": str(item)})
    return out


@functools.lru_cache(maxsize=None)
def _load_yaml(path_str: str, mtime: float) -> Any:
    """Parse a YAML file, cached on (path, mtime) so edits are picked up."""
    with open(path_str) as handle:
        return yaml.safe_load(handle)


def _load_cached(path: Path) -> Any:
    try:
        return _load_yaml(str(path), path.stat().st_mtime)
    except (OSError, yaml.YAMLError):
        return None


def load_campaign_metadata(campaign: str) -> Optional[dict]:
    """Return normalised metadata for one campaign, or ``None`` if unavailable."""
    info = CAMPAIGNS.get(campaign)
    if not info:
        return None
    path = Path(CAMPAIGN_YAML_DIR) / info["yaml"]
    raw = _load_cached(path)
    if not raw:
        return None

    entries = raw if isinstance(raw, list) else [raw]
    if not entries or not isinstance(entries[0], dict):
        return None
    tracking_tag, body = next(iter(entries[0].items()))
    if not isinstance(body, dict):
        return None

    project_name = body.get("project_name") or ""
    short_name, expansion = _split_name_and_expansion(project_name, info["label"])

    grant = body.get("grant") or {}
    admin = body.get("amof_admin") or {}

    instruments = []
    for item in _as_named_list(body.get("facility_instruments")
                               or body.get("ncas_instruments")):
        # The YAML key is the instrument's stable identity, with no
        # organisation in it -- radar-camra-1 -- and deliberately not the
        # name the data goes out under: that carries the prefix of
        # whoever ran the instrument at the time, cfarr-, ncas- or stfc-,
        # and so depends on when each scan was taken.
        #
        # Only an explicit name in the campaign YAML is shown in its
        # place. There is no fallback to the instrument registry's
        # default, because that default is one era's name and would
        # claim, of a CFARR-era campaign, that it published as ncas-.
        # Showing the stable key says less but is never wrong.
        published = item.get("instrument_name")
        if published and published != item.get("name"):
            item["key"] = item.get("name")
            item["name"] = published
        instruments.append(item)

    return {
        "campaign": campaign,
        "label": info["label"],
        "yaml_path": str(path),
        "tracking_tag": tracking_tag,
        "project_name": project_name,
        "short_name": short_name or info["label"],
        "expansion": expansion or info.get("long_name", ""),
        "admin": admin,
        "grant": grant,
        "abstract": (grant.get("abstract") or "").strip(),
        "principal_investigator": body.get("principal_investigator") or {},
        "co_investigators": _as_named_list(body.get("co-investigators")),
        "project_partners": _as_named_list(body.get("project_partners")),
        "instruments": instruments,
        "scientific_area": grant.get("scientific_area") or [],
        "research_area": grant.get("research_area") or [],
        "enri": grant.get("ENRI") or [],
        "raw": body,
    }


def campaign_overview(campaign: str) -> dict:
    """Light-weight campaign descriptor, safe to call when YAML is missing."""
    info = CAMPAIGNS.get(campaign) or ARCHIVE_CAMPAIGNS.get(campaign, {})
    meta = load_campaign_metadata(campaign)
    if meta:
        return {
            "campaign": campaign,
            "label": meta["label"],
            "expansion": meta["expansion"],
            "tracking_tag": meta["tracking_tag"],
            "pi": (meta["principal_investigator"] or {}).get("name", ""),
            "has_metadata": True,
        }
    return {
        "campaign": campaign,
        "label": info.get("label", campaign.upper()),
        "expansion": info.get("long_name", ""),
        "tracking_tag": "",
        "pi": "",
        "has_metadata": False,
    }


def load_instrument_metadata() -> dict:
    """Instrument metadata keyed by instrument id."""
    raw = _load_cached(Path(INSTRUMENT_YAML))
    out: dict = {}
    if not raw:
        return out
    entries = raw if isinstance(raw, list) else [raw]
    for entry in entries:
        if isinstance(entry, dict):
            for key, body in entry.items():
                if isinstance(body, dict):
                    out[key] = body
    return out


def flatten_percentages(items: Any) -> list:
    """``[{'Atmospheric': '100%'}, ...]`` -> ``[('Atmospheric', '100%'), ...]``.

    Nested forms (research_area) are flattened to ``"Parent - Child"`` keys.
    Entries with a zero or empty share are dropped.
    """
    out: list = []
    if not items:
        return out
    if isinstance(items, dict):
        items = [items]
    for item in items:
        if not isinstance(item, dict):
            continue
        for key, value in item.items():
            if isinstance(value, list):
                for sub in value:
                    if isinstance(sub, dict):
                        for subkey, subvalue in sub.items():
                            if _nonzero(subvalue):
                                out.append((f"{key} - {subkey}", str(subvalue)))
            elif _nonzero(value):
                out.append((key, str(value)))
    return out


def _nonzero(value: Any) -> bool:
    if value in (None, "", 0):
        return False
    text = str(value).strip().rstrip("%").strip()
    try:
        return float(text) != 0.0
    except ValueError:
        return bool(text)
