"""Restricted backgrounds for any LOTUS taxon, chosen by name ``lotus:Q<number>``.

Used by the website (search box, on-demand build, labels) and by
:func:`chebin.calculations.data_files.resolve_narrow_background_leaves_json`,
so ``narrow_background_leaves_json="lotus:Q843136"`` also works in the package.

Needs the files in ``<data>/lotus/`` made by the LOTUS pipeline (see
``DATA_WORKFLOW.md``): ``taxon_index.csv`` (which taxa can be chosen, with
their sizes) and the compound table the backgrounds are built from. Only taxa
in the index can be chosen. A background is built the first time it is asked
for (a few hundredths of a second for a species, a few seconds for the largest
taxa) and saved in ``<data>/lotus/backgrounds/``; the monthly data update
clears that folder.
"""

from __future__ import annotations

import json
import re
import threading
from pathlib import Path

import pandas as pd

from chebin.config import data_path

LOTUS_PREFIX = "lotus:"
LOTUS_SUBDIR = "lotus"
TAXON_INDEX_FILE = "taxon_index.csv"
#: A taxon whose background comes from fewer compounds than this is flagged in
#: the search results: it says little about the organism as a whole.
FEW_COMPOUNDS = 20
#: LOTUS taxa that are exactly one of the quick options: choosing them in the
#: search selects the quick option (same file, same leaves).
QUICK_OPTION_FOR_TAXON = {"Q158695": "arabidopsis_thaliana"}
#: LOTUS taxa that have curated quick options built from more than LOTUS.
LOTUS_ONLY_NOTE = {
    "Q15978631": (
        "LOTUS only. The two Homo sapiens backgrounds above also use HMDB or Recon3D."
    ),
}

_lock = threading.Lock()
_cache: dict[str, tuple[float, object]] = {}


class LotusBackgroundError(ValueError):
    """The LOTUS data is missing, or the taxon can't be chosen."""


def lotus_dir() -> Path:
    return Path(data_path(LOTUS_SUBDIR))


def is_lotus_background(value: object) -> bool:
    return isinstance(value, str) and value.startswith(LOTUS_PREFIX)


def lotus_qid(value: str) -> str:
    """``"lotus:Q843136"`` (or ``"lotus:843136"``) -> ``"Q843136"``."""
    text = value.removeprefix(LOTUS_PREFIX).strip()
    if not re.fullmatch(r"[Qq]?\d+", text):
        msg = f"Not a LOTUS background: {value!r} (expected lotus:Q<number>)"
        raise LotusBackgroundError(msg)
    return "Q" + text.lstrip("Qq")


def _cached(key: str, path: Path, load):
    """Load ``path`` once, and again whenever the file changes (monthly update)."""
    mtime = path.stat().st_mtime
    with _lock:
        hit = _cache.get(key)
        if hit is None or hit[0] != mtime:
            _cache[key] = (mtime, load())
        return _cache[key][1]


def available() -> bool:
    folder = lotus_dir()
    return (folder / TAXON_INDEX_FILE).exists() and (
        folder / "compound_leaves.tsv"
    ).exists()


def taxon_index() -> pd.DataFrame:
    """The taxa that can be chosen, indexed by QID (``"Q158695"``)."""
    path = lotus_dir() / TAXON_INDEX_FILE
    if not path.exists():
        msg = f"No LOTUS taxon index at {path}"
        raise LotusBackgroundError(msg)

    def load() -> pd.DataFrame:
        index = pd.read_csv(path)
        index["qid"] = "Q" + index["taxon"].astype(str)
        for column in ("scientific_name", "common_name", "rank", "kingdom"):
            index[column] = index[column].fillna("").astype(str)
        index["names"] = (
            index["scientific_name"] + "|" + index["common_name"]
        ).str.casefold()
        return index.set_index("qid", drop=False)

    return _cached("index", path, load)


def taxon_info(value: str) -> dict:
    """Name, rank and size of a choosable taxon; raises if it isn't one."""
    qid = lotus_qid(value)
    index = taxon_index()
    if qid not in index.index:
        msg = f"{qid} is not a LOTUS taxon with a background of at least 100 leaves"
        raise LotusBackgroundError(msg)
    return _describe(index.loc[qid])


def _describe(row: pd.Series) -> dict:
    qid = str(row["qid"])
    names = str(row["scientific_name"]).split("|")
    commons = [c for c in str(row["common_name"]).split("|") if c]
    n_with_leaves = int(row["n_compounds_with_leaves"])
    return {
        "value": QUICK_OPTION_FOR_TAXON.get(qid, LOTUS_PREFIX + qid),
        "qid": qid,
        "name": names[0],
        "common_name": commons[0] if commons else None,
        "rank": str(row["rank"]).split("|")[0] or None,
        "kingdom": row["kingdom"] or None,
        "n_compounds": int(row["n_compounds"]),
        "n_compounds_with_leaves": n_with_leaves,
        "n_leaves": int(row["n_leaves"]),
        "few_compounds": n_with_leaves < FEW_COMPOUNDS,
        "note": LOTUS_ONLY_NOTE.get(qid),
    }


def search_taxa(query: str, limit: int = 20) -> list[dict]:
    """Taxa whose scientific or common name contains ``query``, best first.

    Exact names first, then names starting with the query, then the rest;
    within each, the larger backgrounds first. A QID finds that taxon.
    """
    text = (query or "").strip().casefold()
    if len(text) < 2:
        return []
    index = taxon_index()
    if re.fullmatch(r"q\d+", text):
        qid = text.upper()
        return [_describe(index.loc[qid])] if qid in index.index else []
    hits = index[index["names"].str.contains(text, regex=False)]
    if hits.empty:
        return []
    parts = hits["names"].str.split("|")
    exact = parts.map(lambda names: text in names)
    starts = parts.map(lambda names: any(n.startswith(text) for n in names))
    hits = hits.assign(
        _rank=(~exact).astype(int) + (~starts).astype(int),
    ).sort_values(["_rank", "n_leaves"], ascending=[True, False])
    return [_describe(row) for _, row in hits.head(limit).iterrows()]


def _lotus_data():
    from chebin.preparing_data.lotus.build_background import LotusData
    from chebin.preparing_data.lotus.compound_table import MANIFEST_FILE

    folder = lotus_dir()
    return _cached("data", folder / MANIFEST_FILE, lambda: LotusData(folder))


def background_json(value: str) -> str:
    """Path of the leaves JSON for ``lotus:Q…``, building it if needed."""
    from chebin.preparing_data.lotus.build_background import (
        background_path,
        build_background,
    )

    info = taxon_info(value)
    if not available():
        msg = f"The LOTUS data in {lotus_dir()} is incomplete"
        raise LotusBackgroundError(msg)
    path = background_path(lotus_dir(), info["qid"])
    if not path.exists():
        data = _lotus_data()
        with _lock:
            if not path.exists():
                build_background(info["qid"], data.lotus_dir, path, data=data)
    return str(path)


def background_metadata(value: str) -> dict:
    """What the results page shows about a LOTUS background (no leaf list)."""
    info = taxon_info(value)
    manifest_path = lotus_dir() / "manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    return {
        **info,
        "lotus_downloaded_at": (manifest.get("downloaded_at") or "")[:10] or None,
        "wikidata_url": f"https://www.wikidata.org/wiki/{info['qid']}",
    }
