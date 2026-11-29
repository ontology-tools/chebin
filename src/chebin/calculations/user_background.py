"""A restricted background built from your own list of measured metabolites.

Each entry (a ChEBI ID, SMILES or InChI) is linked to ChEBI with the same rules
as the built-in restricted backgrounds (see ``DATA_WORKFLOW.md``):

1. a ChEBI ID is used as it is (an obsolete one is replaced by its successor);
2. a structure is looked up in the LOTUS mapping cache by InChIKey, when that
   cache exists (``<data>/lotus/structure_to_chebi.tsv``), which saves the API
   calls for the ~227,000 structures in LOTUS;
3. otherwise: an exact InChIKey, then SMILES, match to a ChEBI leaf (lowest
   ChEBI ID on ties), then ChEBI Lookup, then the skeleton match
   (stereoisomers), then Chebifier's predicted parents;
4. its ChEBI IDs are turned into leaves as for every background: the deepest
   IDs only, a leaf is kept, a class is replaced by its leaves, and an entry
   whose classes together have more than ``LEAF_EXPANSION_LIMIT`` (150) leaves
   adds none (``over_cap``).

The result has the ``narrow_leaves`` list every restricted-background function
reads, plus ``entries`` (entry -> its ChEBI IDs, status and leaves) and a
summary. Save it and pass the path as ``narrow_background_leaves_json``::

    from chebin.calculations.user_background import build_user_background

    build_user_background(
        ["CHEBI:17234", "CCO", "InChI=1S/CH4/h1H4"],
        out_path="my_background.json",
    )
    run_narrow_background_enrichment_analysis(
        study_set,
        narrow_background_leaves_json="my_background.json",
    )

Entry statuses: ``ok`` (has leaves), ``over_cap``, ``unresolved`` (no ChEBI
match), ``unknown_id`` (a ChEBI ID without structure leaves, e.g. a role or an
ID not in this ChEBI release), ``invalid_structure`` (RDKit can't read it),
``unrecognised`` (neither a ChEBI ID nor a structure) and ``lookup_failed``
(the Chebifier API could not be used; trying again later may work).
"""

from __future__ import annotations

import csv
import io
import json
import os
import threading
import time
from collections import Counter
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path
from typing import cast

from chebin.calculations.chebi_ids import to_chebi_curie
from chebin.calculations.predicted_parents import LEAF_EXPANSION_LIMIT
from chebin.config import data_path

IRI_PREFIX = "http://purl.obolibrary.org/obo/"
STATUSES = (
    "ok",
    "over_cap",
    "unresolved",
    "unknown_id",
    "invalid_structure",
    "unrecognised",
    "lookup_failed",
)
#: Column names (case-insensitive) that hold the entries in an uploaded table,
#: in order of preference within a row.
ENTRY_COLUMNS = (
    "chebi",
    "chebi_id",
    "chebi id",
    "chebiid",
    "smiles",
    "inchi",
)

_lock = threading.Lock()
_cache: dict[str, tuple[object, object]] = {}


# --- Reading entries --------------------------------------------------------


def split_entries(line: str) -> list[str]:
    """Split a line into entries on whitespace and commas (InChIs kept whole).

    The same rule as the study set: an InChI contains commas but never
    whitespace, so commas only separate tokens that aren't InChIs.
    """
    entries = []
    for token in line.split():
        if token.startswith("InChI="):
            entries.append(token)
        else:
            entries.extend(part for part in token.split(",") if part)
    return entries


def entries_from_text(text: str) -> list[str]:
    """Entries typed in a box: one or more per line, like the study set."""
    from chebin.calculations.chebi_ids import collapse_chebi_prefixes

    entries: list[str] = []
    for line in text.splitlines():
        entries.extend(split_entries(collapse_chebi_prefixes(line.strip())))
    return entries


def entries_from_table(text: str, delimiter: str) -> list[str]:
    """Entries from a CSV/TSV: a column named chebi/smiles/inchi, or the first.

    With several such columns, each row takes its first non-empty one in the
    order of :data:`ENTRY_COLUMNS` (e.g. the ChEBI ID, else the SMILES). Without
    a recognised header, the first column is used, including the first row.
    """
    rows = [row for row in csv.reader(io.StringIO(text), delimiter=delimiter) if row]
    if not rows:
        return []
    header = [cell.strip().casefold() for cell in rows[0]]
    columns = [header.index(name) for name in ENTRY_COLUMNS if name in header]
    if columns:
        body = rows[1:]
    else:
        columns, body = [0], rows
    entries = []
    for row in body:
        for column in columns:
            value = row[column].strip() if column < len(row) else ""
            if value:
                entries.append(value)
                break
    return entries


def read_background_entries(
    source: str | os.PathLike[str],
    name: str | None = None,
) -> list[str]:
    """Entries from a file: ``.csv``, ``.tsv`` or plain text (one per line).

    ``source`` is a path; ``name`` (optional) is used for the file type instead
    of the path, e.g. for an upload saved under another name.
    """
    path = Path(source)
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    return entries_from_upload(text, name or path.name)


def entries_from_upload(text: str, filename: str) -> list[str]:
    """Entries from the text of an uploaded file, by its extension."""
    suffix = Path(filename or "").suffix.casefold()
    if suffix == ".csv":
        return entries_from_table(text, ",")
    if suffix == ".tsv":
        return entries_from_table(text, "\t")
    return entries_from_text(text)


def unique_entries(entries: Iterable[str]) -> list[str]:
    """Stripped, non-empty entries in their first-seen order."""
    return list(dict.fromkeys(e.strip() for e in entries if e and e.strip()))


# --- Shared, loaded once ----------------------------------------------------


def _cached[T](key: str, stamp: object, load: Callable[[], T]) -> T:
    """``load()`` once per ``stamp`` (e.g. the file's mtime)."""
    with _lock:
        hit = _cache.get(key)
        if hit is None or hit[0] != stamp:
            hit = (stamp, load())
            _cache[key] = hit
        return cast("T", hit[1])


def _mtime(path: str | Path) -> float | None:
    try:
        return os.path.getmtime(path)
    except OSError:
        return None


def _data_dir() -> Path:
    return Path(data_path("chebi_parent_map.json")).parent


def _leaf_expander():
    from chebin.preparing_data.lotus.build_background import LeafExpander

    folder = _data_dir()
    stamp = (str(folder), _mtime(folder / "class_to_leaf_descendants_map.json"))
    return _cached("expander", stamp, lambda: LeafExpander(folder))


def _leaf_maps():
    from chebin.preparing_data.lotus.map_structures import load_leaf_maps
    from chebin.preparing_data.skeleton_match import load_skeleton_index

    folder = _data_dir()
    inchikeys = folder / "removed_leaf_classes_with_inchikeys.csv"
    smiles = folder / "removed_leaf_classes_with_smiles.csv"
    stamp = (str(folder), _mtime(inchikeys), _mtime(smiles))
    return _cached(
        "leaf_maps",
        stamp,
        lambda: (*load_leaf_maps(inchikeys, smiles), load_skeleton_index(inchikeys)),
    )


def _lotus_cache() -> dict[str, tuple[str, str]]:
    """InChIKey -> (ChEBI IDs, source) from the LOTUS mapping cache, if any."""
    path = _data_dir() / "lotus" / "structure_to_chebi.tsv"
    if not path.exists():
        return {}

    def load() -> dict[str, tuple[str, str]]:
        import pandas as pd

        cache = pd.read_csv(
            path,
            sep="\t",
            usecols=["inchikey", "chebi_ids", "source"],
            dtype=str,
            keep_default_na=False,
        ).drop_duplicates("inchikey", keep="last")
        cache = cache[cache["source"] != "error"]
        return {
            inchikey: (chebi_ids, source)
            for inchikey, chebi_ids, source in zip(
                cache["inchikey"],
                cache["chebi_ids"],
                cache["source"],
            )
        }

    return _cached("lotus_cache", (str(path), _mtime(path)), load)


#: Results of API lookups in this process, by InChIKey, so the same structure
#: isn't sent to Chebifier again for the next background.
_api_memo: dict[str, dict] = {}


# --- Linking one entry ------------------------------------------------------


def _parse_structure(entry: str):
    """(InChIKey, SMILES candidates) of a SMILES/InChI, or None if unreadable."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import inchi

    RDLogger.DisableLog("rdApp.*")  # ty: ignore[unresolved-attribute]
    try:
        mol = (
            Chem.MolFromInchi(entry)
            if entry.startswith("InChI=")
            else Chem.MolFromSmiles(entry)
        )
        if mol is None:
            return None
        inchikey = inchi.MolToInchiKey(mol)
        canonical = Chem.MolToSmiles(mol)
    except Exception:  # noqa: BLE001 -- RDKit raises on some malformed input
        return None
    finally:
        RDLogger.EnableLog("rdApp.*")  # ty: ignore[unresolved-attribute]
    if not inchikey:
        return None
    candidates = [entry] if not entry.startswith("InChI=") else []
    if canonical and canonical not in candidates:
        candidates.append(canonical)
    return inchikey, candidates


def _link_locally(entry: str, use_lotus_cache: bool) -> dict:
    """Everything that needs no network. ``source`` is None when the API is next."""
    curie = to_chebi_curie(entry)
    if curie is not None or entry.startswith(IRI_PREFIX):
        chebi_id = (curie or entry.rsplit("/", 1)[-1]).replace(":", "_", 1)
        return {"chebi_ids": chebi_id, "source": "chebi_id"}

    from chebin.calculations.smiles_lookup import is_smiles
    from chebin.preparing_data.lotus.map_structures import local_match

    if not (entry.startswith("InChI=") or is_smiles(entry)):
        return {"status": "unrecognised"}
    parsed = _parse_structure(entry)
    if parsed is None:
        return {"status": "invalid_structure"}
    inchikey, candidates = parsed
    linked: dict = {"inchikey": inchikey, "smiles": candidates}
    if use_lotus_cache:
        hit = _lotus_cache().get(inchikey)
        if hit is not None:
            return {**linked, "chebi_ids": hit[0], "source": f"lotus_cache:{hit[1]}"}
    inchikey_map, smiles_map, _ = _leaf_maps()
    match = local_match(inchikey, candidates, inchikey_map, smiles_map)
    if match is not None:
        return {**linked, **match}
    if inchikey in _api_memo:
        return {**linked, **_api_memo[inchikey]}
    return {**linked, "source": None}


def _link_via_api(linked: dict, timeout: int) -> dict:
    """ChEBI Lookup, then the skeleton match, then Chebifier's parents."""
    from chebin.preparing_data.lotus.map_structures import resolve_via_api
    from chebin.preparing_data.skeleton_match import SKELETON_SOURCE, skeleton_match

    result = resolve_via_api(linked["smiles"], timeout)
    if result["source"] == "error":
        return {**linked, "source": "error", "error": result.get("error")}
    if result["source"] == "chebifier_parents":
        leaves = skeleton_match(linked["inchikey"], _leaf_maps()[2])
        if leaves:
            result = {"chebi_ids": "|".join(leaves), "source": SKELETON_SOURCE}
    memo = {"chebi_ids": result.get("chebi_ids", ""), "source": result["source"]}
    _api_memo[linked["inchikey"]] = memo
    return {**linked, **memo}


def _link_offline(linked: dict) -> dict:
    """Without the API: only the skeleton match is left to try."""
    from chebin.preparing_data.skeleton_match import SKELETON_SOURCE, skeleton_match

    leaves = skeleton_match(linked["inchikey"], _leaf_maps()[2])
    if leaves:
        return {**linked, "chebi_ids": "|".join(leaves), "source": SKELETON_SOURCE}
    return {**linked, "source": "not_looked_up"}


def _finish(linked: dict, expander) -> dict:
    """Turn a linked entry into its leaves, with a status."""
    entry = {
        key: linked[key] for key in ("inchikey", "source", "error") if linked.get(key)
    }
    if "status" in linked:
        return {**entry, "status": linked["status"]}
    if linked.get("source") == "error":
        return {**entry, "status": "lookup_failed"}
    result = expander.expand([linked.get("chebi_ids") or ""])
    entry["status"] = result["status"]
    if result.get("chebi_ids"):
        entry["chebi_ids"] = result["chebi_ids"]
    if result["status"] == "ok":
        entry["n_leaves"] = result["n_leaves"]
        entry["leaves"] = result["leaves"]
    elif result["status"] == "over_cap":
        entry["class_leaf_counts"] = result["class_leaf_counts"]
    return entry


# --- Building ---------------------------------------------------------------


def build_user_background(
    entries: Iterable[str],
    out_path: str | os.PathLike[str] | None = None,
    *,
    use_api: bool = True,
    use_lotus_cache: bool = True,
    workers: int = 4,
    timeout: int = 60,
    progress: Callable[[int, int], None] | None = None,
) -> dict:
    """Build a restricted background from your own entries; return its payload.

    Args:
        entries: ChEBI IDs, SMILES and/or InChI (duplicates are ignored). Read
            a file with :func:`read_background_entries`.
        out_path: Save the JSON here (written atomically), to pass as
            ``narrow_background_leaves_json``.
        use_api: Look structures up with ChEBI Lookup / Chebifier when nothing
            local matches. Off: such structures get ``unresolved``, with
            source ``not_looked_up``.
        use_lotus_cache: Reuse the LOTUS mapping cache when it exists.
        workers, timeout: Parallel API requests, and their timeout in seconds.
        progress: Called as ``progress(done, total)`` while entries are linked.

    There is no limit on the number of entries; structures that need the API
    take about a second each (``workers`` at a time).
    """
    t0 = time.perf_counter()
    unique = unique_entries(entries)
    total = len(unique)
    expander = _leaf_expander()
    linked: dict[str, dict] = {}
    done = 0

    def report() -> None:
        if progress is not None:
            progress(done, total)

    report()
    pending = []
    for entry in unique:
        result = _link_locally(entry, use_lotus_cache)
        if result.get("source", "") is None:
            pending.append((entry, result))
            continue
        linked[entry] = result
        done += 1
    report()

    if pending and use_api:
        with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
            futures = {
                pool.submit(_link_via_api, result, timeout): entry
                for entry, result in pending
            }
            for future in as_completed(futures):
                linked[futures[future]] = future.result()
                done += 1
                report()
    else:
        for entry, result in pending:
            linked[entry] = _link_offline(result)
            done += 1
        report()

    finished = {entry: _finish(linked[entry], expander) for entry in unique}
    narrow_leaves = sorted(
        {leaf for entry in finished.values() for leaf in entry.get("leaves", [])},
    )
    statuses = Counter(entry["status"] for entry in finished.values())
    from chebin.calculations.smiles_lookup import CHEBIFIER_CLASSIFY_MODEL

    payload = {
        "kind": "user",
        "label": "Your own background",
        "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "seconds": round(time.perf_counter() - t0, 2),
        "chebifier_model": CHEBIFIER_CLASSIFY_MODEL,
        "leaf_expansion_limit": LEAF_EXPANSION_LIMIT,
        "lotus_cache_used": bool(use_lotus_cache and _lotus_cache()),
        "counts": {
            "entries": total,
            **{status: statuses.get(status, 0) for status in STATUSES},
            "leaves": len(narrow_leaves),
        },
        "narrow_leaves": narrow_leaves,
        "entries": finished,
    }
    if out_path is not None:
        save_background(payload, out_path)
    return payload


def save_background(payload: dict, out_path: str | os.PathLike[str]) -> Path:
    """Write the payload atomically (``.part`` then rename)."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(out_path.name + ".part")
    tmp.write_text(json.dumps(payload, indent=1))
    tmp.replace(out_path)
    return out_path


def load_background_upload(text: str) -> dict:
    """A background JSON downloaded earlier, checked; raises ValueError if not one.

    Only its leaves are trusted: ``narrow_leaves`` is filtered to the leaves in
    the current ChEBI data (the ChEBI release may have changed since).
    """
    try:
        payload = json.loads(text)
    except json.JSONDecodeError as err:
        msg = f"Not a background file: {err}"
        raise ValueError(msg) from err
    leaves = payload.get("narrow_leaves") if isinstance(payload, dict) else None
    if not isinstance(leaves, list) or not all(isinstance(x, str) for x in leaves):
        msg = "Not a background file: it has no 'narrow_leaves' list"
        raise ValueError(msg)
    known = _leaf_expander().leaf_iris
    kept = sorted({leaf for leaf in leaves if leaf in known})
    payload["narrow_leaves"] = kept
    payload.setdefault("counts", {})
    payload["counts"]["leaves"] = len(kept)
    payload["counts"]["leaves_not_in_this_chebi"] = len(set(leaves)) - len(kept)
    payload.setdefault("label", "Your own background")
    payload["kind"] = "user"
    return payload
