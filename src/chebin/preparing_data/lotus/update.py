"""Monthly update of the any-organism LOTUS data, without remapping everything.

The full mapping (``jobs/run_lotus_all.sh``, about 2h20) is done once; this
keeps it current after each ChEBI update. It runs at the end of
``create_all_files`` and can also be run on its own. Steps:

1. **Download** all of LOTUS again (``download_all``). Into a temporary folder
   first: the previous snapshot is only replaced when every query succeeded,
   so a QLever outage keeps last month's tables.
2. **Recheck** the cached structures against the new ChEBI leaves: exact
   InChIKey/SMILES match, then the skeleton match. No API calls. It catches
   compounds that ChEBI added since they were mapped (``chebifier_parents``,
   skeleton matches, ``unresolved``), and exact matches that now point to
   another entry (several leaves sharing an InChIKey: the lowest ID wins).
3. **Model check**: send a fixed sample of ``chebifier_parents`` structures
   to Chebifier again and compare with the cache. The ``best_model`` alias can
   point to a new model without its name changing; if more than
   ``--threshold`` of the sample now gets other parents, a warning says a full
   remap is due (``sbatch jobs/run_lotus_all.sh --remap``). The result is saved
   in ``model_check.json``. A changed ChEBI Lookup result is counted apart.
4. **Map new structures** only (``map_structures`` skips cached InChIKeys).
   Without a cache (e.g. on a new server) every structure is mapped here:
   the one-off full mapping, about 2-3 hours, with steps 2-3 skipped.
5. **Expand every compound** to its leaves again (``compound_table``) and
   **index the taxa** (``taxon_index``): both depend on the ChEBI files.
6. **Clear** the backgrounds built on demand (``backgrounds/``): they were
   built with the previous ChEBI files.

Usage::

    python -m chebin.preparing_data.lotus.update
    python -m chebin.preparing_data.lotus.update --no-download --no-model-check
"""

import argparse
import csv
import hashlib
import json
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from chebin.preparing_data.lotus.compound_table import build_compound_table
from chebin.preparing_data.lotus.download_all import download_all_lotus
from chebin.preparing_data.lotus.map_structures import (
    CACHE_COLUMNS,
    _format_seconds,
    _now,
    load_leaf_maps,
    local_match,
    map_structures,
    resolve_via_api,
    smiles_candidates_by_inchikey,
)
from chebin.preparing_data.lotus.taxon_index import build_taxon_index
from chebin.preparing_data.skeleton_match import (
    SKELETON_SOURCE,
    load_skeleton_index,
    skeleton_match,
)

#: The LOTUS download (``download_all``).
LOTUS_FILES = (
    "structures.csv",
    "occurrences.csv",
    "references.csv",
    "taxonomy.csv",
    "taxon_parents.csv",
    "manifest.json",
)
#: The mapping cache and its run log.
CACHE_FILES = ("structure_to_chebi.tsv", "structure_to_chebi_manifest.json")
#: Cache sources that a new ChEBI release can change. Lookup hits are kept:
#: they come from ChEBI Lookup itself (lowest ID when there are several).
RECHECK_SOURCES = (
    "inchikey",
    "smiles",
    "chebifier_parents",
    SKELETON_SOURCE,
    "unresolved",
)
MODEL_CHECK_FILE = "model_check.json"


def _ids(value: object) -> frozenset[str]:
    if not isinstance(value, str):
        return frozenset()
    return frozenset(part for part in value.split("|") if part)


def _last_rows(cache_path: Path) -> pd.DataFrame:
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    return cache.drop_duplicates("inchikey", keep="last")


def _log_run(cache_path: Path, run: dict) -> None:
    manifest_path = cache_path.with_name(cache_path.stem + "_manifest.json")
    runs = json.loads(manifest_path.read_text()) if manifest_path.exists() else []
    runs.append(run)
    manifest_path.write_text(json.dumps(runs, indent=2))


def carry_over(old_lotus_dir: str | Path, new_lotus_dir: str | Path) -> list[str]:
    """Copy the cache and the last download into a new data folder.

    Used by ``create_all_files_with_backup``, which builds a fresh data folder
    and moves the old one aside. Built backgrounds are not copied (stale).
    """
    old_lotus_dir, new_lotus_dir = Path(old_lotus_dir), Path(new_lotus_dir)
    copied = []
    for name in (*CACHE_FILES, *LOTUS_FILES):
        if (old_lotus_dir / name).exists():
            new_lotus_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(old_lotus_dir / name, new_lotus_dir / name)
            copied.append(name)
    return copied


def download_fresh(lotus_dir: str | Path) -> bool:
    """Download all of LOTUS; replace the snapshot only if everything worked."""
    lotus_dir = Path(lotus_dir)
    lotus_dir.mkdir(parents=True, exist_ok=True)
    tmp = lotus_dir / ".download"
    shutil.rmtree(tmp, ignore_errors=True)
    try:
        download_all_lotus(tmp)
    except Exception as err:
        shutil.rmtree(tmp, ignore_errors=True)
        if (lotus_dir / "structures.csv").exists():
            print(
                f"WARNING: LOTUS download failed ({type(err).__name__}: {err}); "
                "keeping the previous snapshot.",
                file=sys.stderr,
            )
            return False
        raise
    for name in LOTUS_FILES:
        (tmp / name).replace(lotus_dir / name)
    shutil.rmtree(tmp, ignore_errors=True)
    return True


def recheck_cache(
    lotus_dir: str | Path,
    inchikeys_csv: str | Path,
    smiles_csv: str | Path,
    cache_path: str | Path | None = None,
    smiles_order: str = "isomeric-first",
) -> dict[str, int]:
    """Match cached structures to the current ChEBI leaves again.

    Appends a row (later rows win) for each InChIKey whose exact
    InChIKey/SMILES match is new or now points to another entry, or, for
    ``chebifier_parents`` and skeleton rows, whose skeleton match is new or
    changed (e.g. isotope-labelled leaves are no longer included). A skeleton
    row without a skeleton match any more goes back to its last
    ``chebifier_parents`` row. An exact match that is gone is kept (the ID is replaced through
    ``chebi_replaced_by_map.json`` when the background is built). No API
    calls. Returns counts per change (``old source -> new source``).
    """
    lotus_dir = Path(lotus_dir)
    cache_path = Path(cache_path or lotus_dir / "structure_to_chebi.tsv")
    t0 = time.perf_counter()
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    last = cache.drop_duplicates("inchikey", keep="last")
    rows = last[last["source"].isin(RECHECK_SOURCES)]
    parents_rows = {
        row["inchikey"]: row
        for row in cache[cache["source"] == "chebifier_parents"].to_dict("records")
    }

    structures = pd.read_csv(lotus_dir / "structures.csv", dtype=str)
    structures = structures[structures["inchikey"].isin(set(rows["inchikey"]))]
    candidates = smiles_candidates_by_inchikey(structures, smiles_order)
    inchikey_map, smiles_map = load_leaf_maps(inchikeys_csv, smiles_csv)
    skeleton_index = load_skeleton_index(inchikeys_csv)

    counts: dict[str, int] = {}
    with open(cache_path, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CACHE_COLUMNS, delimiter="\t")
        for row in rows.to_dict("records"):
            inchikey, source = row["inchikey"], row["source"]
            smiles = candidates.get(inchikey, [])
            match = local_match(inchikey, smiles, inchikey_map, smiles_map)
            if match is None and source in ("chebifier_parents", SKELETON_SOURCE):
                leaves = skeleton_match(inchikey, skeleton_index)
                if leaves and frozenset(leaves) != _ids(row["chebi_ids"]):
                    match = {"chebi_ids": "|".join(leaves), "source": SKELETON_SOURCE}
                elif not leaves and source == SKELETON_SOURCE:
                    previous = parents_rows.get(inchikey)
                    if previous is not None:
                        match = {
                            "chebi_ids": previous["chebi_ids"],
                            "source": "chebifier_parents",
                        }
            unchanged = match is not None and (
                match["source"] == source
                and _ids(match["chebi_ids"]) == _ids(row["chebi_ids"])
            )
            if match is None or unchanged:
                continue
            writer.writerow(
                {
                    **{k: ("" if pd.isna(v) else v) for k, v in row.items()},
                    "error": "",
                    **match,
                    "resolved_at": _now(),
                },
            )
            key = f"{source} -> {match['source']}"
            counts[key] = counts.get(key, 0) + 1

    seconds = round(time.perf_counter() - t0, 1)
    _log_run(
        cache_path,
        {
            "finished_at": _now(),
            "action": "recheck_against_chebi",
            "seconds_total": seconds,
            "rows_checked": len(rows),
            "changed": counts,
        },
    )
    print(
        f"Recheck: {sum(counts.values())} of {len(rows)} rechecked InChIKeys "
        f"now map to other ChEBI IDs ({seconds} s): {counts}",
    )
    return counts


def _sample_key(inchikey: str) -> str:
    return hashlib.sha256(inchikey.encode()).hexdigest()


def check_chebifier_model(
    lotus_dir: str | Path,
    cache_path: str | Path | None = None,
    sample_size: int = 200,
    threshold: float = 0.05,
    workers: int = 10,
    timeout: int = 120,
) -> dict:
    """Re-run a fixed sample of ``chebifier_parents`` structures and compare.

    The sample is the same every month (lowest hash of the InChIKey), as long
    as those structures are still ``chebifier_parents`` rows. Each structure is
    sent exactly as it was mapped (``smiles_used``) through the same Lookup ->
    classify path. Outcomes: ``same``, ``different_parents`` (the model gives
    other parents), ``now_lookup`` (ChEBI Lookup now finds the structure: a
    newer ChEBI release on the server, not a model change), ``other`` and
    ``error``. Saves and returns the summary.
    """
    lotus_dir = Path(lotus_dir)
    cache_path = Path(cache_path or lotus_dir / "structure_to_chebi.tsv")
    t0 = time.perf_counter()
    last = _last_rows(cache_path)
    parents = last[last["source"] == "chebifier_parents"].copy()
    parents["key"] = parents["inchikey"].map(_sample_key)
    sample = parents.sort_values("key").head(sample_size)

    def run(row: dict) -> str:
        result = resolve_via_api(str(row["smiles_used"]).split("|"), timeout)
        if result["source"] == "error":
            return "error"
        if result["source"] == "lookup":
            return "now_lookup"
        if result["source"] != "chebifier_parents":
            return "other"
        same = _ids(result.get("chebi_ids")) == _ids(row["chebi_ids"])
        return "same" if same else "different_parents"

    records = sample.to_dict("records")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        outcomes = list(pool.map(run, records))
    counts = {o: outcomes.count(o) for o in sorted(set(outcomes))}
    answered = len(outcomes) - counts.get("error", 0)
    changed = counts.get("different_parents", 0)
    fraction = changed / answered if answered else None
    if not answered or answered < len(outcomes) / 2:
        verdict = "check_failed"
    elif fraction is not None and fraction > threshold:
        verdict = "model_probably_changed"
    else:
        verdict = "ok"
    summary = {
        "checked_at": _now(),
        "sample_size": len(records),
        "counts": counts,
        "fraction_different_parents": None if fraction is None else round(fraction, 4),
        "threshold": threshold,
        "verdict": verdict,
        "examples_different": [
            row["inchikey"]
            for row, outcome in zip(records, outcomes)
            if outcome == "different_parents"
        ][:10],
        "seconds": round(time.perf_counter() - t0, 1),
    }
    (lotus_dir / MODEL_CHECK_FILE).write_text(json.dumps(summary, indent=2))
    _log_run(cache_path, {"action": "chebifier_model_check", **summary})
    print(f"Chebifier model check: {verdict} {counts} ({summary['seconds']} s)")
    if verdict == "model_probably_changed":
        print(
            f"WARNING: {changed} of {answered} sampled structures now get other "
            "Chebifier parents than in the cache: the model behind best_model "
            "has probably changed. The cache now mixes models; remap everything "
            "with: sbatch jobs/run_lotus_all.sh --remap",
            file=sys.stderr,
        )
    elif verdict == "check_failed":
        print(
            "WARNING: the Chebifier model check could not reach the API for "
            "most of the sample; model change unknown.",
            file=sys.stderr,
        )
    return summary


def clear_built_backgrounds(lotus_dir: str | Path) -> int:
    """Delete the backgrounds built on demand (stale after a ChEBI update)."""
    folder = Path(lotus_dir) / "backgrounds"
    removed = 0
    for path in folder.glob("*.json") if folder.exists() else []:
        path.unlink()
        removed += 1
    return removed


def update_lotus(
    lotus_dir: str | Path = "data/lotus",
    data_dir: str | Path = "data",
    download: bool = True,
    model_check: bool = True,
    workers: int = 10,
) -> dict:
    """Run the monthly LOTUS steps (see the module docstring)."""
    lotus_dir, data_dir = Path(lotus_dir), Path(data_dir)
    t0 = time.perf_counter()
    cache_path = lotus_dir / "structure_to_chebi.tsv"
    inchikeys_csv = data_dir / "removed_leaf_classes_with_inchikeys.csv"
    smiles_csv = data_dir / "removed_leaf_classes_with_smiles.csv"
    report: dict = {"started_at": _now()}

    # No cache yet (e.g. a new server): map everything now. The mapping is
    # resumable, so an interrupted first run continues on the next one.
    full_mapping = not cache_path.exists()
    lotus_dir.mkdir(parents=True, exist_ok=True)
    report["full_mapping"] = full_mapping
    if full_mapping:
        print(
            f"No mapping cache at {cache_path}: mapping all of LOTUS now. This "
            "takes about 2-3 hours (Chebifier API, "
            f"{workers} parallel requests).",
            flush=True,
        )

    timings: dict[str, float] = {}

    def timed(name, func, *args, **kwargs):
        start = time.perf_counter()
        result = func(*args, **kwargs)
        timings[name] = round(time.perf_counter() - start, 1)
        return result

    if download or not (lotus_dir / "structures.csv").exists():
        report["downloaded"] = timed("download", download_fresh, lotus_dir)
    if not full_mapping:
        report["recheck"] = timed(
            "recheck",
            recheck_cache,
            lotus_dir,
            inchikeys_csv,
            smiles_csv,
            cache_path,
        )
    if model_check and not full_mapping:
        report["model_check"] = timed(
            "model_check",
            check_chebifier_model,
            lotus_dir,
            cache_path,
            workers=workers,
        )["verdict"]
    run = timed(
        "map_new_structures",
        map_structures,
        lotus_dir,
        cache_path,
        inchikeys_csv=inchikeys_csv,
        smiles_csv=smiles_csv,
        workers=workers,
    )
    report["new_structures"] = run["resolved_this_run"]
    timed("compound_table", build_compound_table, lotus_dir, data_dir, cache_path)
    index = timed("taxon_index", build_taxon_index, lotus_dir)
    report["taxa_indexed"] = len(index)
    report["backgrounds_cleared"] = clear_built_backgrounds(lotus_dir)
    report["seconds"] = timings
    report["duration"] = _format_seconds(time.perf_counter() - t0)
    print(f"LOTUS update done in {report['duration']}: {report}")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument("--data-dir", default="data", help="ChEBI data folder")
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Keep the current LOTUS snapshot",
    )
    parser.add_argument(
        "--no-model-check",
        action="store_true",
        help="Skip the Chebifier model check (no API calls for it)",
    )
    parser.add_argument(
        "--model-check-only",
        action="store_true",
        help="Only run the Chebifier model check",
    )
    parser.add_argument("--workers", type=int, default=10)
    args = parser.parse_args()
    if args.model_check_only:
        check_chebifier_model(args.lotus_dir, workers=args.workers)
        return
    update_lotus(
        args.lotus_dir,
        args.data_dir,
        download=not args.no_download,
        model_check=not args.no_model_check,
        workers=args.workers,
    )


if __name__ == "__main__":
    main()
