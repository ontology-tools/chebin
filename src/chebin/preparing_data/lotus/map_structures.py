"""Map every LOTUS structure to ChEBI once, and cache the result.

Reads ``structures.csv`` from ``download_all.py`` and resolves each unique
InChIKey, in this order (the same rules as the per-organism pipeline in
``get_wikidata_lotus.py`` + ``find_missing_chebis.py``):

1. ``inchikey``: exact InChIKey match against the ChEBI leaf classes.
2. ``smiles``: exact SMILES match against the ChEBI leaf classes.
3. ``lookup``: ChEBI Lookup on the Chebifier API (can return any ChEBI
   entry, leaf or not; several hits -> the lowest ChEBI ID).
4. ``skeleton_stereo_unspecified``: if Lookup found nothing and the InChIKey
   has no stereo layer, the ChEBI leaves with the same skeleton and
   protonation (its stereoisomers; see ``preparing_data/skeleton_match.py``).
5. ``chebifier_parents``: otherwise, Chebifier classification into direct
   parents.

Leaves are NOT stored here: the cache holds ChEBI IDs only, so it stays valid
when the leaf rules change. ``build_background`` expands IDs to leaves.

Output, in ``--lotus-dir``:

- ``structure_to_chebi.tsv``: one row per InChIKey with ``inchikey``,
  ``smiles_used``, ``chebi_ids`` (``|``-separated), ``source`` (one of the
  five above, ``unresolved``, or ``error``), ``error``, ``chebifier_model``
  and ``resolved_at``. Rows are appended as they finish, so the job can be
  stopped and resumed; a rerun skips every InChIKey already present except
  ``error`` rows, which are retried.
- ``map_structures_manifest.json``: one entry per run with start and end
  time, duration, settings and counts per source.

Usage::

    python -m chebin.preparing_data.lotus.map_structures
    python -m chebin.preparing_data.lotus.map_structures \\
        --taxon Q15978631 --cache data/lotus/test_hs.tsv   # one taxon only
    python -m chebin.preparing_data.lotus.map_structures --apply-skeleton-match

``--apply-skeleton-match`` applies step 4 to an existing cache without any API
call: each ``chebifier_parents`` InChIKey with a skeleton match gets a new
``skeleton_stereo_unspecified`` row (later rows win; the old row is kept).
"""

import argparse
import csv
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from chebin.calculations.chebi_ids import lowest_chebi_id_map
from chebin.calculations.smiles_lookup import CHEBIFIER_CLASSIFY_MODEL
from chebin.preparing_data.lotus.subset import occurrences_for_taxon
from chebin.preparing_data.skeleton_match import (
    SKELETON_SOURCE,
    load_skeleton_index,
    skeleton_match,
)
from chebin.preparing_data.wikidata.find_missing_chebis import (
    _resolve_smiles_candidates,
    normalize_chebi_id,
)

CHEBIFIER_API = "https://chebifier.hastingslab.org/api"
CACHE_COLUMNS = [
    "inchikey",
    "smiles_used",
    "chebi_ids",
    "source",
    "error",
    "chebifier_model",
    "resolved_at",
]
SMILES_ORDERS = {
    "isomeric-first": ["smiles_iso", "smiles_conn"],
    "connectivity-first": ["smiles_conn", "smiles_iso"],
}


def _now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


def _format_seconds(seconds: float) -> str:
    hours, rest = divmod(int(seconds), 3600)
    minutes, secs = divmod(rest, 60)
    return f"{hours}h{minutes:02d}m{secs:02d}s"


def smiles_candidates_by_inchikey(
    structures: pd.DataFrame,
    smiles_order: str,
) -> dict[str, list[str]]:
    """Return each InChIKey's distinct SMILES, in the requested column order.

    All isomeric SMILES of an InChIKey come before all connectivity SMILES
    (or the other way round), across every Wikidata compound sharing it.
    """
    columns = SMILES_ORDERS[smiles_order]
    candidates: dict[str, list[str]] = {}
    for inchikey, group in structures.groupby("inchikey", sort=False):
        ordered: list[str] = []
        for column in columns:
            for value in group[column].dropna():
                value = str(value).strip()
                if value and value not in ordered:
                    ordered.append(value)
        candidates[str(inchikey)] = ordered
    return candidates


def load_leaf_maps(
    inchikeys_csv: str | Path,
    smiles_csv: str | Path,
) -> tuple[dict[str, str], dict[str, str]]:
    """InChIKey -> ChEBI ID and SMILES -> ChEBI ID for the ChEBI leaf classes.

    Where several leaves share an InChIKey or SMILES, the lowest ChEBI ID wins
    (``lowest_chebi_id_map``), as in the website's study-set lookup.
    """
    by_inchikey = pd.read_csv(inchikeys_csv).dropna(subset=["InChIKey", "IRI"])
    by_smiles = pd.read_csv(smiles_csv).dropna(subset=["SMILES", "IRI"])
    by_smiles["SMILES"] = by_smiles["SMILES"].astype(str).str.strip('"').str.strip()
    inchikeys = lowest_chebi_id_map(
        by_inchikey["InChIKey"].astype(str).str.strip(),
        by_inchikey["IRI"],
    )
    smiles = lowest_chebi_id_map(by_smiles["SMILES"], by_smiles["IRI"])
    return (
        {k: normalize_chebi_id(v) for k, v in inchikeys.items()},
        {k: normalize_chebi_id(v) for k, v in smiles.items()},
    )


def local_match(
    inchikey: str,
    smiles: list[str],
    inchikey_map: dict[str, str],
    smiles_map: dict[str, str],
) -> dict | None:
    """Steps 1-2: exact InChIKey, then SMILES, match to a ChEBI leaf; or None."""
    if inchikey in inchikey_map:
        return {"chebi_ids": inchikey_map[inchikey], "source": "inchikey"}
    smiles_hit = next((s for s in smiles if s in smiles_map), None)
    if smiles_hit:
        return {"chebi_ids": smiles_map[smiles_hit], "source": "smiles"}
    return None


def load_done(cache_path: Path) -> set[str]:
    """InChIKeys already in the cache, except those that ended in an error."""
    if not cache_path.exists():
        return set()
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    # Later rows win: a retried InChIKey appears again below its error row.
    last = cache.drop_duplicates("inchikey", keep="last")
    return set(last.loc[last["source"] != "error", "inchikey"])


def resolve_via_api(candidates: list[str], timeout: int) -> dict:
    """Run Lookup / Chebifier for one InChIKey's SMILES; never raises."""
    result = _resolve_via_api(candidates, timeout)
    result["chebifier_model"] = CHEBIFIER_CLASSIFY_MODEL
    return result


def _resolve_via_api(candidates: list[str], timeout: int) -> dict:
    try:
        chebi_ids, direct, parents = _resolve_smiles_candidates(
            candidates,
            timeout=timeout,
        )
    except Exception as err:  # noqa: BLE001 -- any failure is recorded and retried
        return {"source": "error", "error": f"{type(err).__name__}: {err}"[:300]}
    if not chebi_ids:
        return {"source": "unresolved"}
    return {
        "chebi_ids": normalize_chebi_id("|".join(chebi_ids)),
        "source": "lookup"
        if direct
        else "chebifier_parents"
        if parents
        else "unresolved",
    }


def map_structures(
    lotus_dir: str | Path = "data/lotus",
    cache_path: str | Path | None = None,
    inchikeys_csv: str | Path = "data/removed_leaf_classes_with_inchikeys.csv",
    smiles_csv: str | Path = "data/removed_leaf_classes_with_smiles.csv",
    smiles_order: str = "isomeric-first",
    workers: int = 10,
    timeout: int = 120,
    taxon: str | None = None,
    limit: int | None = None,
) -> dict:
    """Resolve every not-yet-cached InChIKey and append it to the cache.

    Returns:
        The manifest entry for this run.
    """
    lotus_dir = Path(lotus_dir)
    cache_path = Path(cache_path or lotus_dir / "structure_to_chebi.tsv")
    started = _now()
    t_start = time.perf_counter()

    structures = pd.read_csv(lotus_dir / "structures.csv", dtype=str)
    if taxon:
        compounds = set(occurrences_for_taxon(lotus_dir, taxon)["compound"].astype(str))
        structures = structures[structures["compound"].isin(compounds)]
    candidates = smiles_candidates_by_inchikey(structures, smiles_order)

    done = load_done(cache_path)
    todo = [ik for ik in candidates if ik not in done]
    if limit is not None:
        todo = todo[:limit]
    print(
        f"{len(candidates)} InChIKeys, {len(done)} already cached, "
        f"{len(todo)} to resolve (SMILES order: {smiles_order})",
        flush=True,
    )

    inchikey_map, smiles_map = load_leaf_maps(inchikeys_csv, smiles_csv)
    skeleton_index = load_skeleton_index(inchikeys_csv)
    counts: dict[str, int] = {}

    new_file = not cache_path.exists()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with open(cache_path, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CACHE_COLUMNS, delimiter="\t")
        if new_file:
            writer.writeheader()

        def record(inchikey: str, result: dict) -> None:
            row = {
                "inchikey": inchikey,
                "smiles_used": "|".join(candidates[inchikey]),
                "chebifier_model": "",
                "resolved_at": _now(),
                **result,
            }
            writer.writerow(row)
            counts[row["source"]] = counts.get(row["source"], 0) + 1

        # 1-2: local matches against the ChEBI leaf classes.
        t_local = time.perf_counter()
        api_todo = []
        for inchikey in todo:
            match = local_match(
                inchikey,
                candidates[inchikey],
                inchikey_map,
                smiles_map,
            )
            if match:
                record(inchikey, match)
            elif not candidates[inchikey]:
                record(inchikey, {"source": "unresolved", "error": "no SMILES"})
            else:
                api_todo.append(inchikey)
        handle.flush()
        local_seconds = time.perf_counter() - t_local
        print(
            f"Local match: {len(todo) - len(api_todo)} resolved in "
            f"{local_seconds:.1f} s; {len(api_todo)} go to the Chebifier API "
            f"({workers} parallel requests)",
            flush=True,
        )

        # 3-4: ChEBI Lookup, then Chebifier parents, on the API.
        t_api = time.perf_counter()
        report_every = max(1, min(1000, len(api_todo) // 20))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(resolve_via_api, candidates[ik], timeout): ik
                for ik in api_todo
            }
            for n, future in enumerate(as_completed(futures), start=1):
                inchikey, result = futures[future], future.result()
                if result["source"] == "chebifier_parents":
                    leaves = skeleton_match(inchikey, skeleton_index)
                    if leaves:
                        result = {
                            **result,
                            "chebi_ids": "|".join(leaves),
                            "source": SKELETON_SOURCE,
                        }
                record(inchikey, result)
                if n % report_every == 0 or n == len(api_todo):
                    handle.flush()
                    elapsed = time.perf_counter() - t_api
                    eta = elapsed / n * (len(api_todo) - n)
                    print(
                        f"  API {n}/{len(api_todo)} ({n / elapsed:.2f}/s), "
                        f"elapsed {_format_seconds(elapsed)}, "
                        f"remaining ~{_format_seconds(eta)}, counts {counts}",
                        flush=True,
                    )
        api_seconds = time.perf_counter() - t_api

    total_seconds = time.perf_counter() - t_start
    run = {
        "started_at": started,
        "finished_at": _now(),
        "seconds_total": round(total_seconds, 1),
        "seconds_local_match": round(local_seconds, 1),
        "seconds_api": round(api_seconds, 1),
        "duration": _format_seconds(total_seconds),
        "cache": str(cache_path),
        "taxon": taxon,
        "limit": limit,
        "smiles_order": smiles_order,
        "workers": workers,
        "timeout_seconds": timeout,
        "chebifier_api": CHEBIFIER_API,
        "chebifier_classify_model": CHEBIFIER_CLASSIFY_MODEL,
        "inchikeys_total": len(candidates),
        "already_cached": len(done),
        "resolved_this_run": counts,
    }
    manifest_path = cache_path.with_name(cache_path.stem + "_manifest.json")
    runs = json.loads(manifest_path.read_text()) if manifest_path.exists() else []
    runs.append(run)
    manifest_path.write_text(json.dumps(runs, indent=2))
    print(f"Done in {run['duration']}: {counts}", flush=True)
    return run


def apply_skeleton_match_to_cache(
    cache_path: str | Path = "data/lotus/structure_to_chebi.tsv",
    inchikeys_csv: str | Path = "data/removed_leaf_classes_with_inchikeys.csv",
) -> int:
    """Append a skeleton-match row for each matching ``chebifier_parents`` row.

    No API calls. Returns the number of InChIKeys changed.
    """
    cache_path = Path(cache_path)
    t0 = time.perf_counter()
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    last = cache.drop_duplicates("inchikey", keep="last")
    parents = last[last["source"] == "chebifier_parents"]
    index = load_skeleton_index(inchikeys_csv)
    changed = 0
    with open(cache_path, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CACHE_COLUMNS, delimiter="\t")
        for row in parents.to_dict("records"):
            leaves = skeleton_match(row["inchikey"], index)
            if not leaves:
                continue
            writer.writerow(
                {
                    **{k: ("" if pd.isna(v) else v) for k, v in row.items()},
                    "chebi_ids": "|".join(leaves),
                    "source": SKELETON_SOURCE,
                    "resolved_at": _now(),
                },
            )
            changed += 1
    seconds = round(time.perf_counter() - t0, 1)
    manifest_path = cache_path.with_name(cache_path.stem + "_manifest.json")
    runs = json.loads(manifest_path.read_text()) if manifest_path.exists() else []
    runs.append(
        {
            "finished_at": _now(),
            "action": "apply_skeleton_match",
            "seconds_total": seconds,
            "chebifier_parents_checked": len(parents),
            "resolved_this_run": {SKELETON_SOURCE: changed},
        },
    )
    manifest_path.write_text(json.dumps(runs, indent=2))
    print(
        f"Skeleton match: {changed} of {len(parents)} chebifier_parents "
        f"InChIKeys now map to their ChEBI stereoisomers ({seconds} s)",
    )
    return changed


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument(
        "--cache",
        help="Cache TSV (default: <lotus-dir>/structure_to_chebi.tsv)",
    )
    parser.add_argument(
        "--smiles-order",
        choices=sorted(SMILES_ORDERS),
        default="isomeric-first",
    )
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--timeout", type=int, default=120, help="Seconds per request")
    parser.add_argument("--taxon", help="Only structures of this taxon (for testing)")
    parser.add_argument(
        "--limit",
        type=int,
        help="Only the first N InChIKeys (testing)",
    )
    parser.add_argument(
        "--apply-skeleton-match",
        action="store_true",
        help="Only apply the skeleton match to the existing cache (no API calls)",
    )
    args = parser.parse_args()
    if args.apply_skeleton_match:
        apply_skeleton_match_to_cache(
            args.cache or Path(args.lotus_dir) / "structure_to_chebi.tsv",
        )
        return
    run = map_structures(
        lotus_dir=args.lotus_dir,
        cache_path=args.cache,
        smiles_order=args.smiles_order,
        workers=args.workers,
        timeout=args.timeout,
        taxon=args.taxon,
        limit=args.limit,
    )
    errors = run["resolved_this_run"].get("error", 0)
    if errors:
        print(f"{errors} InChIKeys failed; rerun to retry them.", file=sys.stderr)


if __name__ == "__main__":
    main()
