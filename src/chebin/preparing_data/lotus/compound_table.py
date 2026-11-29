"""Expand every LOTUS compound to its ChEBI leaves once, into a compact table.

Combines the LOTUS download (``structures.csv``) with the mapping cache
(``structure_to_chebi.tsv``) and the ChEBI files, using the leaf rules of
``build_background.LeafExpander`` (the same as ``gather_narrow_leaves``).
Every background for a taxon is then just the union of its compounds' rows,
so ``build_background``, ``taxon_index`` and the website read this table
instead of loading the (large) ChEBI maps again.

Output, in ``--lotus-dir``:

- ``compound_leaves.tsv``: one row per compound (Wikidata QID number) with
  ``name``, ``inchikeys``, ``source``, ``status``, ``chebi_ids``,
  ``n_leaves`` and ``leaves`` (``|``-separated ``CHEBI_123`` IDs). Statuses
  as in ``build_background``: ``ok``, ``over_cap``, ``unresolved``,
  ``unknown_id``, ``not_mapped``.
- ``compound_leaves_manifest.json``: when it was built, from which LOTUS
  download and mapping cache, the leaf limit, the Chebifier model, counts.

Rebuild it whenever the ChEBI files, the cache or the LOTUS download change
(the monthly ``update.py`` does). Takes about a minute.

Usage::

    python -m chebin.preparing_data.lotus.compound_table
"""

import argparse
import json
import time
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from chebin.calculations.predicted_parents import LEAF_EXPANSION_LIMIT
from chebin.preparing_data.lotus.build_background import IRI_PREFIX, LeafExpander

TABLE_FILE = "compound_leaves.tsv"
MANIFEST_FILE = "compound_leaves_manifest.json"
COLUMNS = [
    "compound",
    "name",
    "inchikeys",
    "source",
    "status",
    "chebi_ids",
    "n_leaves",
    "leaves",
]


def build_compound_table(
    lotus_dir: str | Path = "data/lotus",
    data_dir: str | Path = "data",
    cache_path: str | Path | None = None,
) -> pd.DataFrame:
    """Build and save ``compound_leaves.tsv``; return it."""
    t0 = time.perf_counter()
    lotus_dir = Path(lotus_dir)
    cache_path = Path(cache_path or lotus_dir / "structure_to_chebi.tsv")

    structures = pd.read_csv(
        lotus_dir / "structures.csv",
        usecols=["compound", "inchikey", "label"],
        dtype={"compound": int, "inchikey": str, "label": str},
    ).drop_duplicates()
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    cache = cache.drop_duplicates("inchikey", keep="last").set_index("inchikey")
    structures["chebi_ids"] = structures["inchikey"].map(cache["chebi_ids"])
    structures["source"] = structures["inchikey"].map(cache["source"])

    # Plain dicts: filtering a DataFrame per compound is ~3x slower.
    per_compound: dict[int, dict] = {}
    for compound, inchikey, label, chebi_ids, source in zip(
        structures["compound"],
        structures["inchikey"],
        structures["label"],
        structures["chebi_ids"],
        structures["source"],
    ):
        entry = per_compound.setdefault(
            compound,
            {"name": "", "inchikeys": set(), "chebi_ids": [], "sources": set()},
        )
        if not entry["name"] and isinstance(label, str):
            entry["name"] = label
        if isinstance(inchikey, str):
            entry["inchikeys"].add(inchikey)
        if isinstance(source, str):
            entry["sources"].add(source)
            if isinstance(chebi_ids, str):
                entry["chebi_ids"].append(chebi_ids)

    expander = LeafExpander(data_dir)
    rows = []
    for compound in sorted(per_compound):
        entry = per_compound[compound]
        row = {
            "compound": compound,
            "name": entry["name"],
            "inchikeys": "|".join(sorted(entry["inchikeys"])),
        }
        if not entry["sources"]:
            rows.append({**row, "status": "not_mapped"})
            continue
        result = expander.expand(entry["chebi_ids"])
        rows.append(
            {
                **row,
                "source": "|".join(sorted(entry["sources"])),
                "status": result["status"],
                "chebi_ids": "|".join(result.get("chebi_ids", [])),
                "n_leaves": result.get("n_leaves", 0),
                "leaves": "|".join(
                    leaf.removeprefix(IRI_PREFIX) for leaf in result.get("leaves", [])
                ),
            },
        )
    table = pd.DataFrame(rows, columns=COLUMNS)
    table["n_leaves"] = table["n_leaves"].fillna(0).astype(int)
    table.to_csv(lotus_dir / TABLE_FILE, sep="\t", index=False)

    lotus_manifest_path = lotus_dir / "manifest.json"
    lotus_manifest = (
        json.loads(lotus_manifest_path.read_text())
        if lotus_manifest_path.exists()
        else {}
    )
    manifest = {
        "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "seconds": round(time.perf_counter() - t0, 1),
        "lotus_downloaded_at": lotus_manifest.get("downloaded_at"),
        "mapping_cache": str(cache_path),
        "chebi_data_dir": str(data_dir),
        "chebifier_model": (
            "|".join(sorted(set(cache["chebifier_model"].dropna())))
            if "chebifier_model" in cache
            else None
        ),
        "leaf_expansion_limit": LEAF_EXPANSION_LIMIT,
        "ids_replaced": expander.ids_replaced,
        "counts": dict(Counter(table["status"])),
    }
    (lotus_dir / MANIFEST_FILE).write_text(json.dumps(manifest, indent=2))
    print(
        f"Saved {len(table)} compounds to {lotus_dir / TABLE_FILE} in "
        f"{manifest['seconds']} s: {manifest['counts']}",
    )
    return table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument("--data-dir", default="data", help="ChEBI data folder")
    parser.add_argument(
        "--cache",
        help="Mapping cache TSV (default: <lotus-dir>/structure_to_chebi.tsv)",
    )
    args = parser.parse_args()
    build_compound_table(args.lotus_dir, args.data_dir, args.cache)


if __name__ == "__main__":
    main()
