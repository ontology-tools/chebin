"""Precompute the real background size of every LOTUS taxon, for the search box.

For every LOTUS taxon, this counts what ``build_background`` would actually
produce after the 150-leaf cap, and keeps the taxa with at least
``--min-leaves`` leaves (default 100):

- ``n_compounds``: compounds in the taxon and its sub-taxa
- ``n_compounds_with_leaves``: of those, compounds that keep at least one leaf
- ``n_leaves``: distinct leaves in the background (``narrow_leaves``)

plus ``kingdom`` (nearest ancestor of rank kingdom, else superkingdom or
domain) so taxa that share a name can be told apart.

Output: ``<lotus-dir>/taxon_index.csv``, one row per listed taxon, sorted by
``n_leaves``. Every compound is expanded once, then the counts are joins, so
this takes about a minute for all of LOTUS.

Usage::

    python -m chebin.preparing_data.lotus.taxon_index
"""

import argparse
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd

from chebin.preparing_data.lotus.build_background import LeafExpander

KINGDOM_RANKS = ("kingdom", "superkingdom", "domain")


def ancestor_pairs(parents: pd.DataFrame, taxa: list[int]) -> pd.DataFrame:
    """(taxon, ancestor) for each taxon in ``taxa``, the taxon itself included."""
    up = defaultdict(list)
    for child, parent in zip(parents["taxon"], parents["parent"]):
        up[child].append(parent)
    rows = []
    for taxon in taxa:
        seen = {taxon}
        stack = [taxon]
        while stack:
            for parent in up[stack.pop()]:
                if parent not in seen:
                    seen.add(parent)
                    stack.append(parent)
        rows.extend((taxon, ancestor) for ancestor in seen)
    return pd.DataFrame(rows, columns=["taxon", "ancestor"])


def build_taxon_index(
    lotus_dir: str | Path = "data/lotus",
    data_dir: str | Path = "data",
    min_leaves: int = 100,
) -> pd.DataFrame:
    t0 = time.perf_counter()
    lotus_dir = Path(lotus_dir)
    taxonomy = pd.read_csv(lotus_dir / "taxonomy.csv")
    parents = pd.read_csv(lotus_dir / "taxon_parents.csv")
    occurrences = pd.read_csv(lotus_dir / "occurrences.csv")
    structures = pd.read_csv(
        lotus_dir / "structures.csv",
        usecols=["compound", "inchikey"],
    )
    cache = pd.read_csv(lotus_dir / "structure_to_chebi.tsv", sep="\t", dtype=str)
    cache = cache.drop_duplicates("inchikey", keep="last").set_index("inchikey")

    # --- every compound expanded once: (compound, leaf index) pairs
    expander = LeafExpander(data_dir)
    leaf_index: dict[str, int] = {}
    pairs: list[tuple[object, int]] = []
    structures = structures.drop_duplicates()
    structures["chebi_ids"] = structures["inchikey"].map(cache["chebi_ids"])
    for compound, values in structures.groupby("compound")["chebi_ids"]:
        result = expander.expand(values.dropna())
        for leaf in result.get("leaves", []):
            pairs.append((compound, leaf_index.setdefault(leaf, len(leaf_index))))
    compound_leaves = pd.DataFrame(pairs, columns=["compound", "leaf"]).astype("int64")
    print(
        f"Expanded {structures['compound'].nunique()} compounds "
        f"({compound_leaves['compound'].nunique()} with leaves) "
        f"in {time.perf_counter() - t0:.0f} s",
        flush=True,
    )

    # --- (compound, listed taxon) through the ancestor closure
    listed = set(taxonomy.loc[taxonomy["n_compounds"] > 0, "taxon"])
    closure = ancestor_pairs(parents, sorted(occurrences["taxon"].unique()))
    closure = closure[closure["ancestor"].isin(listed)]
    compound_taxon = (
        occurrences[["compound", "taxon"]]
        .drop_duplicates()
        .merge(closure, on="taxon")[["compound", "ancestor"]]
        .drop_duplicates()
    )
    n_compounds = compound_taxon.groupby("ancestor")["compound"].nunique()
    with_leaves = compound_taxon[
        compound_taxon["compound"].isin(compound_leaves["compound"])
    ]
    n_with_leaves = with_leaves.groupby("ancestor")["compound"].nunique()
    n_leaves = (
        with_leaves.merge(compound_leaves, on="compound")[["ancestor", "leaf"]]
        .drop_duplicates()
        .groupby("ancestor")
        .size()
    )

    # --- kingdom: nearest ancestor with a kingdom-like rank
    rank = taxonomy.set_index("taxon")["rank"]
    name = (
        taxonomy.set_index("taxon")["scientific_name"].astype(str).str.split("|").str[0]
    )
    all_up = ancestor_pairs(parents, sorted(listed))
    all_up["rank"] = all_up["ancestor"].map(rank)
    kingdom = {}
    ranks = all_up["rank"].fillna("").str.split("|")
    for kingdom_rank in reversed(KINGDOM_RANKS):  # kingdom wins over domain
        has_rank = ranks.map(lambda parts, r=kingdom_rank: r in parts)
        hits = all_up[has_rank].drop_duplicates("taxon")
        kingdom.update(zip(hits["taxon"], hits["ancestor"].map(name)))

    index = taxonomy[taxonomy["taxon"].isin(listed)][
        ["taxon", "scientific_name", "common_name", "rank"]
    ].copy()
    index["kingdom"] = index["taxon"].map(kingdom)
    index["n_compounds"] = index["taxon"].map(n_compounds).fillna(0).astype(int)
    index["n_compounds_with_leaves"] = (
        index["taxon"].map(n_with_leaves).fillna(0).astype(int)
    )
    index["n_leaves"] = index["taxon"].map(n_leaves).fillna(0).astype(int)
    index = index[index["n_leaves"] >= min_leaves].sort_values(
        "n_leaves",
        ascending=False,
    )

    out = lotus_dir / "taxon_index.csv"
    index.to_csv(out, index=False)
    print(f"Saved {len(index)} taxa to {out} in {time.perf_counter() - t0:.0f} s")
    return index


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument("--data-dir", default="data", help="ChEBI data folder")
    parser.add_argument(
        "--min-leaves",
        type=int,
        default=100,
        help="Only index taxa whose background has at least this many leaves",
    )
    args = parser.parse_args()
    build_taxon_index(args.lotus_dir, args.data_dir, args.min_leaves)


if __name__ == "__main__":
    main()
