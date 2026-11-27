"""Select the part of the full LOTUS download that belongs to one taxon."""

from collections import defaultdict
from pathlib import Path

import pandas as pd


def parse_qid(taxon: str | int) -> int:
    """Accept ``"Q158695"``, ``"158695"`` or ``158695`` and return ``158695``."""
    return int(str(taxon).strip().upper().removeprefix("Q"))


def descendant_taxa(parents: pd.DataFrame, taxon: int) -> set[int]:
    """Return ``taxon`` and every taxon below it in the parent (P171) graph.

    This matches ``?t wdt:P171* wd:Q<taxon>`` in the per-organism query: a
    taxon with several parents is included if any parent path reaches
    ``taxon``.
    """
    children = defaultdict(list)
    for child, parent in zip(parents["taxon"], parents["parent"]):
        children[parent].append(child)

    seen = {taxon}
    stack = [taxon]
    while stack:
        for child in children[stack.pop()]:
            if child not in seen:
                seen.add(child)
                stack.append(child)
    return seen


def occurrences_for_taxon(lotus_dir: str | Path, taxon: str | int) -> pd.DataFrame:
    """Return the occurrences (compound, taxon, ref_qid) in a taxon and its sub-taxa."""
    lotus_dir = Path(lotus_dir)
    parents = pd.read_csv(lotus_dir / "taxon_parents.csv")
    occurrences = pd.read_csv(lotus_dir / "occurrences.csv")
    taxa = descendant_taxa(parents, parse_qid(taxon))
    return occurrences[occurrences["taxon"].isin(taxa)].reset_index(drop=True)
