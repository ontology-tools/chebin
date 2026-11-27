"""Build a restricted background for any LOTUS taxon from the local cache.

Uses the files from ``download_all.py`` and ``map_structures.py``; makes no
network calls. For the chosen taxon and all its sub-taxa (parent taxon links,
no synonyms) it collects the compounds, looks up their ChEBI IDs in the cache,
and expands them to ChEBI leaves with the same rules as ``gather_narrow_leaves``
(``wikidata/narrow_background_fishers.py``):

- several ChEBI IDs -> keep only the deepest (``filter_chebifier_parents``)
- a leaf is kept as is
- a non-leaf is replaced by its leaf descendants, unless the compound's
  classes together have more than ``LEAF_EXPANSION_LIMIT`` (150) leaf
  descendants; then the compound adds no leaves (``exceeds_leaf_limit``)

ChEBI IDs that are obsolete in our ChEBI release are first replaced through
``chebi_replaced_by_map.json`` (ChEBI Lookup can run on an older release).

The output JSON keeps the ``narrow_leaves`` list every enrichment function
reads, so it can be passed as ``narrow_background_leaves_json``. It also has
``entries``: one per compound (Wikidata QID) with its ChEBI IDs, how they were
found, a status and its own leaves, so each compound's leaf count is known.

Statuses: ``ok`` (has leaves), ``over_cap`` (classes together above the cap),
``unresolved`` (no ChEBI ID found), ``unknown_id`` (ID not in our ChEBI data),
``not_mapped`` (InChIKey not in the cache yet).

Usage::

    python -m chebin.preparing_data.lotus.build_background --taxon Q158695
    python -m chebin.preparing_data.lotus.build_background --taxon "Penicillium"
"""

import argparse
import json
import re
import sys
import time
from collections import Counter
from collections.abc import Iterable
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from chebin.calculations.predicted_parents import (
    LEAF_EXPANSION_LIMIT,
    exceeds_leaf_limit,
    filter_chebifier_parents,
)
from chebin.preparing_data.lotus.subset import occurrences_for_taxon, parse_qid

IRI_PREFIX = "http://purl.obolibrary.org/obo/"


class AmbiguousTaxonError(ValueError):
    """A taxon name matched several taxa (or none)."""


def resolve_taxon(taxonomy: pd.DataFrame, taxon: str) -> pd.Series:
    """Find a taxon by QID, or by exact scientific or English common name.

    Names are matched case-insensitively against every ``|``-separated name.
    """
    text = str(taxon).strip()
    if re.fullmatch(r"[Qq]?\d+", text):
        match = taxonomy[taxonomy["taxon"] == parse_qid(text)]
    else:
        wanted = text.casefold()

        def has_name(value: object) -> bool:
            return isinstance(value, str) and wanted in {
                part.strip().casefold() for part in value.split("|")
            }

        match = taxonomy[
            taxonomy["scientific_name"].map(has_name)
            | taxonomy["common_name"].map(has_name)
        ]
    if len(match) == 1:
        return match.iloc[0]
    if match.empty:
        msg = f"No LOTUS taxon found for {taxon!r}"
        raise AmbiguousTaxonError(msg)
    options = "\n".join(
        f"  Q{row.taxon}  {row.scientific_name}  ({row.rank}, "
        f"{row.n_compounds} compounds)"
        for row in match.sort_values("n_compounds", ascending=False).itertuples()
    )
    msg = f"{taxon!r} matches several taxa; pass a QID:\n{options}"
    raise AmbiguousTaxonError(msg)


def _ids(value: object) -> list[str]:
    if not isinstance(value, str):
        return []
    return [part.strip() for part in re.split(r"[|;]", value) if part.strip()]


def _slug(text: str) -> str:
    return re.sub(r"[^0-9a-z]+", "_", text.casefold()).strip("_")


class LeafExpander:
    """Turn a compound's cached ChEBI IDs into its leaves (current rules).

    Loads the ChEBI files once; ``expand`` is then called per compound.
    """

    def __init__(self, data_dir: str | Path = "data") -> None:
        data_dir = Path(data_dir)
        with open(data_dir / "chebi_replaced_by_map.json", encoding="utf-8") as f:
            self.replaced_by: dict[str, str] = json.load(f)
        with open(data_dir / "chebi_parent_map.json", encoding="utf-8") as f:
            self.parent_map = json.load(f)
        with open(
            data_dir / "class_to_leaf_descendants_map.json",
            encoding="utf-8",
        ) as f:
            self.class_to_leaves = json.load(f)
        self.leaf_iris = set(
            pd.read_csv(
                data_dir / "removed_leaf_classes_with_smiles.csv",
                usecols=["IRI"],
            )["IRI"].dropna(),
        )
        self.depth_memo: dict[str, int] = {}
        self.ids_replaced = 0
        self.over_cap_classes: Counter[str] = Counter()

    def expand(self, chebi_id_values: Iterable[object]) -> dict:
        """Expand ``|``-separated ChEBI ID strings (one per InChIKey).

        Returns ``status`` plus, when known, ``chebi_ids``, ``leaves`` and
        ``n_leaves``; for an ``over_cap`` compound, ``class_leaf_counts`` (the
        number of leaf descendants of each of its classes) instead.
        """
        chebi_ids: list[str] = []
        for value in chebi_id_values:
            for chebi_id in _ids(value):
                if chebi_id in self.replaced_by:
                    chebi_id = self.replaced_by[chebi_id]
                    self.ids_replaced += 1
                if chebi_id not in chebi_ids:
                    chebi_ids.append(chebi_id)
        if not chebi_ids:
            return {"status": "unresolved"}

        iris = [IRI_PREFIX + chebi_id for chebi_id in chebi_ids]
        # Several classes (Chebifier parents): keep the deepest. Several leaves
        # (a skeleton match: the stereoisomers): keep them all.
        if len(iris) > 1 and not all(iri in self.leaf_iris for iri in iris):
            iris = filter_chebifier_parents(iris, self.parent_map, memo=self.depth_memo)
        result: dict = {"chebi_ids": [iri.removeprefix(IRI_PREFIX) for iri in iris]}

        def leaves_of(iri: str) -> list[str]:
            if iri in self.leaf_iris:
                return [iri]
            return self.class_to_leaves.get(iri, [])

        if exceeds_leaf_limit(iris, leaves_of):
            for chebi_id in result["chebi_ids"]:
                self.over_cap_classes[chebi_id] += 1
            result.update(
                status="over_cap",
                class_leaf_counts={
                    iri.removeprefix(IRI_PREFIX): len(leaves_of(iri)) for iri in iris
                },
            )
            return result
        leaves = set().union(*(leaves_of(iri) for iri in iris))
        if leaves:
            result.update(status="ok", n_leaves=len(leaves), leaves=sorted(leaves))
        else:
            result["status"] = "unknown_id"
        return result


def build_background(
    taxon: str,
    lotus_dir: str | Path = "data/lotus",
    data_dir: str | Path = "data",
    out_path: str | Path | None = None,
    cache_path: str | Path | None = None,
) -> dict:
    """Build and save the background JSON for ``taxon``; return its payload."""
    t0 = time.perf_counter()
    lotus_dir, data_dir = Path(lotus_dir), Path(data_dir)
    cache_path = Path(cache_path or lotus_dir / "structure_to_chebi.tsv")

    # --- taxon -> compounds -> InChIKeys
    taxonomy = pd.read_csv(lotus_dir / "taxonomy.csv")
    row = resolve_taxon(taxonomy, taxon)
    qid = f"Q{row.taxon}"
    label = str(row.scientific_name).split("|")[0]
    compounds = occurrences_for_taxon(lotus_dir, qid)["compound"].unique()

    structures = pd.read_csv(lotus_dir / "structures.csv", dtype={"compound": int})
    structures = structures[structures["compound"].isin(compounds)]
    inchikeys = structures.groupby("compound")["inchikey"].agg(
        lambda s: sorted(set(s)),
    )
    names = structures.groupby("compound")["label"].first()

    # --- cached ChEBI IDs per InChIKey (last row wins: retries are appended)
    cache = pd.read_csv(cache_path, sep="\t", dtype=str)
    cache = cache.drop_duplicates("inchikey", keep="last").set_index("inchikey")
    manifest_path = lotus_dir / "manifest.json"
    lotus_manifest = (
        json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    )

    expander = LeafExpander(data_dir)
    entries: dict[str, dict] = {}
    narrow_leaves: set[str] = set()

    for compound in sorted(compounds):
        keys = inchikeys.get(compound, [])
        entry: dict = {"name": names.get(compound), "inchikeys": keys}
        rows = cache.reindex(keys)
        mapped = rows["source"].notna()
        if not mapped.any():
            entries[f"Q{compound}"] = {**entry, "status": "not_mapped"}
            continue
        entry["source"] = "|".join(sorted(set(rows.loc[mapped, "source"])))
        entry.update(expander.expand(rows.loc[mapped, "chebi_ids"]))
        narrow_leaves.update(entry.get("leaves", []))
        entries[f"Q{compound}"] = entry

    statuses = Counter(entry["status"] for entry in entries.values())
    seconds = round(time.perf_counter() - t0, 1)
    payload = {
        "taxon_label": label,
        "taxon": qid,
        "rank": row["rank"] if isinstance(row["rank"], str) else None,
        "common_name": (
            row["common_name"] if isinstance(row["common_name"], str) else None
        ),
        "lotus_downloaded_at": lotus_manifest.get("downloaded_at"),
        "mapping_cache": str(cache_path),
        "chebifier_model": (
            "|".join(sorted(set(cache["chebifier_model"].dropna())))
            if "chebifier_model" in cache
            else None
        ),
        "leaf_expansion_limit": LEAF_EXPANSION_LIMIT,
        "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "seconds": seconds,
        "counts": {
            "compounds": len(entries),
            **{
                status: statuses.get(status, 0)
                for status in (
                    "ok",
                    "over_cap",
                    "unresolved",
                    "unknown_id",
                    "not_mapped",
                )
            },
            "ids_replaced": expander.ids_replaced,
            "leaves": len(narrow_leaves),
        },
        "top_over_cap_classes": dict(expander.over_cap_classes.most_common(10)),
        "narrow_leaves": sorted(narrow_leaves),
        "entries": entries,
    }

    out_path = Path(
        out_path or lotus_dir / "backgrounds" / f"{_slug(label)}_leaves.json",
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=1))
    payload["path"] = str(out_path)

    print(f"{label} ({qid}, {payload['rank']}): {payload['counts']}")
    if payload["top_over_cap_classes"]:
        print(
            "Most frequent classes of compounds over the cap: "
            f"{payload['top_over_cap_classes']}",
        )
    if statuses.get("not_mapped"):
        print(
            f"WARNING: {statuses['not_mapped']} compounds are not in the mapping "
            "cache yet; run map_structures first.",
            file=sys.stderr,
        )
    print(f"Saved {out_path} in {seconds} s")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--taxon",
        required=True,
        help="Wikidata QID (Q158695) or exact scientific / English common name",
    )
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument("--data-dir", default="data", help="ChEBI data folder")
    parser.add_argument(
        "--out",
        help="Output JSON (default: <lotus-dir>/backgrounds/<name>_leaves.json)",
    )
    parser.add_argument(
        "--cache",
        help="Mapping cache TSV (default: <lotus-dir>/structure_to_chebi.tsv)",
    )
    args = parser.parse_args()
    try:
        build_background(
            args.taxon,
            args.lotus_dir,
            args.data_dir,
            args.out,
            args.cache,
        )
    except AmbiguousTaxonError as err:
        sys.exit(str(err))


if __name__ == "__main__":
    main()
