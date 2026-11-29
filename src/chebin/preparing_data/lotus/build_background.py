"""Build a restricted background for any LOTUS taxon.

For the chosen taxon and all its sub-taxa (parent taxon links, no synonyms)
it collects the compounds and takes the union of their leaves from the
compound table (``compound_table.py``); no ChEBI files and no network calls
are needed, so it takes well under a second (``LotusData`` keeps the files
loaded for repeated builds, as on the website).

The compound table is made here, by ``LeafExpander``: each compound's cached
ChEBI IDs are expanded with the same rules as ``gather_narrow_leaves``
(``wikidata/narrow_background_fishers.py``):

- several ChEBI IDs -> keep only the deepest (``filter_chebifier_parents``)
- a leaf is kept as is
- a non-leaf is replaced by its leaf descendants, unless the compound's
  classes together have more than ``LEAF_EXPANSION_LIMIT`` (150) leaf
  descendants; then the compound adds no leaves (``exceeds_leaf_limit``)

ChEBI IDs that are obsolete in our ChEBI release are first replaced through
``chebi_replaced_by_map.json`` (ChEBI Lookup can run on an older release).

The output JSON (``<lotus-dir>/backgrounds/<QID>_leaves.json``) keeps the
``narrow_leaves`` list every enrichment function reads, so it can be passed
as ``narrow_background_leaves_json``. It also has ``entries``: one per
compound (Wikidata QID) with its ChEBI IDs, how they were found, a status and
its own leaves, so each compound's leaf count is known.

Statuses: ``ok`` (has leaves), ``over_cap`` (classes together above the cap),
``unresolved`` (no ChEBI ID found), ``unknown_id`` (ID not in our ChEBI data),
``not_mapped`` (not in the compound table yet).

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
    exceeds_leaf_limit,
    filter_chebifier_parents,
)
from chebin.preparing_data.lotus.subset import parse_qid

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


class LotusData:
    """The LOTUS files needed to build the background of any taxon, loaded once.

    Reads the download (taxonomy, parent links, occurrences) and the compound
    table (``compound_table.py``), so building a background needs no ChEBI
    files and takes well under a second. The website keeps one instance.
    """

    def __init__(self, lotus_dir: str | Path = "data/lotus") -> None:
        from chebin.preparing_data.lotus.compound_table import (
            MANIFEST_FILE,
            TABLE_FILE,
        )

        self.lotus_dir = Path(lotus_dir)
        self.taxonomy = pd.read_csv(self.lotus_dir / "taxonomy.csv")
        parents = pd.read_csv(self.lotus_dir / "taxon_parents.csv")
        self.children: dict[int, list[int]] = {}
        for child, parent in zip(parents["taxon"], parents["parent"]):
            self.children.setdefault(int(parent), []).append(int(child))
        occurrences = pd.read_csv(
            self.lotus_dir / "occurrences.csv",
            usecols=["compound", "taxon"],
        ).drop_duplicates()
        self.compounds_by_taxon: dict[int, list[int]] = {}
        for compound, taxon in zip(occurrences["compound"], occurrences["taxon"]):
            self.compounds_by_taxon.setdefault(int(taxon), []).append(int(compound))
        self.table = pd.read_csv(
            self.lotus_dir / TABLE_FILE,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        self.table["compound"] = self.table["compound"].astype(int)
        self.table = self.table.set_index("compound")
        self.manifest = json.loads((self.lotus_dir / MANIFEST_FILE).read_text())
        manifest_path = self.lotus_dir / "manifest.json"
        self.lotus_manifest = (
            json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
        )

    def compounds(self, taxon: int) -> list[int]:
        """Compounds found in ``taxon`` or any taxon below it (P171*)."""
        seen, stack, compounds = {taxon}, [taxon], set()
        while stack:
            current = stack.pop()
            compounds.update(self.compounds_by_taxon.get(current, []))
            for child in self.children.get(current, []):
                if child not in seen:
                    seen.add(child)
                    stack.append(child)
        return sorted(compounds)

    def background(self, taxon: str) -> dict:
        """The background payload for ``taxon`` (QID or exact name)."""
        t0 = time.perf_counter()
        row = resolve_taxon(self.taxonomy, taxon)
        label = str(row.scientific_name).split("|")[0]
        compounds = self.compounds(int(row.taxon))
        rows = self.table.reindex(compounds)

        entries: dict[str, dict] = {}
        narrow_leaves: set[str] = set()
        for compound, entry in zip(compounds, rows.to_dict("records")):
            status = entry.get("status")
            if not isinstance(status, str) or status == "not_mapped":
                entries[f"Q{compound}"] = {
                    "name": entry.get("name") if isinstance(status, str) else None,
                    "status": "not_mapped",
                }
                continue
            leaves = [IRI_PREFIX + leaf for leaf in _ids(entry["leaves"])]
            narrow_leaves.update(leaves)
            entries[f"Q{compound}"] = {
                "name": entry["name"] or None,
                "inchikeys": _ids(entry["inchikeys"]),
                "source": entry["source"],
                "status": status,
                "chebi_ids": _ids(entry["chebi_ids"]),
                "n_leaves": len(leaves),
                **({"leaves": leaves} if leaves else {}),
            }

        statuses = Counter(entry["status"] for entry in entries.values())
        return {
            "taxon_label": label,
            "taxon": f"Q{row.taxon}",
            "rank": row["rank"] if isinstance(row["rank"], str) else None,
            "common_name": (
                row["common_name"] if isinstance(row["common_name"], str) else None
            ),
            "lotus_downloaded_at": self.lotus_manifest.get("downloaded_at"),
            "compound_table_built_at": self.manifest.get("built_at"),
            "chebifier_model": self.manifest.get("chebifier_model"),
            "leaf_expansion_limit": self.manifest.get("leaf_expansion_limit"),
            "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "seconds": round(time.perf_counter() - t0, 2),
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
                "leaves": len(narrow_leaves),
            },
            "narrow_leaves": sorted(narrow_leaves),
            "entries": entries,
        }


def background_path(lotus_dir: str | Path, qid: str) -> Path:
    """Where the background of a taxon is saved: ``backgrounds/<QID>_leaves.json``."""
    return Path(lotus_dir) / "backgrounds" / f"Q{parse_qid(qid)}_leaves.json"


def build_background(
    taxon: str,
    lotus_dir: str | Path = "data/lotus",
    out_path: str | Path | None = None,
    data: LotusData | None = None,
) -> dict:
    """Build and save the background JSON for ``taxon``; return its payload.

    Pass ``data`` to reuse loaded LOTUS files (the website does).
    """
    data = data or LotusData(lotus_dir)
    payload = data.background(taxon)
    out_path = Path(out_path or background_path(data.lotus_dir, payload["taxon"]))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".json.part")
    tmp.write_text(json.dumps(payload, indent=1))
    tmp.replace(out_path)
    payload["path"] = str(out_path)

    print(
        f"{payload['taxon_label']} ({payload['taxon']}, {payload['rank']}): "
        f"{payload['counts']}",
    )
    if payload["counts"]["not_mapped"]:
        print(
            f"WARNING: {payload['counts']['not_mapped']} compounds are not in the "
            "compound table; rerun map_structures and compound_table.",
            file=sys.stderr,
        )
    print(f"Saved {out_path} in {payload['seconds']} s")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--taxon",
        required=True,
        help="Wikidata QID (Q158695) or exact scientific / English common name",
    )
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument(
        "--out",
        help="Output JSON (default: <lotus-dir>/backgrounds/<QID>_leaves.json)",
    )
    args = parser.parse_args()
    try:
        build_background(args.taxon, args.lotus_dir, args.out)
    except AmbiguousTaxonError as err:
        sys.exit(str(err))


if __name__ == "__main__":
    main()
