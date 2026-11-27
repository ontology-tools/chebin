"""Download all of LOTUS from Wikidata (via QLever) in one go.

The per-organism exports in ``chebin.preparing_data.wikidata.get_lotus`` are
one wide CSV per taxon. Here we download everything once, split into thin
tables, so any organism's background can later be built locally:

- ``structures.csv``: one row per compound x InChIKey x SMILES combination
  (a few Wikidata compounds carry more than one of each, exactly as in the
  per-organism exports).
- ``occurrences.csv``: distinct (compound, taxon, reference) triples.
- ``references.csv``: title, DOI and publication date of each reference.
- ``taxonomy.csv``: every taxon with compounds plus all its ancestors, with
  scientific name(s), English common name(s), rank and the number of distinct
  compounds found in the taxon and its sub-taxa.
- ``taxon_parents.csv``: parent taxon (P171) edges among those taxa. A taxon
  can have more than one parent.
- ``manifest.json``: download date, endpoint and row counts.

The filters match ``get_lotus.py`` (compound needs an InChIKey and a
connectivity SMILES; occurrence needs a stated-in reference and must not be
deprecated; taxon needs a scientific name), so filtering this download to one
taxon reproduces the per-organism export. ``check_subset.py`` verifies that.
Both queries follow the LOTUS Explorer
(https://lotus-initiative.github.io/lotus-explore-rs/,
https://github.com/lotus-initiative/lotus-explore-rs).

Multi-valued text fields (names, common names, ranks, DOIs) are joined with
``|``. Wikidata QIDs are stored as integers without the ``Q``, like the
per-organism exports.

Usage::

    python -m chebin.preparing_data.lotus.download_all --out data/lotus/
"""

import argparse
import json
import time
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from chebin.preparing_data.lotus.qlever import QLEVER_API, download_qlever_csv

PREFIXES = """\
PREFIX xsd:    <http://www.w3.org/2001/XMLSchema#>
PREFIX rdfs:   <http://www.w3.org/2000/01/rdf-schema#>
PREFIX prov:   <http://www.w3.org/ns/prov#>
PREFIX wd:     <http://www.wikidata.org/entity/>
PREFIX wdt:    <http://www.wikidata.org/prop/direct/>
PREFIX p:      <http://www.wikidata.org/prop/>
PREFIX ps:     <http://www.wikidata.org/prop/statement/>
PREFIX pr:     <http://www.wikidata.org/prop/reference/>
PREFIX wikibase: <http://wikiba.se/ontology#>
"""

# The LOTUS occurrence pattern, with the same filters as get_lotus.py.
# Binds ?c (compound), ?t (taxon) and ?r (reference work).
OCCURRENCE_PATTERN = """\
?c wdt:P235 ?inchikey ;
   wdt:P233 ?smiles_conn .
?c p:P703 ?statement .
?statement ps:P703 ?t ;
           wikibase:rank ?statement_rank ;
           prov:wasDerivedFrom ?refnode .
FILTER(?statement_rank != wikibase:DeprecatedRank)
?refnode pr:P248 ?r .
?t wdt:P225 ?taxon_name_filter .
"""

# Every taxon with compounds plus all its ancestors. P171* includes the
# taxon itself, as in get_lotus.py.
TAXON_CLOSURE = f"""\
{{
  SELECT DISTINCT ?a WHERE {{
    {{ SELECT DISTINCT ?t WHERE {{ {OCCURRENCE_PATTERN} }} }}
    ?t wdt:P171* ?a .
  }}
}}
"""


def qid(var: str) -> str:
    """SPARQL expression turning a Wikidata entity IRI into an integer QID."""
    return f'xsd:integer(STRAFTER(STR(?{var}), "Q"))'


QUERIES = {
    "structures": f"""{PREFIXES}
SELECT
  ({qid("c")} AS ?compound)
  ?inchikey ?smiles_conn ?smiles_iso ?label
WHERE {{
  {{
    SELECT DISTINCT ?c ?inchikey ?smiles_conn
    WHERE {{ {OCCURRENCE_PATTERN} }}
  }}
  OPTIONAL {{ ?c wdt:P2017 ?smiles_iso . }}
  OPTIONAL {{ ?c rdfs:label ?label_mul . FILTER(LANG(?label_mul) = "mul") }}
  OPTIONAL {{ ?c rdfs:label ?label_en . FILTER(LANG(?label_en) = "en") }}
  BIND(COALESCE(?label_mul, ?label_en) AS ?label)
}}
""",
    "occurrences": f"""{PREFIXES}
SELECT DISTINCT
  ({qid("c")} AS ?compound)
  ({qid("t")} AS ?taxon)
  ({qid("r")} AS ?ref_qid)
WHERE {{ {OCCURRENCE_PATTERN} }}
""",
    "references": f"""{PREFIXES}
SELECT
  ({qid("r")} AS ?ref_qid)
  (SAMPLE(?title) AS ?ref_title)
  (GROUP_CONCAT(DISTINCT ?doi; separator="|") AS ?ref_doi)
  (MIN(?date) AS ?ref_date)
WHERE {{
  {{ SELECT DISTINCT ?r WHERE {{ {OCCURRENCE_PATTERN} }} }}
  OPTIONAL {{ ?r wdt:P1476 ?title . }}
  OPTIONAL {{ ?r wdt:P356 ?doi . }}
  OPTIONAL {{ ?r wdt:P577 ?date . }}
}}
GROUP BY ?r
""",
    "taxonomy": f"""{PREFIXES}
SELECT
  ({qid("a")} AS ?taxon)
  (GROUP_CONCAT(DISTINCT ?name; separator="|") AS ?scientific_name)
  (GROUP_CONCAT(DISTINCT ?common; separator="|") AS ?common_name)
  (GROUP_CONCAT(DISTINCT ?rank_label; separator="|") AS ?rank)
WHERE {{
  {TAXON_CLOSURE}
  OPTIONAL {{ ?a wdt:P225 ?name . }}
  OPTIONAL {{ ?a wdt:P1843 ?common . FILTER(LANGMATCHES(LANG(?common), "en")) }}
  OPTIONAL {{
    ?a wdt:P105 ?rank_item .
    ?rank_item rdfs:label ?rank_label .
    FILTER(LANG(?rank_label) = "en")
  }}
}}
GROUP BY ?a
""",
    "taxon_compound_counts": f"""{PREFIXES}
SELECT
  ({qid("a")} AS ?taxon)
  (COUNT(DISTINCT ?c) AS ?n_compounds)
WHERE {{
  {{ SELECT DISTINCT ?c ?t WHERE {{ {OCCURRENCE_PATTERN} }} }}
  ?t wdt:P171* ?a .
}}
GROUP BY ?a
""",
    "taxon_parents": f"""{PREFIXES}
SELECT DISTINCT
  ({qid("a")} AS ?taxon)
  ({qid("p")} AS ?parent)
WHERE {{
  {TAXON_CLOSURE}
  ?a wdt:P171 ?p .
}}
""",
}


def download_all_lotus(out_dir: str | Path) -> dict:
    """Download all LOTUS tables into ``out_dir`` and write ``manifest.json``.

    Returns:
        The manifest dictionary.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    started = datetime.now(UTC)
    seconds = {}

    for name, query in QUERIES.items():
        path = out_dir / f"{name}.csv"
        print(f"Downloading {name} -> {path}")
        t0 = time.perf_counter()
        download_qlever_csv(query, path)
        seconds[name] = round(time.perf_counter() - t0, 1)
        print(f"  done in {seconds[name]} s")

    # Fold the per-taxon compound counts into the taxonomy table.
    counts_path = out_dir / "taxon_compound_counts.csv"
    taxonomy = pd.read_csv(out_dir / "taxonomy.csv")
    counts = pd.read_csv(counts_path)
    taxonomy = taxonomy.merge(counts, on="taxon", how="left")
    taxonomy["n_compounds"] = taxonomy["n_compounds"].fillna(0).astype(int)
    taxonomy.to_csv(out_dir / "taxonomy.csv", index=False)
    counts_path.unlink()

    structures = pd.read_csv(out_dir / "structures.csv")
    occurrences = pd.read_csv(out_dir / "occurrences.csv")
    references = pd.read_csv(out_dir / "references.csv")
    parents = pd.read_csv(out_dir / "taxon_parents.csv")

    manifest = {
        "source": "LOTUS natural product occurrences in Wikidata",
        "endpoint": QLEVER_API,
        "downloaded_at": started.isoformat(timespec="seconds"),
        "query_seconds": seconds,
        "counts": {
            "structure_rows": len(structures),
            "compounds": int(structures["compound"].nunique()),
            "inchikeys": int(structures["inchikey"].nunique()),
            "occurrences": len(occurrences),
            "taxa_with_compounds": int(occurrences["taxon"].nunique()),
            "references": len(references),
            "taxa_including_ancestors": len(taxonomy),
            "taxa_with_common_name": int(taxonomy["common_name"].notna().sum()),
            "parent_edges": len(parents),
        },
        "queries": QUERIES,
    }
    with open(out_dir / "manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)

    print(json.dumps(manifest["counts"], indent=2))
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--out",
        default="data/lotus",
        help="Output directory (default: data/lotus)",
    )
    args = parser.parse_args()
    download_all_lotus(args.out)


if __name__ == "__main__":
    main()
