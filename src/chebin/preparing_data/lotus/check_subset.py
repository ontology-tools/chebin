"""Check that the full LOTUS download reproduces a per-organism export.

Downloads the per-organism CSV for a taxon with ``get_lotus.py`` (unless one
is given) and compares it with the same taxon filtered out of the full
download made by ``download_all.py``. Run both downloads close together:
Wikidata changes continuously, so exports made on different days differ.

Usage::

    python -m chebin.preparing_data.lotus.check_subset --taxon Q15978631
    python -m chebin.preparing_data.lotus.check_subset --taxon Q158695 \\
        --narrow-csv data/lotus_arabidopsis_thaliana.csv
"""

import argparse
import sys
import tempfile
from pathlib import Path

import pandas as pd

from chebin.preparing_data.lotus.subset import occurrences_for_taxon, parse_qid
from chebin.preparing_data.wikidata.get_lotus import download_lotus_csv

KEY_COLUMNS = {
    "occurrences": ["compound", "taxon", "ref_qid"],
    "structures": ["compound", "inchikey", "smiles_conn"],
}


def _key_set(df: pd.DataFrame, columns: list[str]) -> set[tuple]:
    return set(df[columns].drop_duplicates().itertuples(index=False, name=None))


def compare(lotus_dir: str | Path, taxon: str, narrow_csv: str | Path) -> bool:
    """Print the differences between both sources and return True if none."""
    narrow = pd.read_csv(narrow_csv).rename(
        columns={
            "compound_inchikey": "inchikey",
            "compound_smiles_conn": "smiles_conn",
        },
    )
    full_occ = occurrences_for_taxon(lotus_dir, taxon)
    structures = pd.read_csv(Path(lotus_dir) / "structures.csv")
    full_struct = structures[structures["compound"].isin(full_occ["compound"])]

    identical = True
    for name, full_df in (("occurrences", full_occ), ("structures", full_struct)):
        cols = KEY_COLUMNS[name]
        a, b = _key_set(narrow, cols), _key_set(full_df, cols)
        print(
            f"{name}: per-organism {len(a)}, full download {len(b)}, "
            f"only per-organism {len(a - b)}, only full {len(b - a)}",
        )
        for label, extra in (("only per-organism", a - b), ("only full", b - a)):
            for row in sorted(extra)[:5]:
                print(f"  {label}: {row}")
        identical &= a == b
    return identical


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--taxon", required=True, help="Wikidata taxon QID")
    parser.add_argument("--lotus-dir", default="data/lotus")
    parser.add_argument(
        "--narrow-csv",
        help="Existing per-organism CSV; downloaded fresh if omitted",
    )
    args = parser.parse_args()

    if args.narrow_csv:
        ok = compare(args.lotus_dir, args.taxon, args.narrow_csv)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            narrow_csv = Path(tmp) / "narrow.csv"
            download_lotus_csv(f"Q{parse_qid(args.taxon)}", str(narrow_csv))
            ok = compare(args.lotus_dir, args.taxon, narrow_csv)

    print("IDENTICAL" if ok else "DIFFERENT")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
