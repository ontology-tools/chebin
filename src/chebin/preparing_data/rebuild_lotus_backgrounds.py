"""Rebuild only the LOTUS-based restricted backgrounds.

Reruns the LOTUS part of ``create_all_files`` for the broad human background
(HMDB + LOTUS Homo sapiens) and the Arabidopsis thaliana background, using the
ChEBI files already in the data folder. Nothing else is rebuilt: the ChEBI
files, the HMDB extraction and its Chebifier results, and Recon3D are reused
as they are, so only the LOTUS-dependent files change. The one exception: the
skeleton match (``skeleton_match.py``) is applied to the saved HMDB results
too, without new API calls, so both halves of the human background follow the
same rules. The Recon3D background is rebuilt as well (from the model already
in ``source_files/``, with MetaNetX's ``metanetx_chem_xref.tsv`` there too
if present; its UniChem lookups do go to the network, about 5-15 minutes), so all restricted backgrounds use the same leaf rules; skip it with
``--skip-recon3d``.

Use it after a change that only affects the LOTUS steps (for example the
SMILES order sent to Chebifier). The files it overwrites are first copied to
``<data>/backup_lotus_backgrounds_<timestamp>/``.

Usage::

    python -m chebin.preparing_data.rebuild_lotus_backgrounds
    python -m chebin.preparing_data.rebuild_lotus_backgrounds --no-download
    python -m chebin.preparing_data.rebuild_lotus_backgrounds --skip-recon3d
"""

import argparse
import json
import shutil
import time
from datetime import UTC, datetime
from pathlib import Path

from chebin.preparing_data.BiGG.get_model import gather_recon3d_leaves
from chebin.preparing_data.create_files import (
    INTERMEDIATE_SUBDIR,
    SOURCE_SUBDIR,
    _print_timing_summary,
    _run_stage,
)
from chebin.preparing_data.wikidata.combine_human_datasets import combine_datasets
from chebin.preparing_data.wikidata.find_missing_chebis import (
    apply_skeleton_match_to_tsv,
    run_find_missing_chebis,
)
from chebin.preparing_data.wikidata.get_lotus import download_lotus_csv
from chebin.preparing_data.wikidata.get_wikidata_lotus import (
    connect_lotus_csv_to_chebi_ids,
)
from chebin.preparing_data.wikidata.narrow_background_fishers import (
    gather_narrow_leaves,
)

# taxon label -> (Wikidata QID, find_missing_chebis preset)
TAXA = {
    "homo_sapiens": ("Q15978631", "lotus_hs"),
    "arabidopsis_thaliana": ("Q158695", "lotus_at"),
}


def rebuild_lotus_backgrounds(
    data_folder: str = "data",
    download: bool = True,
    recon3d: bool = True,
) -> None:
    data = Path(data_folder)
    source = data / SOURCE_SUBDIR
    intermediate = data / INTERMEDIATE_SUBDIR
    leaves_csv = str(data / "removed_leaf_classes_with_smiles.csv")
    inchikeys_csv = str(data / "removed_leaf_classes_with_inchikeys.csv")
    class_to_leaf = str(data / "class_to_leaf_descendants_map.json")
    parent_map = str(data / "chebi_parent_map.json")
    hmdb_updated = intermediate / (
        "hmdb_metabolites_extract_quantified_detected_updatedchebis.tsv"
    )
    combined_human = intermediate / "combined_hmdb_wikidata.tsv"
    human_json = data / "human_entities_leaves.json"
    arabidopsis_json = data / "arabidopsis_thaliana_leaves.json"
    recon3d_model = source / "Recon3D.json"
    recon3d_json = data / "recon3d_leaves.json"
    metanetx_xref = source / "metanetx_chem_xref.tsv"

    def paths(taxon: str) -> tuple[Path, Path, Path]:
        return (
            source / f"lotus_{taxon}.csv",
            intermediate / f"lotus_{taxon}_with_chebi_ids.tsv",
            intermediate / f"lotus_{taxon}_with_chebi_ids_updatedchebis.tsv",
        )

    # --- back up everything this run overwrites
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    backup = data / f"backup_lotus_backgrounds_{stamp}"
    overwritten = [p for taxon in TAXA for p in paths(taxon)]
    overwritten += [combined_human, human_json, arabidopsis_json, hmdb_updated]
    overwritten += [recon3d_json]
    backup.mkdir(parents=True)
    for path in overwritten:
        if path.exists():
            shutil.copy2(path, backup / path.name)
    print(f"Backed up {len(list(backup.iterdir()))} files to {backup}")

    timings: list[tuple[str, float]] = []
    t0 = time.time()
    for taxon, (qid, preset) in TAXA.items():
        csv_path, chebi_tsv, updated_tsv = paths(taxon)
        if download:
            _run_stage(
                f"download_lotus_{taxon}",
                timings,
                download_lotus_csv,
                qid,
                str(csv_path),
            )
        _run_stage(
            f"connect_lotus_{taxon}_to_chebi_ids",
            timings,
            connect_lotus_csv_to_chebi_ids,
            str(csv_path),
            str(chebi_tsv),
            inchikeys_csv=inchikeys_csv,
            smiles_csv=leaves_csv,
        )
        _run_stage(
            f"find_missing_chebis_{preset}",
            timings,
            run_find_missing_chebis,
            preset,
            compounds_file=str(chebi_tsv),
            output_file=str(updated_tsv),
            inchikeys_csv=inchikeys_csv,
        )

    if hmdb_updated.exists():
        _run_stage(
            "skeleton_match_hmdb",
            timings,
            apply_skeleton_match_to_tsv,
            str(hmdb_updated),
            inchikeys_csv=inchikeys_csv,
        )
        _run_stage(
            "combine_datasets",
            timings,
            combine_datasets,
            hmdb_path=str(hmdb_updated),
            wikidata_path=str(paths("homo_sapiens")[2]),
            output_path=str(combined_human),
        )
        _run_stage(
            "gather_narrow_leaves_homo_sapiens",
            timings,
            gather_narrow_leaves,
            compounds_tsv=str(combined_human),
            leaves_csv=leaves_csv,
            class_to_leaf_map=class_to_leaf,
            output_json=str(human_json),
            taxon_label="homo_sapiens",
            chebi_parent_map_json=parent_map,
        )
    else:
        print(f"{hmdb_updated} not found: skipping the broad human background.")

    _run_stage(
        "gather_narrow_leaves_arabidopsis_thaliana",
        timings,
        gather_narrow_leaves,
        compounds_tsv=str(paths("arabidopsis_thaliana")[2]),
        leaves_csv=leaves_csv,
        class_to_leaf_map=class_to_leaf,
        output_json=str(arabidopsis_json),
        taxon_label="arabidopsis_thaliana",
        chebi_parent_map_json=parent_map,
    )
    if recon3d and recon3d_model.exists():
        _run_stage(
            "gather_narrow_leaves_endogenous_human",
            timings,
            gather_recon3d_leaves,
            model_json_path=str(recon3d_model),
            leaves_csv=leaves_csv,
            class_to_leaf_map_json=class_to_leaf,
            output_json=str(recon3d_json),
            metanetx_xref_path=str(metanetx_xref) if metanetx_xref.exists() else None,
        )
        if not metanetx_xref.exists():
            print(
                f"{metanetx_xref} not found: Recon3D was built without the "
                "MetaNetX cross-references (far fewer compounds resolve).",
            )
    elif recon3d:
        print(f"{recon3d_model} not found: skipping the Recon3D background.")
    _print_timing_summary(timings, time.time() - t0)

    # --- before/after leaf counts
    for name in (human_json.name, arabidopsis_json.name, recon3d_json.name):
        old, new = backup / name, data / name
        if old.exists() and new.exists():
            n_old = len(json.loads(old.read_text())["narrow_leaves"])
            n_new = len(json.loads(new.read_text())["narrow_leaves"])
            print(f"{name}: {n_old} -> {n_new} leaves")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data-folder", default="data")
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Reuse the LOTUS CSVs already in source_files/ instead of downloading",
    )
    parser.add_argument(
        "--skip-recon3d",
        action="store_true",
        help="Don't rebuild the Recon3D background (it makes UniChem calls)",
    )
    args = parser.parse_args()
    rebuild_lotus_backgrounds(
        args.data_folder,
        download=not args.no_download,
        recon3d=not args.skip_recon3d,
    )


if __name__ == "__main__":
    main()
