"""Recon3D leaf resolution follows the per-compound 150-leaf cap."""

from chebin.preparing_data.BiGG.get_model import resolve_to_leaves

IRI = "http://purl.obolibrary.org/obo/CHEBI_"
LEAF_IDS = {f"{IRI}1", f"{IRI}2"}
CLASS_TO_LEAF = {
    f"{IRI}10": [f"leaf{i}" for i in range(100)],
    f"{IRI}11": [f"leaf{i}" for i in range(90, 160)],  # 10 shared with CHEBI:10
    f"{IRI}12": [f"leaf{i}" for i in range(40)],
}


def test_leaf_candidates_are_kept_and_classes_ignored():
    leaves, method = resolve_to_leaves(
        ["CHEBI:1", "CHEBI:2", "CHEBI:10"],
        LEAF_IDS,
        CLASS_TO_LEAF,
    )
    assert (leaves, method) == ({f"{IRI}1", f"{IRI}2"}, "leaf")


def test_classes_within_the_limit_together_are_expanded():
    leaves, method = resolve_to_leaves(
        ["CHEBI:10", "CHEBI:12"],
        LEAF_IDS,
        CLASS_TO_LEAF,
    )
    assert method == "expansion"
    assert len(leaves) == 100


def test_classes_over_the_limit_together_exclude_the_compound():
    # 100 + 70 leaves, 10 shared: 160 > 150, though each class is under it
    assert resolve_to_leaves(["CHEBI:10", "CHEBI:11"], LEAF_IDS, CLASS_TO_LEAF) == (
        set(),
        "none",
    )


# --- MetaNetX fallback ---------------------------------------------------

import json

from chebin.preparing_data.BiGG.get_model import (
    gather_recon3d_leaves,
    load_metanetx_chebi_map,
)

XREF = """\
#source\tID\tdescription
CHEBI:1\tMNXM10\tleaf one
chebi:99\tMNXM10\tsecondary/obsolete/fantasy identifier
bigg.metabolite:aaa\tMNXM10\tcompound aaa
biggM:M_aaa\tMNXM10\tsecondary/obsolete/fantasy identifier
CHEBI:2\tMNXM20\tleaf two
CHEBI:3\tMNXM30\tleaf three
vmhM:ccc\tMNXM30\tcompound ccc
"""


def _compounds(**metanetx):
    return {
        base: {
            "name": base,
            "chebi": set(),
            "hmdb": set(),
            "inchi_key": set(),
            "metanetx": set(mnx),
        }
        for base, mnx in metanetx.items()
    }


def test_metanetx_maps_bigg_ids_and_annotated_mnx_ids(tmp_path):
    xref = tmp_path / "chem_xref.tsv"
    xref.write_text(XREF)
    compounds = _compounds(aaa=[], bbb=["MNXM20"], ccc=[], ddd=["MNXM_gone"])
    assert load_metanetx_chebi_map(xref, compounds) == {
        "aaa": {"CHEBI:1"},  # the secondary chebi:99 is not taken
        "bbb": {"CHEBI:2"},
        "ccc": {"CHEBI:3"},
    }


def test_gather_uses_metanetx_only_for_unresolved_compounds(tmp_path):
    xref = tmp_path / "chem_xref.tsv"
    xref.write_text(XREF)
    model = tmp_path / "model.json"
    model.write_text(
        json.dumps(
            {
                "metabolites": [
                    # BiGG's own ChEBI ID wins over MetaNetX's
                    {"id": "aaa_c", "annotation": {"chebi": ["CHEBI:2"]}},
                    {"id": "aaa_m", "annotation": {}},
                    {"id": "ccc_c", "annotation": {}},
                    {"id": "eee_c", "annotation": {}},
                ],
            },
        ),
    )
    leaves_csv = tmp_path / "leaves.csv"
    leaves_csv.write_text("IRI\n" + "".join(f"{IRI}{n}\n" for n in (1, 2, 3)))
    class_map = tmp_path / "class_map.json"
    class_map.write_text("{}")
    out = tmp_path / "out.json"

    leaves, unresolved = gather_recon3d_leaves(
        model_json_path=str(model),
        leaves_csv=leaves_csv,
        class_to_leaf_map_json=class_map,
        output_json=out,
        metanetx_xref_path=xref,
    )
    assert leaves == {f"{IRI}2", f"{IRI}3"}
    assert unresolved == ["eee"]
    counts = json.loads(out.read_text())["resolution_counts"]
    assert counts["resolved_leaf_direct"] == 1
    assert counts["resolved_via_metanetx_leaf"] == 1
