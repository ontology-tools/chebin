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
