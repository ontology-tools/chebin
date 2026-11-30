"""elim scoring on a small hand-made hierarchy (chebin.calculations.elim_scoring).

Hierarchy (child -> parent):

    R
    |- A
    |  |- B      leaves b1..b4
    |  |         leaves a1..a4 (directly under A)
    |- C         leaves c1..c32

40 background leaves. Study set: b1, b2, b3, c1.
"""

import random

import pytest
from scipy.stats import fisher_exact

from chebin.calculations.elim_scoring import (
    bottom_up_order,
    correction_for_scoring,
    default_p_value_threshold,
    elim_rescore,
    leaf_units_under,
)
from chebin.calculations.fishers_calculations import (
    calculate_p_value,
    correction_header_lines,
    standard_leaf_units_under,
)

B_LEAVES = {f"b{i}" for i in range(1, 5)}
A_LEAVES = B_LEAVES | {f"a{i}" for i in range(1, 5)}
C_LEAVES = {f"c{i}" for i in range(1, 33)}
R_LEAVES = A_LEAVES | C_LEAVES
CLASS_TO_LEAVES = {"R": R_LEAVES, "A": A_LEAVES, "B": B_LEAVES, "C": C_LEAVES}
PARENTS = {"A": ["R"], "B": ["A"], "C": ["R"]}
STUDY = {"b1", "b2", "b3", "c1"}


def p_greater(a, b, c, d):
    return fisher_exact([[a, b], [c, d]], alternative="greater")[1]


def classic_results(class_to_leaves, study, background, hierarchy="structure"):
    results = {}
    for iri, leaves in class_to_leaves.items():
        n_ss = len(leaves & study)
        n_bg = len(leaves & background)
        odds, p = calculate_p_value(n_ss, len(study), n_bg, len(background))
        results[iri] = {
            "n_ss_annotated": n_ss,
            "n_ss_leaves": len(study),
            "n_bg_annotated": n_bg,
            "n_bg_leaves": len(background),
            "odds_ratio": odds,
            "p_value": p,
            "hierarchy": hierarchy,
        }
    return results


def units_under_for(class_to_leaves, study, background):
    return leaf_units_under(
        study,
        structure_background=lambda iri: class_to_leaves[iri] & background,
        role_background=lambda iri: class_to_leaves[iri] & background,
        class_to_leaf_map={k: sorted(v) for k, v in class_to_leaves.items()},
        roles_to_leaves_map={k: sorted(v) for k, v in class_to_leaves.items()},
    )


def run_elim(class_to_leaves=CLASS_TO_LEAVES, parents=PARENTS, study=STUDY):
    background = set().union(*class_to_leaves.values())
    results = classic_results(class_to_leaves, study, background)
    return elim_rescore(
        results,
        parents,
        units_under_for(class_to_leaves, study, background),
    )


def test_bottom_up_order_puts_descendants_first():
    order, ancestors = bottom_up_order(["R", "A", "B", "C"], PARENTS)
    assert order.index("B") < order.index("A") < order.index("R")
    assert order.index("C") < order.index("R")
    assert ancestors["B"] == {"A", "R"}
    assert ancestors["R"] == set()


def test_bottom_up_order_skips_untested_intermediate_classes():
    # A is not tested, but B's removal must still reach R.
    _, ancestors = bottom_up_order(["R", "B"], PARENTS)
    assert ancestors["B"] == {"R"}


def test_most_specific_class_keeps_its_classic_p_value():
    results = run_elim()
    # B: 3 of the 4 study leaves, 4 of the 40 background leaves.
    assert results["B"]["p_value"] == pytest.approx(p_greater(3, 1, 1, 35))
    assert results["B"]["p_value"] <= 0.01
    assert results["B"]["p_value_classic"] == results["B"]["p_value"]
    assert results["B"]["n_ss_eliminated"] == 0


def test_ancestor_loses_the_leaves_of_its_significant_child():
    results = run_elim()
    a = results["A"]
    # Classic: 3 of 4 study leaves, 8 of 40 background leaves.
    assert a["p_value_classic"] == pytest.approx(p_greater(3, 1, 5, 31))
    # elim removes b1..b4 from A *and* from the totals (topGO elimCount):
    # 0 of 1 study leaves, 4 of 36 background leaves.
    assert (a["n_ss_annotated"], a["n_ss_leaves"]) == (0, 1)
    assert (a["n_bg_annotated"], a["n_bg_leaves"]) == (4, 36)
    assert (a["n_ss_eliminated"], a["n_bg_eliminated"]) == (3, 4)
    assert a["p_value"] == pytest.approx(1.0)


def test_removal_reaches_all_ancestors():
    results = run_elim()
    r = results["R"]
    # A wasn't significant after elim, so R only loses B's leaves.
    assert (r["n_ss_eliminated"], r["n_bg_eliminated"]) == (3, 4)
    assert (r["n_ss_annotated"], r["n_ss_leaves"]) == (1, 1)
    assert (r["n_bg_annotated"], r["n_bg_leaves"]) == (36, 36)


def test_unrelated_branch_is_untouched():
    results = run_elim()
    c = results["C"]
    assert c["n_ss_eliminated"] == 0
    assert c["p_value"] == c["p_value_classic"]


def test_result_does_not_depend_on_dict_order():
    expected = {k: v["p_value"] for k, v in run_elim().items()}
    items = list(CLASS_TO_LEAVES.items())
    random.Random(1).shuffle(items)
    shuffled = {k: v["p_value"] for k, v in run_elim(dict(items)).items()}
    assert shuffled == pytest.approx(expected)


def test_class_with_two_parents_removes_from_both():
    # B also sits under C now.
    class_to_leaves = {**CLASS_TO_LEAVES, "C": C_LEAVES | B_LEAVES}
    parents = {**PARENTS, "B": ["A", "C"]}
    results = run_elim(class_to_leaves, parents)
    assert results["A"]["n_ss_eliminated"] == 3
    assert results["C"]["n_ss_eliminated"] == 3
    # c1 is left in C: 1 of 1 study leaves, 32 of 36 background leaves.
    assert results["C"]["p_value"] == pytest.approx(p_greater(1, 0, 31, 4))


def test_removal_of_significant_ancestor_accumulates():
    # D under B, with all of B's study leaves: D significant removes b1..b3
    # from B, so B is no longer significant; A still loses only D's leaves.
    class_to_leaves = {**CLASS_TO_LEAVES, "D": {"b1", "b2", "b3"}}
    parents = {**PARENTS, "D": ["B"]}
    results = run_elim(class_to_leaves, parents)
    assert results["D"]["p_value"] <= 0.01
    assert results["B"]["n_ss_eliminated"] == 3
    assert results["B"]["n_bg_eliminated"] == 3
    assert results["B"]["p_value"] > 0.01
    assert results["A"]["n_bg_eliminated"] == 3


def test_structures_and_roles_are_scored_separately():
    background = set(R_LEAVES)
    structures = classic_results(CLASS_TO_LEAVES, STUDY, background)
    # A role hierarchy with the same shape; role_B also has leaf a1.
    role_leaves = {f"role_{k}": set(v) for k, v in CLASS_TO_LEAVES.items()}
    role_leaves["role_B"].add("a1")
    roles = classic_results(role_leaves, STUDY, background, hierarchy="role")
    leaves = {**CLASS_TO_LEAVES, **role_leaves}
    parents = {
        **PARENTS,
        **{f"role_{k}": [f"role_{p}" for p in v] for k, v in PARENTS.items()},
    }
    # A structure listed as a parent of a role must not get the role's removal.
    parents["role_B"].append("A")
    results = elim_rescore(
        {**structures, **roles},
        parents,
        units_under_for(leaves, STUDY, background),
    )
    assert results["role_B"]["p_value"] <= 0.01
    assert results["role_A"]["n_bg_eliminated"] == 5  # b1..b4 and a1
    assert results["A"]["n_bg_eliminated"] == 4  # from B only, not role_B


def test_no_correction_and_threshold_for_elim(capsys):
    assert correction_for_scoring("elim", "benjamini_hochberg") == "none"
    assert "not corrected" in capsys.readouterr().out
    assert (
        correction_for_scoring("classic", "benjamini_hochberg") == "benjamini_hochberg"
    )
    assert default_p_value_threshold("elim", None) == 0.01
    assert default_p_value_threshold("classic", None) == 0.05
    assert default_p_value_threshold("elim", 0.2) == 0.2
    with pytest.raises(ValueError):
        default_p_value_threshold("weight01", None)


def test_csv_header_states_elim():
    results = run_elim()
    for info in results.values():
        info["correction_method"] = "none"
    lines = correction_header_lines(results)
    assert lines[0] == "# Scoring: elim (cutoff 0.01), p-values not corrected"
    assert lines[1] == "# Correction method: None"


def test_standard_units_leave_out_non_structural_role_leaves():
    """On the standard background a role's background leaves are restricted to
    the structural leaves, like a structure class's (atoms have roles too)."""
    structural = {"b1", "c1"}
    units_under = standard_leaf_units_under(
        ["b1"],
        {"B": ["b1", "atom1"]},
        {"role_X": ["b1", "c1", "atom1"]},
        structural,
    )
    assert units_under("role_X", "role") == ({"b1"}, {"b1", "c1"})
    assert units_under("B", "structure") == ({"b1"}, {"b1"})
