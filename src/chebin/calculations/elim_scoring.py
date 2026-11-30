"""Topology-aware scoring with the elim algorithm (Alexa et al., 2006).

The classic test scores every class on its own, so the ancestors of an enriched
class inherit its signal and come out significant too. elim (topGO's
``elimCount``, Alexa, Rahnenführer & Lengauer, Bioinformatics 22:1600, 2006)
removes that inherited signal:

1. Classes are scored from the most specific to the most general: a class is
   only scored once all its tested descendants have been.
2. A class whose p-value is at most ``cutoff`` (0.01, topGO's default) is
   significant, and the units under it (leaves, or metabolites when counting
   metabolites) are removed from all its ancestors.
3. A class is scored on the 2x2 table without the units removed from it: they
   come off its own count *and* off the totals, for the study set and the
   background alike (topGO's ``numMembers``/``numSigAll``/``numAllMembers``
   for ``elimCount``).

Structures and roles are scored separately, each within its own hierarchy.

The p-values are not corrected for multiple testing: each is computed given
the results of the class's descendants, so the tests are dependent and the
usual correction theory does not apply (topGO vignette, section 6.2). The run
functions therefore set the correction to "none" with elim.

This module only rescores: the caller first computes the classic results
(which fix the classes tested and their counts) and then calls
:func:`elim_rescore` with a function giving the study and background units
under each class.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable
from collections.abc import Set as AbstractSet

import networkx as nx

SCORING_METHODS = ("classic", "elim")
DEFAULT_SCORING = "classic"
ELIM_CUTOFF = 0.01
SCORING_LABELS = {"classic": "Classic", "elim": "elim"}

# Significance threshold (colouring and high p-value pruning) per scoring
# method. elim p-values are uncorrected, so they use topGO's 0.01.
DEFAULT_P_VALUE_THRESHOLDS = {"classic": 0.05, "elim": ELIM_CUTOFF}

# (study units under the class, background units under the class)
UnitsUnder = Callable[[str, str], tuple[AbstractSet[Hashable], AbstractSet[Hashable]]]


def check_scoring(scoring: str) -> None:
    if scoring not in SCORING_METHODS:
        msg = f"scoring must be one of {SCORING_METHODS}, not {scoring!r}"
        raise ValueError(msg)


def default_p_value_threshold(scoring: str, p_value_threshold: float | None) -> float:
    """The given threshold, or the default for the scoring method if None."""
    check_scoring(scoring)
    if p_value_threshold is not None:
        return p_value_threshold
    return DEFAULT_P_VALUE_THRESHOLDS[scoring]


def correction_for_scoring(scoring: str, correction_method: str) -> str:
    """elim p-values are not corrected (see the module docstring)."""
    check_scoring(scoring)
    if scoring == "elim" and correction_method != "none":
        print(
            f"elim scoring: p-values are not corrected for multiple testing "
            f"(ignoring correction method {correction_method!r}).",
        )
        return "none"
    return correction_method


def _ancestors(iri: str, parents_map: dict, cache: dict) -> set[str]:
    """All ancestors of iri in parents_map (memoised in cache)."""
    if iri in cache:
        return cache[iri]
    result: set[str] = set()
    stack = list(parents_map.get(iri, []))
    while stack:
        parent = stack.pop()
        if parent in result:
            continue
        if parent in cache:
            result.add(parent)
            result |= cache[parent]
            continue
        result.add(parent)
        stack.extend(parents_map.get(parent, []))
    cache[iri] = result
    return result


def bottom_up_order(
    classes: Iterable[str],
    parents_map: dict,
) -> tuple[list[str], dict]:
    """Classes ordered so that each comes after all its descendants among them.

    Also returns each class's ancestors among ``classes``.
    """
    classes = set(classes)
    cache: dict[str, set[str]] = {}
    tested_ancestors = {
        iri: _ancestors(iri, parents_map, cache) & classes for iri in classes
    }
    graph = nx.DiGraph()
    graph.add_nodes_from(classes)
    graph.add_edges_from(
        (iri, ancestor)
        for iri, ancestors in tested_ancestors.items()
        for ancestor in ancestors
    )
    # Sort ties by IRI so the order (and the log) is reproducible.
    order = list(nx.lexicographical_topological_sort(graph))
    return order, tested_ancestors


def elim_rescore(
    results: dict,
    parents_map: dict,
    units_under: UnitsUnder,
    cutoff: float = ELIM_CUTOFF,
) -> dict:
    """Rescore classic Fisher results with elim, in place.

    ``results`` holds the classic results (``n_ss_annotated``, ``n_ss_leaves``,
    ``n_bg_annotated``, ``n_bg_leaves``, ``p_value``, ``hierarchy``) of every
    tested class. ``units_under(iri, hierarchy)`` gives the study-set and
    background units counted under a class (leaves or metabolites), the same
    units the classic counts were made from.

    Each result gets the elim counts and p-value, plus ``p_value_classic``,
    ``n_ss_eliminated``/``n_bg_eliminated`` (units removed from it),
    ``scoring`` = "elim" and ``elim_cutoff``.
    """
    # Imported here: fishers_calculations imports this module.
    from chebin.calculations.fishers_calculations import calculate_p_value

    families: dict[str, list[str]] = {}
    for iri, info in results.items():
        if info.get("p_value") is not None:
            families.setdefault(info.get("hierarchy", "structure"), []).append(iri)

    for hierarchy, classes in families.items():
        order, tested_ancestors = bottom_up_order(classes, parents_map)
        eliminated: dict[str, set[Hashable]] = {}
        for iri in order:
            info = results[iri]
            study_units, background_units = units_under(iri, hierarchy)
            removed = eliminated.pop(iri, set())
            n_ss_removed = len(study_units & removed)
            n_bg_removed = len(background_units & removed)

            info["p_value_classic"] = info["p_value"]
            info["n_ss_eliminated"] = n_ss_removed
            info["n_bg_eliminated"] = n_bg_removed
            info["scoring"] = "elim"
            info["elim_cutoff"] = cutoff
            if n_ss_removed or n_bg_removed:
                # Removed from the class and from the totals alike.
                info["n_ss_annotated"] -= n_ss_removed
                info["n_ss_leaves"] -= n_ss_removed
                info["n_bg_annotated"] -= n_bg_removed
                info["n_bg_leaves"] -= n_bg_removed
                odds, p_value = calculate_p_value(
                    info["n_ss_annotated"],
                    info["n_ss_leaves"],
                    info["n_bg_annotated"],
                    info["n_bg_leaves"],
                )
                info["odds_ratio"] = odds
                info["p_value"] = p_value

            if info["p_value"] is not None and info["p_value"] <= cutoff:
                members = study_units | background_units
                for ancestor in tested_ancestors[iri]:
                    eliminated.setdefault(ancestor, set()).update(members)

        n_significant = sum(
            1
            for iri in classes
            if results[iri]["p_value"] is not None and results[iri]["p_value"] <= cutoff
        )
        print(
            f"elim ({hierarchy}): {len(classes)} classes scored, "
            f"{n_significant} with p <= {cutoff}.",
        )
    return results


def leaf_units_under(
    study_leaves: Iterable[str],
    structure_background: Callable[[str], set[str]],
    role_background: Callable[[str], set[str]],
    class_to_leaf_map: dict,
    roles_to_leaves_map: dict,
) -> UnitsUnder:
    """``units_under`` for leaf counting.

    ``structure_background(iri)``/``role_background(iri)`` give the background
    leaves counted under a class/role, exactly as the classic count does.
    """
    study = set(study_leaves)

    def units_under(iri: str, hierarchy: str) -> tuple[set[str], set[str]]:
        if hierarchy == "role":
            leaves = set(roles_to_leaves_map.get(iri, []))
            return leaves & study, role_background(iri)
        leaves = set(class_to_leaf_map.get(iri, []))
        return leaves & study, structure_background(iri)

    return units_under
