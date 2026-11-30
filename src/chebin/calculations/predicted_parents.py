"""Rules for which Chebifier-predicted parent classes may stand in for a structure.

When a structure has no ChEBI entry of its own, Chebifier predicts parent classes
for it, which are then expanded to all their leaf descendants. Left unchecked, a
generic prediction (e.g. "organooxygen compound", ~115k leaves) swamps whatever
it is added to. The same two rules therefore apply wherever predicted parents are
used -- building the restricted backgrounds and resolving study-set SMILES:

1. Of several predicted parents, keep only the deepest in the hierarchy.
2. If those classes together have more leaf descendants (the union of their
   leaves) than the limit, the structure is left out: none of its classes is
   expanded (:func:`exceeds_leaf_limit`).

The limit is stricter for the study set (:data:`STUDY_SET_LEAF_LIMIT`, also
applied to ChEBI class IDs typed into the study set) than for the backgrounds
(:data:`LEAF_EXPANSION_LIMIT`). In the study set each leaf counts as one
observation in the Fisher test, so one broad input can dominate a study set of
a few dozen metabolites; a background has many thousands of leaves. The
difference is safe in this direction: a structure kept in the background but
left out of the study set is just a background compound that isn't in the
study set, while every study-set leaf is still in the background.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable

from chebin.calculations.data_files import CLASS_TO_LEAF_MAP, PARENT_MAP
from chebin.config import require_data_path

#: A structure whose classes together have more leaf descendants than this is
#: left out, to keep high-level classes from inflating a background or study set.
LEAF_EXPANSION_LIMIT = 150

#: The same for one study-set input (a ChEBI class ID, or the parents
#: Chebifier predicted for a structure): one with more leaves is left out.
STUDY_SET_LEAF_LIMIT = 50


def exceeds_leaf_limit(
    iris: Iterable[str],
    leaves_of: Callable[[str], Iterable[str]],
    limit: int = LEAF_EXPANSION_LIMIT,
) -> bool:
    """Whether one structure's classes span more than ``limit`` leaves.

    ``iris`` are the structure's (deepest) ChEBI classes and ``leaves_of`` gives
    a class's leaf descendants (a leaf: itself). Counts the union, so leaves
    shared by two classes are counted once.
    """
    span: set[str] = set()
    for iri in iris:
        span.update(leaves_of(iri))
        if len(span) > limit:
            return True
    return False


_CHEBI_IRI_PREFIX = "http://purl.obolibrary.org/obo/CHEBI_"


def _calculate_depth_to_root(chebi_iri, parent_map, memo=None):
    """Recursively calculate depth (path length) from a node to the root.

    Uses memoization to avoid recalculating already-seen nodes.
    If multiple parents exist, returns the maximum depth among them.
    """
    if memo is None:
        memo = {}
    if chebi_iri in memo:
        return memo[chebi_iri]

    parents = parent_map.get(chebi_iri, [])
    if not parents:
        memo[chebi_iri] = 0
        return 0

    # depth = 1 + maximum depth among all parents
    depth = 1 + max(_calculate_depth_to_root(p, parent_map, memo) for p in parents)
    memo[chebi_iri] = depth
    return depth


def filter_chebifier_parents(parent_chebis, chebi_parent_map, memo=None):
    """If Chebifier finds several parent classes for a given class (that does not have its own CHEBI ID),
    we want to only keep the parent(s) furthest down the hierarchy, i.e. the one(s) with the longest path to the root.
    This is to avoid inflating the background with very high-level classes.

    Input: list of parent CHEBI IDs (strings), and the CHEBI parent-child map --
           either a ready dict or a path to its JSON file. Callers iterating over
           many entities should load the JSON once and pass the dict, since this
           function is typically called once per multi-ID entity.
    Output: list of parent CHEBI IDs (strings) that are furthest down the hierarchy.
            should only be one parent unless there is a tie
    """

    if isinstance(chebi_parent_map, str):
        with open(chebi_parent_map, encoding="utf-8") as f:
            chebi_parent_map = json.load(f)

    # calculate path length to root for each parent CHEBI ID using memoization
    if memo is None:
        memo = {}
    parent_path_lengths = {
        p: _calculate_depth_to_root(p, chebi_parent_map, memo) for p in parent_chebis
    }

    # find the maximum path length
    max_path_length = max(parent_path_lengths.values())

    # choose the parent(s) with the maximum path length
    chosen_parents = [
        parent
        for parent, path_length in parent_path_lengths.items()
        if path_length == max_path_length
    ]

    return chosen_parents


_parent_map = None
_class_leaves = None
_depth_memo: dict[str, int] = {}


def _get_parent_map_and_class_leaves():
    """Lazily load and memoize the parent map and the classes' leaves.

    Only classes within the limit keep their leaf sets: a class over it
    exceeds the limit by itself, so a placeholder of LEAF_EXPANSION_LIMIT + 1
    items is enough there, and the (large) map isn't kept in memory. Loaded on
    first use so that importing this module doesn't require the data folder to
    be configured yet.
    """
    global _parent_map, _class_leaves
    if _parent_map is None or _class_leaves is None:
        with open(require_data_path(PARENT_MAP), encoding="utf-8") as f:
            _parent_map = json.load(f)
        with open(require_data_path(CLASS_TO_LEAF_MAP), encoding="utf-8") as f:
            _class_leaves = {
                cls: (
                    frozenset(leaves)
                    if len(leaves) <= LEAF_EXPANSION_LIMIT
                    else range(LEAF_EXPANSION_LIMIT + 1)
                )
                for cls, leaves in json.load(f).items()
            }
    return _parent_map, _class_leaves


def select_expandable_parents(parent_ids):
    """Apply both rules to one structure's predicted parents.

    parent_ids are ``CHEBI:123`` CURIEs as Chebifier's results are turned into.
    Returns (kept, skipped_too_general), both as CURIEs: the deepest parents
    are all kept when together they have at most STUDY_SET_LEAF_LIMIT leaf
    descendants, and all skipped otherwise. Parents dropped for not being the
    deepest are in neither list -- the background builder doesn't report those
    either.
    """
    if not parent_ids:
        return [], []
    parent_map, class_leaves = _get_parent_map_and_class_leaves()

    iris = [_CHEBI_IRI_PREFIX + cid.split(":", 1)[1] for cid in parent_ids]
    deepest = (
        filter_chebifier_parents(iris, parent_map, _depth_memo)
        if len(iris) > 1
        else iris
    )

    curies = ["CHEBI:" + iri.removeprefix(_CHEBI_IRI_PREFIX) for iri in deepest]
    # A class missing from the map has no descendants: it is a leaf itself.
    if exceeds_leaf_limit(
        deepest,
        lambda iri: class_leaves.get(iri, (iri,)),
        STUDY_SET_LEAF_LIMIT,
    ):
        return [], curies
    return curies, []


def over_study_set_limit(iri: str, class_to_leaf_map: dict) -> int | None:
    """The number of leaves of a study-set class input over STUDY_SET_LEAF_LIMIT.

    None if the input is within the limit (a leaf is not in the map, so it
    always is). Counts all the class's leaves, as for predicted parents.
    """
    n_leaves = len(class_to_leaf_map.get(iri, ()))
    return n_leaves if n_leaves > STUDY_SET_LEAF_LIMIT else None
