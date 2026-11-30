"""Report which study-set inputs could not be linked to anything the analysis counts.

An input is a ChEBI ID as submitted (a SMILES or InChI has already been resolved to
one or more IDs by then). It is analysed through its leaves: the input itself if
it is a leaf, otherwise its leaf descendants. An input none of whose leaves ends up
in the analysed study set contributes nothing to the results. Before this report
such inputs were dropped without a word -- a role ID, an ID that doesn't exist or
an old ID ChEBI has since replaced all ran as if they had never been submitted.
"""

from __future__ import annotations

import json
import os

from chebin.calculations.data_files import REPLACED_BY_MAP
from chebin.calculations.pre_fishers_calculations import (
    get_all_leaf_ids,
    get_structural_leaf_ids,
)
from chebin.calculations.predicted_parents import (
    STUDY_SET_LEAF_LIMIT,
    over_study_set_limit,
)
from chebin.calculations.visualizations_and_pruning import _load_id_to_name_map
from chebin.config import data_path

_IRI_PREFIX = "http://purl.obolibrary.org/obo/"

#: Why an input was not linked, as shown to the user.
REASON_MESSAGES = {
    "replaced": "an old ChEBI ID that has been replaced",
    "not_in_chebi": "not found in ChEBI",
    "role": "a role (what a compound does or is used for), not a chemical structure",
    "no_structures": "in ChEBI, but has no chemical structures under it to analyse",
    "not_structural": "not classified as a chemical structure in ChEBI",
    "outside_background": (
        "outside the chosen background, and background expansion is switched off"
    ),
    # Formatted with the class's number of leaves (n) and the limit.
    "too_general": (
        "a class with {n:,} leaves, more than the {limit} allowed for one input, "
        "so it would count as {n:,} separate metabolites; please use a more "
        "specific class or compound if you can"
    ),
}

_replaced_by_cache: tuple[str, float, dict] | None = None


def _load_replaced_by_map() -> dict:
    """Return the deprecated-ID -> replacement map, or {} if the data folder lacks it."""
    global _replaced_by_cache

    path = data_path(REPLACED_BY_MAP)
    if not os.path.exists(path):
        return {}
    mtime = os.path.getmtime(path)
    if _replaced_by_cache is None or _replaced_by_cache[:2] != (path, mtime):
        with open(path) as f:
            _replaced_by_cache = (path, mtime, json.load(f))
    return _replaced_by_cache[2]


def _short_id(iri: str) -> str:
    return iri.removeprefix(_IRI_PREFIX)


def _curie(iri: str) -> str:
    return _short_id(iri).replace("_", ":", 1)


def _reason_not_linked(
    iri: str,
    input_leaves: set[str],
    class_to_leaf_map: dict,
    roles_to_leaves_map: dict,
    removed_leaves_csv: str,
) -> tuple[str, str | None]:
    """Return (reason code, replacement ID or None) for an input with no analysed leaf."""
    short_id = _short_id(iri)
    is_class_with_leaves = iri in class_to_leaf_map
    is_leaf = iri in get_all_leaf_ids(removed_leaves_csv)

    if is_class_with_leaves or is_leaf:
        # It has leaves, but none were analysed: either they aren't structures, or
        # (restricted backgrounds without expansion) they lie outside the background.
        if not input_leaves & get_structural_leaf_ids(removed_leaves_csv):
            return ("role" if iri in roles_to_leaves_map else "not_structural"), None
        return "outside_background", None

    replacement = _load_replaced_by_map().get(short_id)
    if replacement:
        return "replaced", replacement.replace("_", ":", 1)
    if not _load_id_to_name_map().get(short_id):
        return "not_in_chebi", None
    if iri in roles_to_leaves_map:
        return "role", None
    return "no_structures", None


def report_inputs(
    studyset_inputs: list[str],
    studyset_leaves: list[str] | set[str],
    class_to_leaf_map: dict,
    roles_to_leaves_map: dict,
    removed_leaves_csv: str,
    count: str = "leaves",
) -> dict:
    """Count the inputs and explain each one that was not linked to an analysed leaf.

    With ``count="leaves"`` (the default) a class input with more than
    STUDY_SET_LEAF_LIMIT leaves was left out of the study set, and is reported
    as ``too_general``; counting metabolites has no such limit.

    Args:
        studyset_inputs: The submitted ChEBI IDs, as full IRIs (duplicates are
            counted once).
        studyset_leaves: The leaves actually analysed.
        class_to_leaf_map, roles_to_leaves_map, removed_leaves_csv: The data
            files the analysis used.

    Returns:
        {"input_summary": {"submitted": n, "linked": n, "not_linked": n},
         "unlinked_inputs": [{"input": "CHEBI:35222", "name": "inhibitor",
                              "reason": "role", "message": "...",
                              "replaced_by": None}, ...]}
    """
    analysed = set(studyset_leaves)
    inputs = list(dict.fromkeys(studyset_inputs))
    names = _load_id_to_name_map()

    unlinked = []
    for iri in inputs:
        n_over = (
            over_study_set_limit(iri, class_to_leaf_map) if count == "leaves" else None
        )
        if n_over is not None:
            # Checked first: its leaves may still be analysed through other inputs.
            unlinked.append(
                {
                    "input": _curie(iri),
                    "name": names.get(_short_id(iri)),
                    "reason": "too_general",
                    "message": REASON_MESSAGES["too_general"].format(
                        n=n_over,
                        limit=STUDY_SET_LEAF_LIMIT,
                    ),
                    "replaced_by": None,
                    "n_leaves": n_over,
                },
            )
            continue
        input_leaves = set(class_to_leaf_map.get(iri, [iri]))
        if input_leaves & analysed:
            continue
        reason, replaced_by = _reason_not_linked(
            iri,
            input_leaves,
            class_to_leaf_map,
            roles_to_leaves_map,
            removed_leaves_csv,
        )
        message = REASON_MESSAGES[reason]
        if replaced_by:
            new_name = names.get(replaced_by.replace(":", "_", 1))
            message += f"; use {replaced_by}" + (f" ({new_name})" if new_name else "")
        unlinked.append(
            {
                "input": _curie(iri),
                "name": names.get(_short_id(iri)),
                "reason": reason,
                "message": message,
                "replaced_by": replaced_by,
            },
        )

    return {
        "input_summary": {
            "submitted": len(inputs),
            "linked": len(inputs) - len(unlinked),
            "not_linked": len(unlinked),
        },
        "unlinked_inputs": unlinked,
    }
