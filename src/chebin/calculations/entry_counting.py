"""Count metabolites ("entries") instead of leaves in the Fisher test.

Only for a background with per-entry leaves, i.e. one built from your own list
(:func:`chebin.calculations.user_background.build_user_background`), and only
for the unweighted test. Leaf counting stays the default everywhere.

Each study-set entry and each background entry is one metabolite with its own
set of ChEBI leaves (one leaf for a compound with its own entry, several for a
class such as glucose or for the stereoisomers of a skeleton match). Then:

- A metabolite counts under a class C only if **all** its leaves are under C
  (and under a role only if all its leaves have that role). Glucose (17
  leaves) counts under glucose, aldohexose and hexose, but not under
  D-glucose. So a broad entry can't inflate the counts of specific classes.
- Two entries are the same metabolite when they have the same leaves
  (``CCO`` and ``CHEBI:16236``); duplicates count once.
- A study-set metabolite that isn't in the background (no background entry
  with the same leaves) is added to it with ``expand_background``, and left
  out of the study set otherwise.
- Background entries over the 150-leaf cap are included: each is one
  metabolite and only counts under the general classes that hold all its
  leaves, so the cap (needed against leaf inflation) isn't needed here.
- Only classes and roles with at least one study-set metabolite are tested.

The table is the usual 2x2 one, with metabolites instead of leaves: study
metabolites under C, study metabolites, background metabolites under C,
background metabolites.
"""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Iterable

from chebin.calculations.fishers_calculations import calculate_p_value
from chebin.calculations.visualizations_and_pruning import id_to_name

IRI_PREFIX = "http://purl.obolibrary.org/obo/"
COUNT_MODES = ("leaves", "entries")

LeafSet = frozenset[str]


def check_count_mode(count: str) -> None:
    if count not in COUNT_MODES:
        msg = f"count must be one of {COUNT_MODES}, not {count!r}"
        raise ValueError(msg)


def _leaves_of(iri: str, all_leaves: set[str], class_to_leaf_map: dict) -> set[str]:
    if iri in all_leaves:
        return {iri}
    return set(class_to_leaf_map.get(iri, []))


def background_entry_sets(
    narrow_background_leaves_json: str,
    class_to_leaf_map: dict,
    all_leaves: set[str],
) -> tuple[set[LeafSet], int]:
    """The background's metabolites as leaf sets, and how many were over the cap.

    Raises ValueError for a background without per-entry leaves.
    """
    with open(narrow_background_leaves_json, encoding="utf-8") as f:
        payload = json.load(f)
    entries = payload.get("entries")
    if payload.get("kind") != "user" or not isinstance(entries, dict) or not entries:
        msg = (
            "Counting metabolites needs your own background with its entries "
            "(build_user_background); this background only has leaves."
        )
        raise ValueError(msg)
    sets: set[LeafSet] = set()
    over_cap = 0
    for entry in entries.values():
        status = entry.get("status")
        if status == "ok":
            leaves = frozenset(entry.get("leaves", []))
        elif status == "over_cap":
            leaves = frozenset().union(
                *(
                    _leaves_of(IRI_PREFIX + cid, all_leaves, class_to_leaf_map)
                    for cid in entry.get("chebi_ids", [])
                ),
            )
            over_cap += bool(leaves)
        else:
            continue
        if leaves:
            sets.add(leaves)
    return sets, over_cap


def study_entry_sets(
    entries: Iterable[Iterable[str]],
    class_to_leaf_map: dict,
    all_leaves: set[str],
) -> list[LeafSet | None]:
    """Each study-set entry's leaves (its IDs are normalised IRIs); None if none."""
    sets: list[LeafSet | None] = []
    for ids in entries:
        leaves = frozenset().union(
            *(_leaves_of(iri, all_leaves, class_to_leaf_map) for iri in ids),
        )
        sets.append(leaves or None)
    return sets


class _MembershipIndex:
    """Count the metabolites whose leaves all lie within a given leaf set."""

    def __init__(self, sets: Iterable[LeafSet]) -> None:
        # Indexed by one leaf each (the smallest): a metabolite can only be
        # inside a class if that leaf is.
        self.by_leaf: defaultdict[str, list[LeafSet]] = defaultdict(list)
        for leaves in sets:
            self.by_leaf[min(leaves)].append(leaves)

    def within(self, members: set[str]) -> set[LeafSet]:
        """The metabolites whose leaves all lie within members."""
        if len(members) < len(self.by_leaf):
            keys = (leaf for leaf in members if leaf in self.by_leaf)
        else:
            keys = (leaf for leaf in self.by_leaf if leaf in members)
        return {
            leaves
            for key in keys
            for leaves in self.by_leaf[key]
            if len(leaves) == 1 or leaves <= members
        }

    def count(self, members: set[str]) -> int:
        return len(self.within(members))


def entry_enrichment_values(
    study_sets: list[LeafSet],
    background_sets: set[LeafSet],
    classification: str,
    studyset_ancestors: Iterable[str],
    studyset_roles: Iterable[str],
    class_to_leaf_map: dict,
    roles_to_leaves_map: dict,
) -> dict:
    """Fisher results per class/role, counting metabolites (see module docstring).

    ``study_sets`` must already be part of ``background_sets`` (expanded or
    filtered by the caller). Same result keys as the leaf count, with
    ``n_ss_leaves``/``n_bg_leaves`` holding numbers of metabolites, plus
    ``"counted": "metabolites"``.
    """
    study = set(study_sets)
    n_ss, n_bg = len(study), len(background_sets)
    study_index = _MembershipIndex(study)
    background_index = _MembershipIndex(background_sets)

    targets: list[tuple[str, str, set[str]]] = []
    if classification in ("structural", "full"):
        targets += [
            (iri, "structure", set(class_to_leaf_map.get(iri, [])))
            for iri in studyset_ancestors
        ]
    if classification in ("functional", "full"):
        targets += [
            (iri, "role", set(roles_to_leaves_map.get(iri, [])))
            for iri in studyset_roles
        ]

    results = {}
    for iri, hierarchy, members in targets:
        if not members:
            continue
        n_ss_annotated = study_index.count(members)
        if n_ss_annotated == 0:
            continue
        n_bg_annotated = background_index.count(members)
        odds, p_value = calculate_p_value(n_ss_annotated, n_ss, n_bg_annotated, n_bg)
        if p_value is None:
            continue
        results[iri] = {
            "class": id_to_name(iri),
            "n_ss_annotated": n_ss_annotated,
            "n_ss_leaves": n_ss,
            "n_bg_annotated": n_bg_annotated,
            "n_bg_leaves": n_bg,
            "odds_ratio": odds,
            "p_value": p_value,
            "hierarchy": hierarchy,
            "counted": "metabolites",
        }
    return results


class EntryCounting:
    """The metabolite count for one analysis: built before the leaf steps run.

    ``studyset_entries`` are the study set's entries, each a list of
    normalised IRIs (one ChEBI ID, or the several IDs one structure was
    linked to). ``flat_studyset`` is what the leaf steps (graph, ancestors,
    input report) get: the IDs of the entries that are analysed.
    """

    def __init__(
        self,
        studyset_entries: list[list[str]],
        narrow_background_leaves_json: str,
        class_to_leaf_map: dict,
        all_leaves: set[str],
        expand_background: bool,
    ) -> None:
        self.background, self.n_over_cap = background_entry_sets(
            narrow_background_leaves_json,
            class_to_leaf_map,
            all_leaves,
        )
        sets = study_entry_sets(studyset_entries, class_to_leaf_map, all_leaves)
        self.missing = sorted(
            {s for s in sets if s is not None and s not in self.background},
            key=sorted,
        )
        kept = [
            (ids, s)
            for ids, s in zip(studyset_entries, sets)
            if s is not None and (expand_background or s in self.background)
        ]
        if expand_background:
            self.background |= set(self.missing)
        self.study = [s for _, s in kept]
        self.flat_studyset = list(
            dict.fromkeys(iri for ids, _ in kept for iri in ids),
        )
        self.expand_background = expand_background

    @property
    def missing_leaves(self) -> set[str]:
        """Leaves of the study-set metabolites that weren't in the background."""
        return set().union(*self.missing) if self.missing else set()

    def enrichment(
        self,
        classification,
        studyset_ancestors,
        studyset_roles,
        class_to_leaf_map,
        roles_to_leaves_map,
    ) -> dict:
        return entry_enrichment_values(
            self.study,
            self.background,
            classification,
            studyset_ancestors,
            studyset_roles,
            class_to_leaf_map,
            roles_to_leaves_map,
        )

    def units_under(self, class_to_leaf_map, roles_to_leaves_map):
        """``units_under`` for elim scoring: the metabolites under a class or role.

        elim removes the metabolites under a significant class from its
        ancestors (see chebin.calculations.elim_scoring).
        """
        study_index = _MembershipIndex(set(self.study))
        background_index = _MembershipIndex(self.background)

        def units_under(iri, hierarchy):
            source = roles_to_leaves_map if hierarchy == "role" else class_to_leaf_map
            members = set(source.get(iri, []))
            return study_index.within(members), background_index.within(members)

        return units_under

    def summary(self) -> dict:
        """What the results report about the count (``results["entry_counting"]``)."""
        return {
            "counted": "metabolites",
            "n_study": len(set(self.study)),
            "n_background": len(self.background),
            "n_not_in_background": len(self.missing),
            "expand_background": self.expand_background,
            "n_background_over_cap": self.n_over_cap,
        }
