"""Enrichment script for narrow compounds"""

import csv
import json

# ruff: noqa
import os
import re
import sys
import time
from pathlib import Path

import pandas as pd

from chebin.calculations.data_files import (
    CLASS_TO_LEAF_MAP,
    load_data_files,
    resolve_narrow_background_leaves_json,
)
from chebin.config import data_path
from chebin.calculations.fishers_calculations import (
    calculate_p_value,
    get_ancestors_for_inputs,
    get_n_ss_annotated,
    get_n_ss_annotated_for_roles,
    normalize_id,
    package_results,
    print_enrichment_results,
    score_enrichment,
    write_enrichment_csv,
)
from chebin.calculations.elim_scoring import (
    DEFAULT_SCORING,
    correction_for_scoring,
    default_p_value_threshold,
    leaf_units_under,
)
from chebin.calculations.entry_counting import EntryCounting, check_count_mode
from chebin.calculations.log_utils import describe
from chebin.calculations.input_report import (
    report_inputs,
    study_set_header_lines,
)
from chebin.calculations.pre_fishers_calculations import get_studyset_roles
from chebin.calculations.multiple_test_corrections import (
    DEFAULT_CORRECTION_METHOD,
    apply_correction,
    correction_method_from_flags,
)
from chebin.calculations.predicted_parents import (
    LEAF_EXPANSION_LIMIT,
    STUDY_SET_LEAF_LIMIT,
    exceeds_leaf_limit,
    filter_chebifier_parents,
    over_study_set_limit,
)
from chebin.calculations.smiles_lookup import smiles_list_to_studyset
from chebin.calculations.visualizations_and_pruning import (
    create_graph_with_roles_and_structures,
    high_p_value_branch_pruner,
    id_to_name,
    linear_branch_collapser_pruner_remove_less,
    root_children_pruner,
    zero_degree_pruner,
)

# n_ss_leaves = total number of input classes in the study set (if they are all leaf classes, otherwise count corresponding leaf classes)
# n_ss_annotated = number of the input classes that are descendants of the given class
# n_bg_leaves = total number of leaf classes connected to the narrow set (human entities in this case)
# n_bg_annotated = number of those leaf classes that are descendants of the given class

# For the background, we want to include all classes that are connected to the narrow set (human entities)
# If the CHEBI_Id is a leaf, we include it (and count it as 1 leaf), and all of its ancestors.
# If the CHEBI_Id is not a leaf, we include all of its leaf descendants, and all of its ancestors.


def gather_narrow_leaves(
    compounds_tsv="data/combined_hmdb_wikidata.tsv",
    leaves_csv="data/chebi_leaves.csv",
    class_to_leaf_map="data/chebi_class_to_leaf_map.json",
    output_json="data/narrow_leaves.json",
    chebi_parent_map_json="data/chebi_parent_map.json",
    taxon_label=None,
):
    """Build narrow background leaves from a compounds TSV for a given taxon.

    `compounds_tsv` can be any source (e.g. the combined HMDB+Wikidata file
    for Homo sapiens, or a single-source Wikidata file for another taxon) as
    long as it has a `chebi_id` column. `taxon_label` is purely descriptive
    (recorded in `output_json`) so it's easy to tell which taxon a given
    narrow background was built for.

    Workflow:
    - Read all ChEBI IDs from `compounds_tsv` (supports ';' or '|' separators).
    - For entities with multiple ChEBI IDs, filter to keep only the deepest ones in hierarchy.
    - If an ID is already a leaf (present in `leaves_csv` IRI column), keep it.
    - Otherwise, expand to all leaf descendants using `class_to_leaf_map`,
      unless the entity's IDs together have more than LEAF_EXPANSION_LIMIT leaf
      descendants: then the entity adds no leaves.
    - Save the resulting unique leaf IRIs to `output_json`.
    """

    print(f"Taxon: {taxon_label or '(unspecified)'}")

    print(f"Building narrow leaves cache from {compounds_tsv}...")
    print(f"Using leaf membership from {leaves_csv}")

    # Accept either a ready dict or a JSON path for class->leaf mapping.
    if isinstance(class_to_leaf_map, str):
        with open(class_to_leaf_map, encoding="utf-8") as f:
            class_to_leaf_map = json.load(f)

    # Load once up front: filter_chebifier_parents is called once per multi-ID
    # entity below, and re-reading/re-parsing this file on every call was the
    # dominant cost for taxa with many multi-ID entities.
    with open(chebi_parent_map_json, encoding="utf-8") as f:
        chebi_parent_map = json.load(f)

    # Fast leaf lookup set from the existing removed-leaves CSV.
    leaf_iris = set()
    with open(leaves_csv, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if "IRI" not in (reader.fieldnames or []):
            raise KeyError(f"Expected 'IRI' column in {leaves_csv}")
        for row in reader:
            iri = (row.get("IRI") or "").strip()
            if iri:
                leaf_iris.add(iri)

    # Collect all CHEBI seeds for the taxon and expand non-leaf seeds to descendants.
    narrow_leaves = set()
    seeds_seen = 0
    multi_id_entities = 0
    skipped_classes = set()
    skipped_entities = 0

    def leaves_of(iri):
        if iri in leaf_iris:
            return [iri]
        return class_to_leaf_map.get(iri, [])

    with open(compounds_tsv, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if "chebi_id" not in (reader.fieldnames or []):
            raise KeyError(f"Expected 'chebi_id' column in {compounds_tsv}")

        print(f"Found columns in compounds TSV: {reader.fieldnames}")

        for row in reader:
            raw_chebi = (row.get("chebi_id") or "").strip()
            if not raw_chebi:
                continue

            # Collect all ChEBI IDs for this entity and normalize them.
            tokens = [t.strip() for t in re.split(r"[|;]", raw_chebi) if t.strip()]
            seed_iris = [normalize_id(t) for t in tokens]

            # If multiple ChEBI IDs, filter to keep only the deepest ones in hierarchy.
            # When they are all leaves (a skeleton match: the stereoisomers of a
            # structure without stereochemistry), keep them all.
            if len(seed_iris) > 1 and not all(i in leaf_iris for i in seed_iris):
                seed_iris = filter_chebifier_parents(seed_iris, chebi_parent_map)
                multi_id_entities += 1

            seeds_seen += len(seed_iris)

            # An entity whose classes together have very many leaf descendants
            # is left out, to avoid inflating the background with high-level
            # classes. Counted per entity; the classes are recorded as a set so
            # the summary counts distinct classes rather than occurrences.
            if exceeds_leaf_limit(seed_iris, leaves_of):
                skipped_entities += 1
                skipped_classes.update(seed_iris)
                continue
            for seed_iri in seed_iris:
                narrow_leaves.update(leaves_of(seed_iri))

    print(f"Processed {seeds_seen} ChEBI seed IDs")
    print(
        f"Filtered {multi_id_entities} entities with multiple ChEBI IDs "
        f"to their deepest classes",
    )
    print(
        f"Left out {skipped_entities} entities whose classes together have more "
        f"than {LEAF_EXPANSION_LIMIT} leaf descendants "
        f"({len(skipped_classes)} distinct classes)",
    )

    payload = {
        "taxon_label": taxon_label,
        "compounds_tsv": compounds_tsv,
        "leaves_csv": leaves_csv,
        "n_seeds_processed": seeds_seen,
        "narrow_leaves": sorted(narrow_leaves),
    }

    os.makedirs(os.path.dirname(output_json) or ".", exist_ok=True)
    with open(output_json, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print(f"Saved {len(narrow_leaves)} narrow leaves to {output_json}")
    return narrow_leaves


def get_studyset_leaves_narrow(
    studyset_list,
    human_entities_leaves_json,
    leaves_csv,
    class_to_leaf_map,
    expand_background=True,
    cap_inputs=True,
):
    """Get leaf descendants for the input classes and track leaves outside the narrow background.

    `cap_inputs`: leave out a class with more than STUDY_SET_LEAF_LIMIT leaves
    (see chebin.calculations.predicted_parents); the input report lists it.

    `human_entities_leaves_json` provides the narrow background leaf set.
    `leaves_csv` is used to recognize leaves in the broader CHEBI leaf universe.

    If `expand_background` is False, leaves outside the narrow background are
    excluded from the returned study set entirely (rather than being kept on
    the study side while absent from the background), so every leaf counted
    in the study set is guaranteed to also exist in the background it's
    tested against. `leaves_to_expand_background`/`parents_to_expand_background`
    are still returned in that case, for reporting which leaves were excluded.
    """

    # Normalize study set IDs to full IRIs
    studyset_list = [normalize_id(cls) for cls in studyset_list]
    if isinstance(class_to_leaf_map, str):
        with open(class_to_leaf_map, encoding="utf-8") as f:
            class_to_leaf_map = json.load(f)

    with open(human_entities_leaves_json, encoding="utf-8") as f:
        cached = json.load(f)
    human_leaves = set(cached.get("narrow_leaves", []))

    all_leaves_df = pd.read_csv(leaves_csv)
    all_leaves = set(all_leaves_df["IRI"].values)

    studyset_leaves = set()
    leaves_to_expand_background = set()
    parents_to_expand_background = set()

    for cls in studyset_list:
        print(f"Processing class {cls}...")

        if cls in human_leaves:
            print(f"Class {cls} is already in the narrow background.")
            studyset_leaves.add(cls)
        elif cls in all_leaves:
            print(f"Class {cls} is a leaf in the broader background, adding it.")
            studyset_leaves.add(cls)
            leaves_to_expand_background.add(cls)
        else:
            n_over = (
                over_study_set_limit(cls, class_to_leaf_map) if cap_inputs else None
            )
            if n_over is not None:
                print(
                    f"Excluding class {cls}: it has {n_over} leaves, more than the "
                    f"{STUDY_SET_LEAF_LIMIT} allowed for one study-set input.",
                )
                continue
            leaf_descendants = set(class_to_leaf_map.get(cls, []))
            print(
                f"Class {cls} is not a leaf, adding its {len(leaf_descendants)} leaf descendants.",
            )
            studyset_leaves.update(leaf_descendants)

            for leaf in leaf_descendants:
                if leaf not in human_leaves:
                    print(
                        f"Leaf descendant {leaf} of class {cls} is not in the narrow background; marking for expansion.",
                    )
                    leaves_to_expand_background.add(leaf)
                    parents_to_expand_background.add(cls)

    if not expand_background and leaves_to_expand_background:
        print(
            f"Background expansion disabled: excluding {len(leaves_to_expand_background)} leaves outside the narrow background from the analysis.",
        )
        studyset_leaves -= leaves_to_expand_background

    return (
        list(studyset_leaves),
        leaves_to_expand_background,
        parents_to_expand_background,
    )


def count_narrow_leaves(
    narrow_leaves_json,
    leaves_to_expand_background,
    expand_background=True,
):

    # Count the leaves in the narrow background
    with open(narrow_leaves_json, encoding="utf-8") as f:
        cached = json.load(f)
    narrow_leaves = set(cached.get("narrow_leaves", []))

    # Add leaves outside the narrow background that are a part of the study set (these will be added to the background for enrichment calculations)
    if expand_background and leaves_to_expand_background:
        print(
            f"Adding {len(leaves_to_expand_background)} leaves outside the narrow background to the background set for enrichment calculations.",
        )
        narrow_leaves.update(leaves_to_expand_background)
    elif not expand_background and leaves_to_expand_background:
        print(
            f"Background expansion disabled: keeping {len(leaves_to_expand_background)} study leaves outside narrow background separate.",
        )

    return len(narrow_leaves)


def count_narrow_leaves_for_class(
    class_iri,
    narrow_leaves_json,
    leaf_descendants_map,
    leaves_to_expand_background=None,
    expand_background=True,
):
    """Count how many narrow leaves are associated with the given class_iri."""
    with open(narrow_leaves_json, encoding="utf-8") as f:
        cached = json.load(f)
    narrow_leaves = set(cached.get("narrow_leaves", []))

    # Add leaves outside the narrow background that are part of the study set
    if expand_background and leaves_to_expand_background:
        narrow_leaves.update(leaves_to_expand_background)

    if str(class_iri) not in leaf_descendants_map:
        print(f"⚠️ Class {class_iri} is not found in map file.")
        return 0, 0
    elif (
        len(leaf_descendants_map[str(class_iri)]) == 0
    ):  # Should not happen since then it would be a leaf            print(f"⚠️ Class {class_iri} has no descendants in full ontology.")
        return 0, 0

    # Get string of subclasses from the map
    leaves_structure = leaf_descendants_map[str(class_iri)]

    # Find the ones that are in the narrow background (including expanded leaves)
    narrow_leaves_for_class = set(leaves_structure).intersection(narrow_leaves)

    return narrow_leaves_for_class, len(narrow_leaves_for_class)


def count_narrow_leaves_for_role(
    role_iri,
    narrow_leaves_json,
    roles_to_leaves_map,
    leaves_to_expand_background=None,
    expand_background=True,
):
    """Count how many narrow leaves are associated with the given role_iri."""
    with open(narrow_leaves_json, encoding="utf-8") as f:
        cached = json.load(f)
    narrow_leaves = set(cached.get("narrow_leaves", []))

    # Add leaves outside the narrow background that are part of the study set
    if expand_background and leaves_to_expand_background:
        narrow_leaves.update(leaves_to_expand_background)

    if str(role_iri) not in roles_to_leaves_map:
        print(f"⚠️ Role {role_iri} is not found in roles_to_leaves_map.")
        return 0, 0

    leaves_for_role = roles_to_leaves_map.get(str(role_iri), [])
    if not leaves_for_role:
        print(f"⚠️ Role {role_iri} has no associated leaves.")
        return 0, 0

    narrow_leaves_for_role = set(leaves_for_role).intersection(
        narrow_leaves,
    )  # only count leaves in the expanded narrow background
    return narrow_leaves_for_role, len(narrow_leaves_for_role)


def get_enrichment_values_narrow(
    narrow_leaves_csv,
    classification,
    studyset_leaves,
    studyset_ancestors,
    class_to_leaf_map,
    class_to_all_roles_map,
    roles_to_leaves_map,
    studyset_ancestors_roles,
    leaves_to_expand_background,
    expand_background=True,
):

    # n_bg_leaves and n_ss_leaves will be the same for all classes
    n_bg_leaves = count_narrow_leaves(
        narrow_leaves_csv,
        leaves_to_expand_background,
        expand_background,
    )
    n_ss_leaves = len(studyset_leaves)

    results = {}  # dictionary to hold results

    if classification in ["structural", "full"]:
        # Calculate enrichment for structural ancestors
        for class_to_check in studyset_ancestors:
            # print(f"Calculating enrichment for class {class_to_check}...")

            _, n_bg_annotated = count_narrow_leaves_for_class(
                class_to_check,
                narrow_leaves_csv,
                class_to_leaf_map,
                leaves_to_expand_background,
                expand_background,
            )
            n_ss_annotated = get_n_ss_annotated(
                studyset_leaves,
                class_to_check,
                class_to_leaf_map,
                classification,
                class_to_all_roles_map,
                roles_to_leaves_map,
            )

            odds, p_value = calculate_p_value(
                n_ss_annotated,
                n_ss_leaves,
                n_bg_annotated,
                n_bg_leaves,
            )

            # Skip if calculation failed due to invalid counts
            if p_value is None:
                print(
                    f"Skipping class {id_to_name(class_to_check)} due to invalid contingency table",
                )
                continue

            results[class_to_check] = {
                "class": id_to_name(class_to_check),
                # "class_id": strip_prefix(class_to_check),
                "n_ss_annotated": n_ss_annotated,
                "n_ss_leaves": n_ss_leaves,
                "n_bg_annotated": n_bg_annotated,
                "n_bg_leaves": n_bg_leaves,
                "odds_ratio": odds,
                "p_value": p_value,
                "hierarchy": "structure",
            }

    # Calculate enrichment for role classes
    if classification in ["functional", "full"] and studyset_ancestors_roles:
        print(f"Calculating enrichment for {len(studyset_ancestors_roles)} roles...")
        for role_to_check in studyset_ancestors_roles:
            _, n_bg_annotated = count_narrow_leaves_for_role(
                role_to_check,
                narrow_leaves_csv,
                roles_to_leaves_map,
                leaves_to_expand_background,
                expand_background,
            )
            n_ss_annotated = get_n_ss_annotated_for_roles(
                studyset_leaves,
                role_to_check,
                class_to_all_roles_map,
                roles_to_leaves_map,
            )

            odds, p_value = calculate_p_value(
                n_ss_annotated,
                n_ss_leaves,
                n_bg_annotated,
                n_bg_leaves,
            )

            # Skip if calculation failed due to invalid counts
            if p_value is None:
                print(
                    f"Skipping role {id_to_name(role_to_check)} due to invalid contingency table",
                )
                continue

            results[role_to_check] = {
                "class": id_to_name(role_to_check),
                "n_ss_annotated": n_ss_annotated,
                "n_ss_leaves": n_ss_leaves,
                "n_bg_annotated": n_bg_annotated,
                "n_bg_leaves": n_bg_leaves,
                "odds_ratio": odds,
                "p_value": p_value,
                "hierarchy": "role",
            }

    return results


def narrow_leaf_units_under(
    narrow_leaves_json,
    studyset_leaves,
    class_to_leaf_map,
    roles_to_leaves_map,
    leaves_to_expand_background,
    expand_background=True,
):
    """units_under for elim on a narrow background, counting leaves.

    The background leaves under a class are the narrow (and expanded) leaves,
    as in count_narrow_leaves_for_class / count_narrow_leaves_for_role.
    """
    with open(narrow_leaves_json, encoding="utf-8") as f:
        narrow_leaves = set(json.load(f).get("narrow_leaves", []))
    if expand_background and leaves_to_expand_background:
        narrow_leaves.update(leaves_to_expand_background)
    return leaf_units_under(
        studyset_leaves,
        structure_background=lambda iri: (
            set(class_to_leaf_map.get(iri, [])) & narrow_leaves
        ),
        role_background=lambda iri: (
            set(roles_to_leaves_map.get(iri, [])) & narrow_leaves
        ),
        class_to_leaf_map=class_to_leaf_map,
        roles_to_leaves_map=roles_to_leaves_map,
    )


def _prepare_study_set(
    studyset_list,
    count,
    narrow_background_leaves_json,
    class_to_leaf_map,
    removed_leaves_full_csv,
    expand_background,
):
    """Normalised study set, plus the metabolite count when ``count="entries"``.

    With ``count="entries"`` each element of ``studyset_list`` is one
    metabolite: a ChEBI ID, or a list of the IDs one structure was linked to.
    """
    check_count_mode(count)
    if count == "leaves":
        return [normalize_id(cls) for cls in studyset_list], None
    entries = [
        [normalize_id(i) for i in (e if isinstance(e, (list, tuple, set)) else [e])]
        for e in studyset_list
    ]
    all_leaves = set(pd.read_csv(removed_leaves_full_csv, usecols=["IRI"])["IRI"])
    counting = EntryCounting(
        entries,
        narrow_background_leaves_json,
        class_to_leaf_map,
        all_leaves,
        expand_background,
    )
    return counting.flat_studyset, counting


def run_narrow_background_enrichment_analysis(
    studyset_list,
    bonferroni_correct=False,
    benjamini_hochberg_correct=True,
    root_children_prune=False,
    levels=2,
    linear_branch_prune=False,
    n=2,
    high_p_value_prune=False,
    p_value_threshold=None,
    zero_degree_prune=False,
    classification="structural",
    narrow_background_leaves_json=None,
    expand_background=True,
    print_results=False,
    csv_output_path=None,
    count="leaves",
    scoring=DEFAULT_SCORING,
):
    """
    Run enrichment analysis restricted to a narrow (e.g. species-specific) background.

    Like run_enrichment_analysis, but tests the study set against a restricted
    background population instead of the whole ChEBI ontology -- see the
    Background section of the README for the available narrow backgrounds.

    Args:
        studyset_list: List of ChEBI class IDs (IRIs) to analyse.
        bonferroni_correct: Apply Bonferroni correction to p-values (bool, the standard is False).
        benjamini_hochberg_correct: Apply Benjamini-Hochberg FDR correction to p-values (bool, the standard is True).
        root_children_prune: Apply root children pruning before enrichment (bool).
        levels: Number of levels to prune from root (int, default 2). Only used if root_children_prune is True.
        linear_branch_prune: Apply linear branch pruning before enrichment (bool).
        n: Keep every n-th node in linear branches (int, default 2). Only used if linear_branch_prune is True.
        high_p_value_prune: Apply high p-value pruning after enrichment (bool).
        p_value_threshold: Threshold for high p-value pruning (float; default 0.05,
            or 0.01 with elim scoring). Only used if high_p_value_prune is True.
        zero_degree_prune: Apply zero-degree pruning after enrichment, removing nodes with no connections (bool).
        classification: Classification type for enrichment analysis ("structural", "functional", or "full").
        narrow_background_leaves_json: Path to a narrow-background leaves JSON file
            (e.g. data/human_entities_leaves.json, data/arabidopsis_thaliana_leaves.json,
            or data/recon3d_leaves.json). Defaults to the broad Homo sapiens background
            (human_entities_leaves.json) in the configured data folder.
        expand_background: If True (default), study-set leaves that fall outside the
            narrow background are added to the background too, so every input compound
            still gets tested. If False, they are excluded from the study set instead.
        print_results: Print a results table to stdout before returning (bool, default False).
        csv_output_path: If given, write the enrichment results to this CSV path (default None).
        count: "leaves" (default) or "entries" (count metabolites; only with your
            own background, see chebin.calculations.entry_counting). With
            "entries", each element of studyset_list is one metabolite: a ChEBI
            ID, or a list of the IDs one structure was linked to.
        scoring: "classic" (default) or "elim" (topology-aware, see
            chebin.calculations.elim_scoring); elim removes leaves, or
            metabolites when counting metabolites.

    Returns:
        tuple: (results_dict, pruned_graph, leaves_to_expand_background, parents_to_expand_background)
            where results_dict contains the same keys as run_enrichment_analysis, and
            leaves_to_expand_background/parents_to_expand_background list the study-set
            leaves/classes that fell outside the narrow background.
    """
    narrow_background_leaves_json = resolve_narrow_background_leaves_json(
        narrow_background_leaves_json,
    )
    p_value_threshold = default_p_value_threshold(scoring, p_value_threshold)

    pruning_before_enrichment = root_children_prune or linear_branch_prune

    # Files
    (
        class_to_leaf_map,
        class_to_all_roles_map,
        roles_to_leaves_map,
        removed_leaves_full_csv,
        leaf_to_ancestors_map_file,
        parent_map_file,
    ) = load_data_files()
    # get_studyset_leaves_narrow re-reads this one itself, so it needs the path
    # rather than the loaded map.
    class_to_leaf_map_file = data_path(CLASS_TO_LEAF_MAP)
    with open(narrow_background_leaves_json) as f:
        json.load(f)

    # Normalize study set IDs to full IRIs
    studyset_list, entry_counting = _prepare_study_set(
        studyset_list,
        count,
        narrow_background_leaves_json,
        class_to_leaf_map,
        removed_leaves_full_csv,
        expand_background,
    )

    studyset_leaves, leaves_to_expand_background, parents_to_expand_background = (
        get_studyset_leaves_narrow(
            studyset_list,
            narrow_background_leaves_json,
            removed_leaves_full_csv,
            class_to_leaf_map_file,
            # Counting metabolites decides per metabolite (entry_counting).
            expand_background or entry_counting is not None,
            # A metabolite counts once however many leaves it has, so the
            # study-set leaf cap is only for counting leaves.
            cap_inputs=entry_counting is None,
        )
    )
    # print(f"Study set leaves: {studyset_leaves}")

    studyset_ancestors_all = get_ancestors_for_inputs(
        studyset_leaves,
        leaf_to_ancestors_map_file,
    )

    # print(f"Study set ancestors: {studyset_ancestors_all}")
    print(f"Number of study set ancestors: {len(studyset_ancestors_all)}")

    if classification in ["functional", "full"]:
        # Test every role at least one study-set leaf has (see get_studyset_roles).
        studyset_ancestors_roles = get_studyset_roles(
            studyset_leaves,
            roles_to_leaves_map,
        )
        print(f"Number of roles to test: {len(studyset_ancestors_roles)}")
    else:
        studyset_ancestors_roles = set()

    G = create_graph_with_roles_and_structures(
        studyset_leaves,
        studyset_ancestors_all,
        studyset_ancestors_roles,
        parent_map_file,
        class_to_all_roles_map,
        classification,
    )

    pruned_G = G.copy()

    all_removed_nodes = set()

    if pruning_before_enrichment:
        if root_children_prune:
            print(f"studyset_leaves: {describe(studyset_leaves)}")
            print(f"Root children pruner activated, pruning {levels} levels from root")
            time_start_total = time.time()
            pruned_G, removed_nodes, _execution_count = root_children_pruner(
                pruned_G,
                levels,
                allow_re_execution=False,
                execution_count=0,
            )
            time_end_total = time.time()
            print(
                f"Total time for root children pruning: {time_end_total - time_start_total} seconds",
            )
            # print(f"Removed nodes by root children pruner: {removed_nodes}")
            all_removed_nodes.update(removed_nodes)

        if linear_branch_prune:
            print(
                f"Linear branch pruner activated, keeping only every {n}-th node in linear branches",
            )

            pruned_G, removed_nodes = linear_branch_collapser_pruner_remove_less(
                pruned_G,
                n,
            )
            # print(f"Removed nodes by linear branch pruner: {removed_nodes}")
            all_removed_nodes.update(removed_nodes)

    # Root-children and linear-branch pruning only change the displayed
    # graph; every class reachable from the study set is still tested.
    studyset_ancestors = studyset_ancestors_all

    if entry_counting is not None:
        enrichment_results = entry_counting.enrichment(
            classification,
            studyset_ancestors,
            studyset_ancestors_roles,
            class_to_leaf_map,
            roles_to_leaves_map,
        )
        # Report the metabolites (as their leaves) that weren't in the background.
        leaves_to_expand_background = entry_counting.missing_leaves
        parents_to_expand_background = set()
    else:
        enrichment_results = get_enrichment_values_narrow(
            narrow_leaves_csv=narrow_background_leaves_json,
            classification=classification,
            studyset_leaves=studyset_leaves,
            studyset_ancestors=studyset_ancestors,
            class_to_leaf_map=class_to_leaf_map,
            class_to_all_roles_map=class_to_all_roles_map,
            roles_to_leaves_map=roles_to_leaves_map,
            studyset_ancestors_roles=studyset_ancestors_roles,
            leaves_to_expand_background=leaves_to_expand_background,
            expand_background=expand_background,
        )

    if scoring == "elim":
        units_under = (
            entry_counting.units_under(class_to_leaf_map, roles_to_leaves_map)
            if entry_counting is not None
            else narrow_leaf_units_under(
                narrow_background_leaves_json,
                studyset_leaves,
                class_to_leaf_map,
                roles_to_leaves_map,
                leaves_to_expand_background,
                expand_background,
            )
        )
        enrichment_results = score_enrichment(
            enrichment_results,
            scoring,
            parent_map_file,
            units_under,
        )

    # print("Enrichment results:")
    # print_enrichment_results(enrichment_results)

    # Corrected once, over every tested class, before any p-value pruning.
    correction_method = correction_for_scoring(
        scoring,
        correction_method_from_flags(bonferroni_correct, benjamini_hochberg_correct),
    )
    print(f"Applying p-value correction: {correction_method}")
    enrichment_results, correction_summary = apply_correction(
        enrichment_results,
        correction_method,
    )

    if high_p_value_prune:  # Uses corrected p-values if correction was applied
        print(
            f"High p-value pruner activated, pruning nodes with p-value above {p_value_threshold}",
        )

        time_start_total = time.time()
        pruned_G, removed_nodes = high_p_value_branch_pruner(
            pruned_G,
            enrichment_results,
            p_value_threshold,
        )
        time_end_total = time.time()
        print(
            f"Total time for high p-value pruning: {time_end_total - time_start_total} seconds",
        )
        # print(f"Removed nodes by high p-value pruner: {removed_nodes}")
        print(f"Number of pruned nodes: {len(removed_nodes)}")

        # update all_removed_nodes
        all_removed_nodes.update(removed_nodes)

        # print("Final enrichment results after high p-value pruning:")
        # print_enrichment_results(enrichment_results)

    if zero_degree_prune:
        print("Applying zero-degree pruner to remove nodes with zero degree...")

        time_start_total = time.time()
        pruned_G, removed_nodes = zero_degree_pruner(pruned_G)
        time_end_total = time.time()
        print(
            f"Total time for zero-degree pruning: {time_end_total - time_start_total} seconds",
        )
        # print(f"Removed nodes by zero-degree pruner: {removed_nodes}")
        print(f"Number of pruned nodes: {len(removed_nodes)}")

        # update all_removed_nodes
        all_removed_nodes.update(removed_nodes)

        # print("Final enrichment results after zero-degree pruning:")
        # print_enrichment_results(enrichment_results)

    # print("Final enrichment results:")
    # print_enrichment_results(enrichment_results)

    print(f"Number of removed nodes in total: {len(all_removed_nodes)}")
    results = package_results(
        studyset_leaves,
        enrichment_results,
        all_removed_nodes,
        pruned_G,
        correction_summary,
        input_report=report_inputs(
            studyset_list,
            studyset_leaves,
            class_to_leaf_map,
            roles_to_leaves_map,
            removed_leaves_full_csv,
            count=count,
        ),
    )
    if entry_counting is not None:
        results["entry_counting"] = entry_counting.summary()
    if print_results:
        print_enrichment_results(results["enrichment_results"])
    if csv_output_path:
        write_enrichment_csv(
            results["all_tested_results"],
            csv_output_path,
            study_set_header_lines(results),
        )
    return results, pruned_G, leaves_to_expand_background, parents_to_expand_background


def run_narrow_background_enrichment_analysis_from_smiles(
    smiles_list: list,
    use_parents: bool = False,
    **kwargs,
) -> tuple:
    """Run run_narrow_background_enrichment_analysis on SMILES strings.

    Each SMILES is resolved to ChEBI ID(s) via chebin.calculations.smiles_lookup
    before delegating to run_narrow_background_enrichment_analysis; see that
    function for the remaining arguments (passed through as **kwargs) and return
    value.

    Args:
        smiles_list: List of SMILES strings to analyse.
        use_parents: If a SMILES can't be resolved to a direct ChEBI ID, fall back
            to a remote classification call and use its direct parent ChEBI IDs.

    Returns:
        tuple: (results_dict, pruned_graph, leaves_to_expand_background,
            parents_to_expand_background, smiles_diagnostics) where
            smiles_diagnostics is {"unresolved_smiles": [...], "ambiguous_matches": [...],
            "invalid_structures": [...]}.
    """
    (
        studyset_list,
        unresolved_smiles,
        ambiguous_matches,
        invalid_structures,
    ) = smiles_list_to_studyset(
        smiles_list,
        use_parents=use_parents,
        group=kwargs.get("count") == "entries",
    )
    (
        results,
        pruned_G,
        leaves_to_expand_background,
        parents_to_expand_background,
    ) = run_narrow_background_enrichment_analysis(studyset_list, **kwargs)
    return (
        results,
        pruned_G,
        leaves_to_expand_background,
        parents_to_expand_background,
        {
            "unresolved_smiles": unresolved_smiles,
            "ambiguous_matches": ambiguous_matches,
            "invalid_structures": invalid_structures,
        },
    )


def run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
    studyset_list,
    levels=2,  # for root children pruner
    n=0,  # for linear branch pruner (0 = remove all intermediate nodes)
    p_value_threshold=None,
    correction_method=DEFAULT_CORRECTION_METHOD,
    classification="structural",
    narrow_background_leaves_json=None,
    expand_background=True,
    print_results=False,
    csv_output_path=None,
    count="leaves",
    scoring=DEFAULT_SCORING,
):
    """
    Run enrichment analysis with a narrow background and the Plain Enrichment Pruning Strategy.

    Combines narrow background restriction (species/domain-specific) with the
    fixed pruning strategy applied by run_enrichment_analysis_plain_enrich_pruning_strategy.

    Args:
        studyset_list: List of ChEBI class IDs (IRIs) to analyse.
        levels: Number of levels to prune from root (int, default 2). Only used for Root Children Pruner.
        n: Keep every n-th node in linear branches (int, default 0). Only used for Linear Branch Collapser Pruner.
        p_value_threshold: Threshold for high p-value pruning (float; default 0.05,
            or 0.01 with elim scoring). Only used for High P-Value Branch Pruner.
        correction_method: "benjamini_hochberg" (default), "bonferroni" or "none".
            Applied once, separately to structure and role classes, before pruning.
            Ignored with elim scoring, whose p-values are not corrected.
        classification: Classification type for enrichment analysis ("structural", "functional", or "full").
        narrow_background_leaves_json: Path to a narrow-background leaves JSON file
            (e.g. data/human_entities_leaves.json, data/arabidopsis_thaliana_leaves.json,
            or data/recon3d_leaves.json). Defaults to the broad Homo sapiens background
            (human_entities_leaves.json) in the configured data folder.
        expand_background: If True (default), study-set leaves that fall outside the
            narrow background are added to the background too, so every input compound
            still gets tested. If False, they are excluded from the study set instead.
        print_results: Print a results table to stdout before returning (bool, default False).
        csv_output_path: If given, write the enrichment results to this CSV path (default None).
        count: "leaves" (default) or "entries" (count metabolites; only with your
            own background, see chebin.calculations.entry_counting). With
            "entries", each element of studyset_list is one metabolite: a ChEBI
            ID, or a list of the IDs one structure was linked to.
        scoring: "classic" (default) or "elim" (topology-aware, see
            chebin.calculations.elim_scoring); elim removes leaves, or
            metabolites when counting metabolites.

    Returns:
        tuple: (results_dict, graph, leaves_to_expand_background, parents_to_expand_background)
            where results_dict contains "study_set", "removed_nodes", and
            "enrichment_results" keys, and leaves_to_expand_background/
            parents_to_expand_background list the study-set leaves/classes that fell
            outside the narrow background.
    """
    narrow_background_leaves_json = resolve_narrow_background_leaves_json(
        narrow_background_leaves_json,
    )
    p_value_threshold = default_p_value_threshold(scoring, p_value_threshold)

    # Files
    (
        class_to_leaf_map,
        class_to_all_roles_map,
        roles_to_leaves_map,
        removed_leaves_full_csv,
        leaf_to_ancestors_map_file,
        parent_map_file,
    ) = load_data_files()
    # get_studyset_leaves_narrow re-reads this one itself, so it needs the path
    # rather than the loaded map.
    class_to_leaf_map_file = data_path(CLASS_TO_LEAF_MAP)

    studyset_list, entry_counting = _prepare_study_set(
        studyset_list,
        count,
        narrow_background_leaves_json,
        class_to_leaf_map,
        removed_leaves_full_csv,
        expand_background,
    )

    # Narrow background: resolve leaves and track any that fall outside the human background
    studyset_leaves, leaves_to_expand_background, parents_to_expand_background = (
        get_studyset_leaves_narrow(
            studyset_list,
            narrow_background_leaves_json,
            removed_leaves_full_csv,
            class_to_leaf_map_file,
            # Counting metabolites decides per metabolite (entry_counting).
            expand_background or entry_counting is not None,
            # A metabolite counts once however many leaves it has, so the
            # study-set leaf cap is only for counting leaves.
            cap_inputs=entry_counting is None,
        )
    )
    print(f"Study set leaves: {describe(studyset_leaves)}")

    studyset_ancestors = get_ancestors_for_inputs(
        studyset_leaves,
        leaf_to_ancestors_map_file,
    )
    print(f"Number of study set ancestors: {len(studyset_ancestors)}")

    all_removed_nodes = set()

    if classification in ["functional", "full"]:
        # Test every role at least one study-set leaf has (see get_studyset_roles).
        studyset_ancestors_roles = get_studyset_roles(
            studyset_leaves,
            roles_to_leaves_map,
        )
        print(f"Number of roles to test: {len(studyset_ancestors_roles)}")
    else:
        studyset_ancestors_roles = set()

    # Enrichment is calculated up front (before graph construction),
    # using the fixed leaves_to_expand_background from leaf resolution above.
    # This set does not change across loop iterations.
    if entry_counting is not None:
        enrichment_results = entry_counting.enrichment(
            classification,
            studyset_ancestors,
            studyset_ancestors_roles,
            class_to_leaf_map,
            roles_to_leaves_map,
        )
        # Report the metabolites (as their leaves) that weren't in the background.
        leaves_to_expand_background = entry_counting.missing_leaves
        parents_to_expand_background = set()
    else:
        enrichment_results = get_enrichment_values_narrow(
            narrow_leaves_csv=narrow_background_leaves_json,
            classification=classification,
            studyset_leaves=studyset_leaves,
            studyset_ancestors=studyset_ancestors,
            class_to_leaf_map=class_to_leaf_map,
            class_to_all_roles_map=class_to_all_roles_map,
            roles_to_leaves_map=roles_to_leaves_map,
            studyset_ancestors_roles=studyset_ancestors_roles,
            leaves_to_expand_background=leaves_to_expand_background,
            expand_background=expand_background,
        )

    if scoring == "elim":
        units_under = (
            entry_counting.units_under(class_to_leaf_map, roles_to_leaves_map)
            if entry_counting is not None
            else narrow_leaf_units_under(
                narrow_background_leaves_json,
                studyset_leaves,
                class_to_leaf_map,
                roles_to_leaves_map,
                leaves_to_expand_background,
                expand_background,
            )
        )
        enrichment_results = score_enrichment(
            enrichment_results,
            scoring,
            parent_map_file,
            units_under,
        )

    # print("Enrichment results:")
    # print_enrichment_results(enrichment_results)

    # Corrected once, over every tested class, before any pruning. The loop
    # below only hides nodes; it never recomputes the correction.
    enrichment_results, correction_summary = apply_correction(
        enrichment_results,
        correction_for_scoring(scoring, correction_method),
    )
    # print("Enrichment results after Benjamini-Hochberg correction:")
    # print_enrichment_results(enrichment_results)

    G = create_graph_with_roles_and_structures(
        studyset_leaves,
        studyset_ancestors,
        studyset_ancestors_roles,
        parent_map_file,
        class_to_all_roles_map,
        classification,
    )

    ## Pre-loop phase ##
    print("Starting pre-loop pruning phase.")

    G, removed_nodes = high_p_value_branch_pruner(
        G,
        enrichment_results,
        p_value_threshold,
    )
    all_removed_nodes.update(removed_nodes)
    print(f"Removed nodes by high p-value pruner: {describe(removed_nodes)}")

    G, removed_nodes = linear_branch_collapser_pruner_remove_less(G, n)
    all_removed_nodes.update(removed_nodes)
    print(f"Removed nodes by linear branch pruner: {describe(removed_nodes)}")

    G, removed_nodes, _execution_count = root_children_pruner(
        G,
        levels,
        allow_re_execution=False,
        execution_count=0,
    )
    all_removed_nodes.update(removed_nodes)
    print(f"Removed nodes by root children pruner: {describe(removed_nodes)}")

    ## Loop phase ##
    print("Starting loop pruning phase.")
    size_before = G.number_of_nodes()
    size_after = size_before
    first_iteration = True
    iteration = 0

    while size_after < size_before or first_iteration:
        size_before = size_after
        iteration += 1
        print(f"Loop iteration {iteration}")

        # Keep the fixed corrected p-values of the surviving nodes.
        # leaves_to_expand_background remains fixed — it reflects the original
        # study set composition and should not shrink as nodes are pruned.
        current_enrichment = {
            cls: vals
            for cls, vals in enrichment_results.items()
            if cls not in all_removed_nodes and G.has_node(cls)
        }

        G, removed_nodes = high_p_value_branch_pruner(
            G,
            current_enrichment,
            p_value_threshold,
        )
        all_removed_nodes.update(removed_nodes)
        print(f"Removed nodes by high p-value pruner: {describe(removed_nodes)}")

        G, removed_nodes = linear_branch_collapser_pruner_remove_less(G, n)
        all_removed_nodes.update(removed_nodes)
        print(f"Removed nodes by linear branch pruner: {describe(removed_nodes)}")

        G, removed_nodes = zero_degree_pruner(G)
        all_removed_nodes.update(removed_nodes)
        print(f"Removed nodes by zero-degree pruner: {describe(removed_nodes)}")

        size_after = G.number_of_nodes()
        first_iteration = False

    ## No final phase pruners ##

    print(f"Number of removed nodes in total: {len(all_removed_nodes)}")
    results = package_results(
        studyset_leaves,
        enrichment_results,
        all_removed_nodes,
        G,
        correction_summary,
        input_report=report_inputs(
            studyset_list,
            studyset_leaves,
            class_to_leaf_map,
            roles_to_leaves_map,
            removed_leaves_full_csv,
            count=count,
        ),
    )
    if entry_counting is not None:
        results["entry_counting"] = entry_counting.summary()
    if print_results:
        print_enrichment_results(results["enrichment_results"])
    if csv_output_path:
        write_enrichment_csv(
            results["all_tested_results"],
            csv_output_path,
            study_set_header_lines(results),
        )

    return results, G, leaves_to_expand_background, parents_to_expand_background


def run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy_from_smiles(
    smiles_list: list,
    use_parents: bool = False,
    **kwargs,
) -> tuple:
    """Run run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy on SMILES.

    Each SMILES is resolved to ChEBI ID(s) via chebin.calculations.smiles_lookup
    before delegating to
    run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy; see
    that function for the remaining arguments (passed through as **kwargs) and
    return value.

    Args:
        smiles_list: List of SMILES strings to analyse.
        use_parents: If a SMILES can't be resolved to a direct ChEBI ID, fall back
            to a remote classification call and use its direct parent ChEBI IDs.

    Returns:
        tuple: (results_dict, graph, leaves_to_expand_background,
            parents_to_expand_background, smiles_diagnostics) where
            smiles_diagnostics is {"unresolved_smiles": [...], "ambiguous_matches": [...],
            "invalid_structures": [...]}.
    """
    (
        studyset_list,
        unresolved_smiles,
        ambiguous_matches,
        invalid_structures,
    ) = smiles_list_to_studyset(
        smiles_list,
        use_parents=use_parents,
        group=kwargs.get("count") == "entries",
    )
    (
        results,
        G,
        leaves_to_expand_background,
        parents_to_expand_background,
    ) = run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
        studyset_list,
        **kwargs,
    )
    return (
        results,
        G,
        leaves_to_expand_background,
        parents_to_expand_background,
        {
            "unresolved_smiles": unresolved_smiles,
            "ambiguous_matches": ambiguous_matches,
            "invalid_structures": invalid_structures,
        },
    )


if __name__ == "__main__":
    task = "gather_leaves"  # "gather_leaves" or "get_studyset_leaves"

    # ---- Choose which narrow background to (re)build ----
    TAXON_LABEL = "homo_sapiens"  # "homo_sapiens" or "arabidopsis_thaliana"

    # Each taxon's compounds_tsv comes from a different upstream pipeline:
    # homo_sapiens combines HMDB + the LOTUS explorer export (combine_human_datasets.py),
    # while other taxa use the LOTUS explorer export directly (find_missing_chebis.py,
    # "lotus_at" preset) since it's already filtered to a single taxon.
    NARROW_BACKGROUND_CONFIGS = {
        "homo_sapiens": {
            "compounds_tsv": "data/combined_hmdb_wikidata.tsv",
            "output_json": "data/human_entities_leaves.json",
        },
        "arabidopsis_thaliana": {
            "compounds_tsv": "data/intermediate_files/lotus_arabidopsis_thaliana_with_chebi_ids_updatedchebis.tsv",
            "output_json": "data/arabidopsis_thaliana_leaves.json",
        },
    }

    compounds_tsv = NARROW_BACKGROUND_CONFIGS[TAXON_LABEL]["compounds_tsv"]
    leaves_json = NARROW_BACKGROUND_CONFIGS[TAXON_LABEL]["output_json"]
    leaves_csv = "data/removed_leaf_classes_with_smiles.csv"
    class_to_leaf_map = "data/class_to_leaf_descendants_map.json"

    chebi_parent_map_json = "data/chebi_parent_map.json"

    if task == "gather_leaves":
        print(f"Gathering narrow background leaves for taxon: {TAXON_LABEL}")
        gather_narrow_leaves(
            compounds_tsv,
            leaves_csv,
            class_to_leaf_map,
            leaves_json,
            chebi_parent_map_json,
            taxon_label=TAXON_LABEL,
        )

    elif task == "get_studyset_leaves":
        studyset_list = [
            "CHEBI:15377",  # water
            "CHEBI:16113",  # cholesterol
            "CHEBI:17234",  # glucose
            "CHEBI:33917",  # aldohexose
        ]
        studyset_leaves, leaves_to_expand, parents_to_expand = (
            get_studyset_leaves_narrow(
                studyset_list,
                human_entities_leaves_json=leaves_json,
                leaves_csv=leaves_csv,
                class_to_leaf_map=class_to_leaf_map,
            )
        )
        print(f"Study set leaves: {describe(studyset_leaves)}")
        print(f"Leaves to expand background: {describe(leaves_to_expand)}")
        print(f"Parents to expand background: {describe(parents_to_expand)}")
    else:
        print(f"Unknown task: {task}")
