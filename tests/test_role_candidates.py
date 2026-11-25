"""Which role classes get tested.

A role is tested only when at least one study-set leaf has it, the same rule
as for structure classes (only ancestors of study-set leaves are tested).
Roles are expanded *up* the role hierarchy: a compound with role R also has
every more general role, never the more specific ones below R.
"""

import contextlib
import io
import json
import os

import pytest

from chebin.calculations.pre_fishers_calculations import get_studyset_roles
from chebin.calculations.prepare_role_calculations import (
    create_class_to_all_roles_map,
)
from chebin.config import data_path


class TestGetStudysetRoles:
    def test_only_roles_with_a_studyset_leaf(self):
        roles_to_leaves = {
            "role": ["a", "b", "c"],
            "inhibitor": ["a", "b"],
            "enzyme inhibitor": ["b"],
            "solvent": ["c"],
        }
        assert get_studyset_roles(["a"], roles_to_leaves) == {"role", "inhibitor"}
        assert get_studyset_roles({"b", "x"}, roles_to_leaves) == {
            "role",
            "inhibitor",
            "enzyme inhibitor",
        }

    def test_empty_study_set(self):
        assert get_studyset_roles([], {"role": ["a"]}) == set()


class TestClassToAllRolesMapDirection:
    """parent_map points child -> parent, for roles as for structures."""

    def test_roles_expand_to_ancestors_not_descendants(self, tmp_path):
        roles_map = {"compound": ["inhibitor"]}
        parent_map = {
            "compound": ["compound class"],
            "compound class": [],
            "enzyme inhibitor": ["inhibitor"],  # more specific role
            "inhibitor": ["biological role"],  # more general role above it
            "biological role": ["role"],
            "role": [],
        }
        roles_file = tmp_path / "roles.json"
        parents_file = tmp_path / "parents.json"
        out_file = tmp_path / "out.json"
        roles_file.write_text(json.dumps(roles_map))
        parents_file.write_text(json.dumps(parent_map))

        with contextlib.redirect_stdout(io.StringIO()):
            create_class_to_all_roles_map(
                str(roles_file),
                str(parents_file),
                str(out_file),
            )
        result = json.loads(out_file.read_text())

        assert set(result["compound"]) == {"inhibitor", "biological role", "role"}
        assert "enzyme inhibitor" not in result["compound"]


# --------------------------------------------------------------------------
# Real data: every tested role has at least one study-set leaf.
# --------------------------------------------------------------------------

needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated ChEBI data folder",
)
needs_human_background = pytest.mark.skipif(
    not os.path.exists(data_path("human_entities_leaves.json")),
    reason="needs the human background data file",
)

# Caffeine picked up 184 roles it doesn't have under the old candidate rule.
STUDY_SET = ["CHEBI:27732", "CHEBI:15422", "CHEBI:16449", "CHEBI:4167"]
WEIGHTS = {cid: float(i + 1) for i, cid in enumerate(STUDY_SET)}


def _quiet(func, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args, **kwargs)


def _assert_roles_have_studyset_leaves(results):
    roles = {
        name: vals
        for name, vals in results["all_tested_results"].items()
        if vals["hierarchy"] == "role"
    }
    assert roles
    for name, vals in roles.items():
        assert vals["n_ss_annotated"] >= 1, name
    assert results["correction"]["n_tests"]["role"] == len(roles)


def _assert_role_ancestors_tested(results):
    with open(data_path("chebi_parent_map.json")) as f:
        parent_map = json.load(f)
    with open(data_path("roles_to_leaves_map.json")) as f:
        role_ids = set(json.load(f))
    tested = {
        name
        for name, vals in results["all_tested_results"].items()
        if vals["hierarchy"] == "role"
    }
    for role in tested:
        for parent in parent_map.get(role, []):
            if parent in role_ids:
                assert parent in tested, (role, parent)


@needs_data
class TestTestedRoles:
    def test_fisher(self):
        from chebin.calculations.fishers_calculations import run_enrichment_analysis

        results, _ = _quiet(run_enrichment_analysis, STUDY_SET, classification="full")
        _assert_roles_have_studyset_leaves(results)
        _assert_role_ancestors_tested(results)

    def test_weighted(self):
        from chebin.calculations.weighted_calculations import (
            run_weighted_enrichment_analysis,
        )

        results, _ = _quiet(
            run_weighted_enrichment_analysis,
            WEIGHTS,
            classification="full",
        )
        _assert_roles_have_studyset_leaves(results)

    @needs_human_background
    def test_narrow(self):
        from chebin.preparing_data.wikidata.narrow_background_fishers import (
            run_narrow_background_enrichment_analysis,
        )

        results = _quiet(
            run_narrow_background_enrichment_analysis,
            STUDY_SET,
            classification="full",
            narrow_background_leaves_json="human",
        )[0]
        _assert_roles_have_studyset_leaves(results)

    @needs_human_background
    def test_weighted_narrow(self):
        from chebin.calculations.weighted_calculations import (
            run_weighted_narrow_background_enrichment_analysis,
        )

        results = _quiet(
            run_weighted_narrow_background_enrichment_analysis,
            WEIGHTS,
            classification="full",
            narrow_background_leaves_json="human",
        )[0]
        _assert_roles_have_studyset_leaves(results)
