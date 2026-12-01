"""Tests for correcting p-values once, per hierarchy, before pruning.

The unit tests here need no data folder. The tests marked with ``needs_data`` run
the real analysis functions and are skipped when the generated ChEBI data is not
available (as in CI).
"""

import contextlib
import csv
import io
import os

import networkx as nx
import pytest

from chebin.calculations.fishers_calculations import (
    CSV_COLUMNS,
    ELIM_CSV_COLUMNS,
    package_results,
    write_enrichment_csv,
)
from chebin.calculations.multiple_test_corrections import (
    apply_correction,
    correction_method_from_flags,
)
from chebin.config import data_path

IRI = "http://purl.obolibrary.org/obo/CHEBI_"


def _results(structure_ps, role_ps):
    results = {}
    for i, p in enumerate(structure_ps):
        results[f"{IRI}{100 + i}"] = {
            "class": f"s{i}",
            "p_value": p,
            "hierarchy": "structure",
        }
    for i, p in enumerate(role_ps):
        results[f"{IRI}{900 + i}"] = {
            "class": f"r{i}",
            "p_value": p,
            "hierarchy": "role",
        }
    return results


# --------------------------------------------------------------------------
# apply_correction
# --------------------------------------------------------------------------


class TestApplyCorrection:
    def test_bh_is_per_hierarchy(self):
        """Each hierarchy is corrected with its own number of tests."""
        results, summary = apply_correction(
            _results([0.01, 0.02], [0.01, 0.02, 0.5, 0.9]),
            "benjamini_hochberg",
        )
        assert summary == {
            "method": "benjamini_hochberg",
            "n_tests": {"structure": 2, "role": 4},
        }
        structure = [v for v in results.values() if v["hierarchy"] == "structure"]
        role = [v for v in results.values() if v["hierarchy"] == "role"]
        # structure: m = 2 -> 0.01*2/1 = 0.02, 0.02*2/2 = 0.02
        assert [v["p_value_corrected"] for v in structure] == pytest.approx(
            [0.02, 0.02],
        )
        # role: m = 4 -> 0.01*4/1 = 0.04, 0.02*4/2 = 0.04
        assert [v["p_value_corrected"] for v in role][:2] == pytest.approx(
            [0.04, 0.04],
        )
        assert all(v["n_tests"] == 2 for v in structure)
        assert all(v["n_tests"] == 4 for v in role)

    def test_structure_unaffected_by_roles(self):
        """A structure class's corrected p-value doesn't depend on the roles."""
        alone, _ = apply_correction(_results([0.01, 0.03, 0.2], []))
        with_roles, _ = apply_correction(
            _results([0.01, 0.03, 0.2], [0.001] * 50 + [0.9] * 50),
        )
        for cls, vals in alone.items():
            assert with_roles[cls]["p_value_corrected"] == pytest.approx(
                vals["p_value_corrected"],
            )

    def test_bonferroni_per_hierarchy_and_capped(self):
        results, summary = apply_correction(
            _results([0.01, 0.6], [0.01, 0.02, 0.03]),
            "bonferroni",
        )
        assert summary["n_tests"] == {"structure": 2, "role": 3}
        corrected = {v["class"]: v["p_value_corrected"] for v in results.values()}
        assert corrected["s0"] == pytest.approx(0.02)
        assert corrected["s1"] == pytest.approx(1.0)  # 0.6 * 2 capped at 1
        assert corrected["r0"] == pytest.approx(0.03)

    def test_none_leaves_raw_p_values(self):
        results, summary = apply_correction(_results([0.01], [0.02]), "none")
        assert summary == {"method": "none", "n_tests": {"structure": 1, "role": 1}}
        for vals in results.values():
            assert "p_value_corrected" not in vals
            assert vals["correction_method"] == "none"

    def test_missing_hierarchy_counts_as_structure(self):
        results = {f"{IRI}1": {"class": "a", "p_value": 0.01}}
        _, summary = apply_correction(results)
        assert summary["n_tests"] == {"structure": 1}

    def test_none_p_values_are_not_counted(self):
        results = _results([0.01, None], [])
        results, summary = apply_correction(results)
        assert summary["n_tests"] == {"structure": 1}
        assert results[f"{IRI}101"]["p_value_corrected"] is None

    def test_unknown_method_raises(self):
        with pytest.raises(ValueError):
            apply_correction(_results([0.01], []), "holm")


class TestCorrectionMethodFromFlags:
    @pytest.mark.parametrize(
        ("bonferroni", "bh", "expected"),
        [
            (False, True, "benjamini_hochberg"),
            (True, False, "bonferroni"),
            (False, False, "none"),
            (True, True, "benjamini_hochberg"),
        ],
    )
    def test_mapping(self, bonferroni, bh, expected):
        assert correction_method_from_flags(bonferroni, bh) == expected


# --------------------------------------------------------------------------
# package_results and CSV
# --------------------------------------------------------------------------


def _packaged():
    results, summary = apply_correction(_results([0.01, 0.5], [0.02]))
    graph = nx.DiGraph()
    graph.add_nodes_from([f"{IRI}100", f"{IRI}900"])  # CHEBI_101 was pruned
    return package_results(
        studyset_leaves=[],
        enrichment_results=results,
        all_removed_nodes={f"{IRI}101"},
        graph=graph,
        correction_summary=summary,
    )


class TestPackageResults:
    @pytest.fixture(autouse=True)
    def names_without_data(self, monkeypatch):
        """Class names without the data folder (CI has none): the number."""
        for name in ("id_to_name", "id_to_plain_name"):
            monkeypatch.setattr(
                f"chebin.calculations.fishers_calculations.{name}",
                lambda iri: iri.rsplit("_", 1)[-1],
            )

    def test_shown_and_all_tested(self):
        packaged = _packaged()
        assert set(packaged["all_tested_results"]) == {"100", "101", "900"}
        assert set(packaged["enrichment_results"]) == {"100", "900"}
        assert packaged["all_tested_results"]["101"]["shown_in_graph"] is False
        assert packaged["all_tested_results"]["100"]["chebi_id"] == "CHEBI:100"
        assert packaged["correction"]["n_tests"] == {"structure": 2, "role": 1}

    @pytest.mark.parametrize("method", ["benjamini_hochberg", "bonferroni"])
    def test_sorted_structure_then_role_lowest_p_first(self, method):
        results, summary = apply_correction(
            _results([0.5, 0.001, 0.03, 0.2], [0.9, 0.0004, 0.04]),
            method,
        )
        packaged = package_results([], results, set(), nx.DiGraph(), summary)
        rows = list(packaged["all_tested_results"].values())
        assert [r["hierarchy"] for r in rows] == ["structure"] * 4 + ["role"] * 3
        for hierarchy in ("structure", "role"):
            raw = [r["p_value"] for r in rows if r["hierarchy"] == hierarchy]
            corrected = [
                r["p_value_corrected"] for r in rows if r["hierarchy"] == hierarchy
            ]
            assert raw == sorted(raw)
            # Sorting on the raw p-value orders the corrected ones too.
            assert corrected == sorted(corrected)

    def test_csv_has_all_tested_classes_and_columns(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            "chebin.calculations.fishers_calculations.id_to_name",
            lambda iri: iri.rsplit("_", 1)[-1],
        )
        packaged = _packaged()
        out = tmp_path / "results.csv"
        write_enrichment_csv(packaged["all_tested_results"], str(out))
        lines = out.read_text().splitlines()
        # Method and test counts are written once, at the top.
        assert lines[:2] == [
            "# Correction method: Benjamini-Hochberg",
            "# Tests in correction: structure 2, role 1",
        ]
        rows = list(csv.DictReader(lines[2:]))
        assert list(rows[0].keys()) == [
            c for c in CSV_COLUMNS if c not in ELIM_CSV_COLUMNS
        ]
        assert len(rows) == 3
        hidden = [r for r in rows if r["shown_in_graph"] == "False"]
        assert len(hidden) == 1
        # The name column holds the name only; the ID has its own column.
        assert not any(r["name"].endswith(f"({r['chebi_id']})") for r in rows)
        assert {r["chebi_id"] for r in rows} == {"CHEBI:100", "CHEBI:101", "CHEBI:900"}

    def test_csv_without_correction_has_no_test_count(self, tmp_path):
        results, summary = apply_correction(_results([0.01], [0.02]), "none")
        packaged = package_results([], results, set(), nx.DiGraph(), summary)
        out = tmp_path / "results.csv"
        write_enrichment_csv(packaged["all_tested_results"], str(out))
        lines = out.read_text().splitlines()
        assert lines[0] == "# Correction method: None"
        assert lines[1].startswith("name,")

    def test_csv_reads_with_pandas_comment_option(self, tmp_path):
        import pandas as pd

        packaged = _packaged()
        out = tmp_path / "results.csv"
        write_enrichment_csv(packaged["all_tested_results"], str(out))
        df = pd.read_csv(out, comment="#")
        assert list(df.columns) == [c for c in CSV_COLUMNS if c not in ELIM_CSV_COLUMNS]
        assert len(df) == 3


# --------------------------------------------------------------------------
# Real analyses: corrected p-values must not depend on pruning
# --------------------------------------------------------------------------

needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated ChEBI data folder",
)

# Amino acids, flavonoids and a few common metabolites: enough to give both
# structure and role classes and several significant ones.
STUDY_SET = [
    "CHEBI:16414",
    "CHEBI:15603",
    "CHEBI:17191",
    "CHEBI:16977",
    "CHEBI:15428",
    "CHEBI:15600",
    "CHEBI:16243",
    "CHEBI:4167",
    "CHEBI:30769",
    "CHEBI:27732",
    "CHEBI:17203",
    "CHEBI:17295",
]
WEIGHTS = {cid: float(i + 1) for i, cid in enumerate(STUDY_SET)}

ALL_MANUAL_PRUNERS = {
    "root_children_prune": True,
    "levels": 3,
    "linear_branch_prune": True,
    "n": 0,
    "high_p_value_prune": True,
    "zero_degree_prune": True,
}


def _quiet(func, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args, **kwargs)


def _corrected(results):
    return {
        name: vals.get("p_value_corrected")
        for name, vals in results["all_tested_results"].items()
    }


def _assert_same_corrected(a, b):
    ca, cb = _corrected(a), _corrected(b)
    assert ca.keys() == cb.keys()
    for name, value in ca.items():
        assert cb[name] == pytest.approx(value, rel=1e-12), name
    assert a["correction"] == b["correction"]


def _assert_sorted(results):
    for key in ("all_tested_results", "enrichment_results"):
        rows = list(results[key].values())
        order = {"structure": 0, "role": 1}
        assert [order[r["hierarchy"]] for r in rows] == sorted(
            order[r["hierarchy"]] for r in rows
        )
        for hierarchy in order:
            corrected = [
                r["p_value_corrected"] for r in rows if r["hierarchy"] == hierarchy
            ]
            assert corrected == sorted(corrected), (key, hierarchy)


def _assert_shown_is_subset(results):
    shown = set(results["enrichment_results"])
    assert shown <= set(results["all_tested_results"])
    for name, vals in results["all_tested_results"].items():
        assert vals["shown_in_graph"] == (name in shown)


@needs_data
class TestFisherPruningInvariance:
    def test_manual_pruners_and_plain_strategy_keep_corrected_values(self):
        from chebin.calculations.fishers_calculations import (
            run_enrichment_analysis,
            run_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        base, _ = _quiet(run_enrichment_analysis, STUDY_SET, classification="full")
        pruned, _ = _quiet(
            run_enrichment_analysis,
            STUDY_SET,
            classification="full",
            **ALL_MANUAL_PRUNERS,
        )
        plain, _ = _quiet(
            run_enrichment_analysis_plain_enrich_pruning_strategy,
            STUDY_SET,
            classification="full",
        )
        _assert_same_corrected(base, pruned)
        _assert_same_corrected(base, plain)
        for results in (base, pruned, plain):
            _assert_shown_is_subset(results)
            _assert_sorted(results)
        # Pruning hides classes, it doesn't drop them from the tested set.
        assert len(pruned["enrichment_results"]) < len(pruned["all_tested_results"])
        assert set(base["correction"]["n_tests"]) == {"structure", "role"}

    def test_structure_values_same_with_and_without_roles(self):
        from chebin.calculations.fishers_calculations import run_enrichment_analysis

        structural, _ = _quiet(
            run_enrichment_analysis,
            STUDY_SET,
            classification="structural",
        )
        full, _ = _quiet(run_enrichment_analysis, STUDY_SET, classification="full")
        full_structure = {
            name: vals["p_value_corrected"]
            for name, vals in full["all_tested_results"].items()
            if vals["hierarchy"] == "structure"
        }
        assert _corrected(structural).keys() == full_structure.keys()
        for name, value in _corrected(structural).items():
            assert full_structure[name] == pytest.approx(value, rel=1e-12)

    @pytest.mark.parametrize("method", ["bonferroni", "none"])
    def test_plain_strategy_respects_correction_method(self, method):
        from chebin.calculations.fishers_calculations import (
            run_enrichment_analysis,
            run_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        plain, _ = _quiet(
            run_enrichment_analysis_plain_enrich_pruning_strategy,
            STUDY_SET,
            correction_method=method,
        )
        manual, _ = _quiet(
            run_enrichment_analysis,
            STUDY_SET,
            bonferroni_correct=method == "bonferroni",
            benjamini_hochberg_correct=False,
        )
        assert plain["correction"]["method"] == method
        _assert_same_corrected(plain, manual)

    def test_csv_output_contains_hidden_classes(self, tmp_path):
        from chebin.calculations.fishers_calculations import (
            run_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        out = tmp_path / "plain.csv"
        results, _ = _quiet(
            run_enrichment_analysis_plain_enrich_pruning_strategy,
            STUDY_SET,
            csv_output_path=str(out),
        )
        with open(out) as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        assert len(rows) == len(results["all_tested_results"])
        assert any(r["shown_in_graph"] == "False" for r in rows)


@needs_data
class TestWeightedPruningInvariance:
    def test_manual_pruners_and_plain_strategy_keep_corrected_values(self):
        from chebin.calculations.weighted_calculations import (
            run_weighted_enrichment_analysis,
            run_weighted_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        base, _ = _quiet(
            run_weighted_enrichment_analysis,
            WEIGHTS,
            classification="full",
        )
        pruned, _ = _quiet(
            run_weighted_enrichment_analysis,
            WEIGHTS,
            classification="full",
            **ALL_MANUAL_PRUNERS,
        )
        plain, _ = _quiet(
            run_weighted_enrichment_analysis_plain_enrich_pruning_strategy,
            WEIGHTS,
            classification="full",
        )
        _assert_same_corrected(base, pruned)
        _assert_same_corrected(base, plain)
        for results in (base, pruned, plain):
            _assert_shown_is_subset(results)


needs_human_background = pytest.mark.skipif(
    not os.path.exists(data_path("human_entities_leaves.json")),
    reason="needs the human background data file",
)


@needs_data
@needs_human_background
class TestNarrowPruningInvariance:
    def test_fisher_narrow_manual_and_plain(self):
        from chebin.preparing_data.wikidata.narrow_background_fishers import (
            run_narrow_background_enrichment_analysis,
            run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        kwargs = {"classification": "full", "narrow_background_leaves_json": "human"}
        base = _quiet(run_narrow_background_enrichment_analysis, STUDY_SET, **kwargs)[0]
        pruned = _quiet(
            run_narrow_background_enrichment_analysis,
            STUDY_SET,
            **kwargs,
            **ALL_MANUAL_PRUNERS,
        )[0]
        plain = _quiet(
            run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
            STUDY_SET,
            **kwargs,
        )[0]
        _assert_same_corrected(base, pruned)
        _assert_same_corrected(base, plain)

    def test_weighted_narrow_manual_and_plain(self):
        from chebin.calculations.weighted_calculations import (
            run_weighted_narrow_background_enrichment_analysis,
            run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
        )

        kwargs = {"classification": "full", "narrow_background_leaves_json": "human"}
        base = _quiet(
            run_weighted_narrow_background_enrichment_analysis,
            WEIGHTS,
            **kwargs,
        )[0]
        pruned = _quiet(
            run_weighted_narrow_background_enrichment_analysis,
            WEIGHTS,
            **kwargs,
            **ALL_MANUAL_PRUNERS,
        )[0]
        plain = _quiet(
            run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
            WEIGHTS,
            **kwargs,
        )[0]
        _assert_same_corrected(base, pruned)
        _assert_same_corrected(base, plain)
