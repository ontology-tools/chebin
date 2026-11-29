"""Monthly LOTUS update: recheck, Chebifier model check, safe download, carry-over.

Runs on small toy files; no network.
"""

import json

import pandas as pd
import pytest

from chebin.preparing_data.lotus import update

IRI = "http://purl.obolibrary.org/obo/CHEBI_"
CACHE_HEADER = [
    "inchikey",
    "smiles_used",
    "chebi_ids",
    "source",
    "error",
    "chebifier_model",
    "resolved_at",
]


def _write_cache(path, rows):
    pd.DataFrame(rows, columns=CACHE_HEADER).to_csv(path, sep="\t", index=False)


def _last(path):
    cache = pd.read_csv(path, sep="\t", dtype=str)
    return cache.drop_duplicates("inchikey", keep="last").set_index("inchikey")


@pytest.fixture
def toy(tmp_path):
    lotus = tmp_path / "lotus"
    lotus.mkdir()
    pd.DataFrame(
        {
            "compound": ["1", "2", "3", "4", "5"],
            "inchikey": [
                "AAAAAAAAAAAAAA-BBBBBBBBSA-N",  # now has its own ChEBI leaf
                "CCCCCCCCCCCCCC-DDDDDDDDSA-N",  # SMILES now matches a leaf
                "EEEEEEEEEEEEEE-UHFFFAOYSA-N",  # no stereo: skeleton match
                "FFFFFFFFFFFFFF-GGGGGGGGSA-N",  # still not in ChEBI
                "HHHHHHHHHHHHHH-IIIIIIIISA-N",  # Lookup hit: not rechecked
            ],
            "smiles_conn": ["C", "CC", "CCC", "CCCC", "CCCCC"],
            "smiles_iso": ["C", "[CH3]C", "CCC", "CCCC", "CCCCC"],
            "label": list("abcde"),
        },
    ).to_csv(lotus / "structures.csv", index=False)
    _write_cache(
        lotus / "structure_to_chebi.tsv",
        [
            ["AAAAAAAAAAAAAA-BBBBBBBBSA-N", "C", "CHEBI_900", "chebifier_parents"]
            + ["", "best_model", "t"],
            ["CCCCCCCCCCCCCC-DDDDDDDDSA-N", "[CH3]C|CC", "", "unresolved"]
            + ["", "best_model", "t"],
            ["EEEEEEEEEEEEEE-UHFFFAOYSA-N", "CCC", "CHEBI_901", "chebifier_parents"]
            + ["", "best_model", "t"],
            ["FFFFFFFFFFFFFF-GGGGGGGGSA-N", "CCCC", "CHEBI_902", "chebifier_parents"]
            + ["", "best_model", "t"],
            ["HHHHHHHHHHHHHH-IIIIIIIISA-N", "CCCCC", "CHEBI_903", "lookup"]
            + ["", "best_model", "t"],
        ],
    )
    pd.DataFrame(
        {
            "IRI": [f"{IRI}10", f"{IRI}11", f"{IRI}12", f"{IRI}13"],
            "SMILES": ["C", "[CH3]C", "C[C@H]CC", "C[C@@H]CC"],
            "Classification": ["structural"] * 4,
            "InChIKey": [
                "AAAAAAAAAAAAAA-BBBBBBBBSA-N",
                "ZZZZZZZZZZZZZZ-ZZZZZZZZSA-N",
                "EEEEEEEEEEEEEE-JJJJJJJJSA-N",
                "EEEEEEEEEEEEEE-KKKKKKKKSA-N",
            ],
        },
    ).to_csv(tmp_path / "inchikeys.csv", index=False)
    pd.DataFrame(
        {
            "IRI": [f"{IRI}10", f"{IRI}11"],
            "SMILES": ["C", "[CH3]C"],
            "Classification": ["structural"] * 2,
        },
    ).to_csv(tmp_path / "smiles.csv", index=False)
    return tmp_path


def test_recheck_improves_only_what_the_new_chebi_can_match(toy):
    counts = update.recheck_cache(
        toy / "lotus",
        toy / "inchikeys.csv",
        toy / "smiles.csv",
    )
    last = _last(toy / "lotus" / "structure_to_chebi.tsv")
    assert last.loc[
        "AAAAAAAAAAAAAA-BBBBBBBBSA-N",
        ["chebi_ids", "source"],
    ].tolist() == [
        "CHEBI_10",
        "inchikey",
    ]
    assert last.loc[
        "CCCCCCCCCCCCCC-DDDDDDDDSA-N",
        ["chebi_ids", "source"],
    ].tolist() == [
        "CHEBI_11",
        "smiles",
    ]
    assert last.loc["EEEEEEEEEEEEEE-UHFFFAOYSA-N", "chebi_ids"] == "CHEBI_12|CHEBI_13"
    assert last.loc["FFFFFFFFFFFFFF-GGGGGGGGSA-N", "source"] == "chebifier_parents"
    assert last.loc["HHHHHHHHHHHHHH-IIIIIIIISA-N", "source"] == "lookup"
    assert sum(counts.values()) == 3


def test_recheck_twice_adds_nothing(toy):
    args = (toy / "lotus", toy / "inchikeys.csv", toy / "smiles.csv")
    update.recheck_cache(*args)
    assert update.recheck_cache(*args) == {}


def test_recheck_drops_isotope_labelled_stereoisomers(toy):
    """A skeleton match made before isotope-labelled leaves were left out."""
    args = (toy / "lotus", toy / "inchikeys.csv", toy / "smiles.csv")
    update.recheck_cache(*args)
    leaves = pd.read_csv(toy / "inchikeys.csv")
    leaves.loc[len(leaves)] = [
        f"{IRI}14",
        "[13CH3][C@H]CC",
        "structural",
        "EEEEEEEEEEEEEE-LLLLLLLLSA-N",
    ]
    leaves.to_csv(toy / "inchikeys.csv", index=False)
    with open(toy / "lotus" / "structure_to_chebi.tsv", "a") as handle:
        handle.write(
            "EEEEEEEEEEEEEE-UHFFFAOYSA-N\tCCC\tCHEBI_12|CHEBI_13|CHEBI_14\t"
            "skeleton_stereo_unspecified\t\tbest_model\tt\n",
        )
    assert update.recheck_cache(*args) == {
        "skeleton_stereo_unspecified -> skeleton_stereo_unspecified": 1,
    }
    last = _last(toy / "lotus" / "structure_to_chebi.tsv")
    assert last.loc["EEEEEEEEEEEEEE-UHFFFAOYSA-N", "chebi_ids"] == "CHEBI_12|CHEBI_13"


def test_recheck_without_a_skeleton_match_goes_back_to_the_parents(toy):
    args = (toy / "lotus", toy / "inchikeys.csv", toy / "smiles.csv")
    update.recheck_cache(*args)
    leaves = pd.read_csv(toy / "inchikeys.csv")
    leaves = leaves[~leaves["InChIKey"].str.startswith("EEEE")]
    leaves.to_csv(toy / "inchikeys.csv", index=False)
    update.recheck_cache(*args)
    last = _last(toy / "lotus" / "structure_to_chebi.tsv")
    assert last.loc[
        "EEEEEEEEEEEEEE-UHFFFAOYSA-N",
        ["chebi_ids", "source"],
    ].tolist() == [
        "CHEBI_901",
        "chebifier_parents",
    ]


CACHED = {"C": "CHEBI_900", "CCC": "CHEBI_901", "CCCC": "CHEBI_902"}


@pytest.mark.parametrize(
    ("reply", "verdict"),
    [
        (lambda s: {"chebi_ids": CACHED[s], "source": "chebifier_parents"}, "ok"),
        (
            lambda s: {"chebi_ids": "CHEBI_1", "source": "chebifier_parents"},
            "model_probably_changed",
        ),
        (lambda s: {"chebi_ids": "CHEBI_10", "source": "lookup"}, "ok"),
        (lambda s: {"source": "error", "error": "timeout"}, "check_failed"),
    ],
)
def test_model_check_verdict(toy, monkeypatch, reply, verdict):
    monkeypatch.setattr(
        update,
        "resolve_via_api",
        lambda smiles, timeout: reply(smiles[0]),
    )
    summary = update.check_chebifier_model(toy / "lotus", workers=1)
    assert summary["sample_size"] == 3
    assert summary["verdict"] == verdict
    saved = json.loads((toy / "lotus" / update.MODEL_CHECK_FILE).read_text())
    assert saved["verdict"] == verdict


def test_model_check_sends_the_smiles_that_were_mapped(toy, monkeypatch):
    sent = []

    def fake(smiles, timeout):
        sent.append(smiles)
        return {"chebi_ids": "", "source": "unresolved"}

    monkeypatch.setattr(update, "resolve_via_api", fake)
    update.check_chebifier_model(toy / "lotus", sample_size=10, workers=1)
    assert sorted(sent) == [["C"], ["CCC"], ["CCCC"]]


def test_failed_download_keeps_the_previous_snapshot(toy, monkeypatch):
    def broken(out_dir):
        out_dir.mkdir(parents=True)
        (out_dir / "structures.csv").write_text("half a file")
        raise RuntimeError("QLever is down")

    monkeypatch.setattr(update, "download_all_lotus", broken)
    before = (toy / "lotus" / "structures.csv").read_text()
    assert update.download_fresh(toy / "lotus") is False
    assert (toy / "lotus" / "structures.csv").read_text() == before
    assert not (toy / "lotus" / ".download").exists()


def test_carry_over_copies_cache_and_snapshot_not_backgrounds(toy, tmp_path):
    (toy / "lotus" / "backgrounds").mkdir()
    (toy / "lotus" / "backgrounds" / "x_leaves.json").write_text("{}")
    copied = update.carry_over(toy / "lotus", tmp_path / "new" / "lotus")
    assert "structure_to_chebi.tsv" in copied
    assert "structures.csv" in copied
    assert not (tmp_path / "new" / "lotus" / "backgrounds").exists()


def test_update_without_a_cache_maps_everything(tmp_path, monkeypatch):
    calls = []

    def fake_download(lotus_dir):
        calls.append("download")
        (lotus_dir / "structures.csv").write_text("compound,inchikey\n")
        return True

    def fake_map(lotus_dir, cache_path, **kwargs):
        calls.append("map")
        cache_path.write_text("inchikey\n")
        return {"resolved_this_run": {"inchikey": 1}}

    def must_not_run(*args, **kwargs):
        raise AssertionError("nothing to recheck or compare without a cache")

    monkeypatch.setattr(update, "download_fresh", fake_download)
    monkeypatch.setattr(update, "map_structures", fake_map)
    monkeypatch.setattr(update, "recheck_cache", must_not_run)
    monkeypatch.setattr(update, "check_chebifier_model", must_not_run)
    monkeypatch.setattr(
        update,
        "build_compound_table",
        lambda *a: calls.append("compound_table"),
    )
    monkeypatch.setattr(update, "build_taxon_index", lambda *a: ["taxon"])

    report = update.update_lotus(tmp_path / "lotus", tmp_path, download=False)
    assert calls == ["download", "map", "compound_table"]
    assert report["full_mapping"] is True
    assert report["taxa_indexed"] == 1


def test_recheck_moves_an_exact_match_to_the_lowest_shared_id(tmp_path):
    lotus = tmp_path / "lotus"
    lotus.mkdir()
    key = "KKKKKKKKKKKKKK-LLLLLLLLSA-N"
    pd.DataFrame(
        {
            "compound": ["1"],
            "inchikey": [key],
            "smiles_conn": ["N"],
            "smiles_iso": ["N"],
            "label": ["x"],
        },
    ).to_csv(lotus / "structures.csv", index=False)
    _write_cache(
        lotus / "structure_to_chebi.tsv",
        [[key, "N", "CHEBI_749163", "inchikey", "", "", "t"]],
    )
    # Two leaves share the InChIKey; the file lists the newer one last.
    pd.DataFrame(
        {
            "IRI": [f"{IRI}16134", f"{IRI}749163"],
            "SMILES": ["N", "[NH3]"],
            "Classification": ["structural"] * 2,
            "InChIKey": [key, key],
        },
    ).to_csv(tmp_path / "inchikeys.csv", index=False)
    pd.DataFrame(
        {"IRI": [f"{IRI}16134"], "SMILES": ["N"], "Classification": ["structural"]},
    ).to_csv(tmp_path / "smiles.csv", index=False)

    args = (lotus, tmp_path / "inchikeys.csv", tmp_path / "smiles.csv")
    assert update.recheck_cache(*args) == {"inchikey -> inchikey": 1}
    assert (
        _last(lotus / "structure_to_chebi.tsv").loc[key, "chebi_ids"] == "CHEBI_16134"
    )
    assert update.recheck_cache(*args) == {}
