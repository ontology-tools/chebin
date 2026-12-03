"""Your own background: reading entries, linking them, and the website flow.

The package tests run on a toy ChEBI data folder without the network; the full
website analysis only runs when the real data folder is there.
"""

import contextlib
import io
import json
import os
import sys
from pathlib import Path

import pandas as pd
import pytest

from chebin.calculations import user_background
from chebin.config import data_path, get_data_dir, set_data_dir

IRI = "http://purl.obolibrary.org/obo/CHEBI_"
WEBSITE_DIR = Path(__file__).resolve().parents[1] / "website"
PROJECT_DIR = WEBSITE_DIR.parent

needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated data folder",
)


# --- Reading entries --------------------------------------------------------


def test_text_entries_are_split_like_the_study_set():
    text = "CHEBI:17234, CCO\nInChI=1S/CH4/h1H4\n\nCHEBI ID: 16236"
    assert user_background.entries_from_text(text) == [
        "CHEBI:17234",
        "CCO",
        "InChI=1S/CH4/h1H4",
        "CHEBI:16236",
    ]


def test_table_uses_the_named_columns_per_row():
    text = "name,ChEBI,SMILES\nethanol,CHEBI:16236,CCO\nmethane,,C\nnothing,,\n"
    assert user_background.entries_from_table(text, ",") == ["CHEBI:16236", "C"]


def test_table_without_a_header_uses_the_first_column():
    text = "CHEBI:16236\tethanol\nCCO\tagain\n"
    assert user_background.entries_from_table(text, "\t") == ["CHEBI:16236", "CCO"]


def test_upload_type_comes_from_the_extension():
    assert user_background.entries_from_upload("smiles\nCCO\n", "a.csv") == ["CCO"]
    assert user_background.entries_from_upload("CCO C\n", "a.txt") == ["CCO", "C"]


# --- Building on toy data ---------------------------------------------------


@pytest.fixture
def toy_data(tmp_path):
    """Leaves 10 (ethanol), 11 and 12 (two forms of 'X'); class 2 above 11+12;
    class 3 with 151 leaves; 99 replaced by 10."""
    (tmp_path / "chebi_replaced_by_map.json").write_text(
        json.dumps({"CHEBI_99": "CHEBI_10"}),
    )
    (tmp_path / "chebi_parent_map.json").write_text(
        json.dumps({f"{IRI}11": [f"{IRI}2"], f"{IRI}12": [f"{IRI}2"]}),
    )
    big = [f"{IRI}{1000 + i}" for i in range(151)]
    (tmp_path / "class_to_leaf_descendants_map.json").write_text(
        json.dumps({f"{IRI}2": [f"{IRI}11", f"{IRI}12"], f"{IRI}3": big}),
    )
    leaves = pd.DataFrame(
        {
            "IRI": [f"{IRI}10", f"{IRI}11", f"{IRI}12", f"{IRI}13", *big],
            "SMILES": [
                "CCO",
                "C[C@H](N)C(=O)O",
                "C[C@@H](N)C(=O)O",
                "[2H]C([2H])([2H])[C@H](N)C(=O)O",
                *["C"] * 151,
            ],
            "Classification": "structural",
            "InChIKey": [
                "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
                "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
                "QNAYBMKLOCPYGJ-UWTATZPHSA-N",
                "QNAYBMKLOCPYGJ-XXXXXXXXSA-N",
                *[None] * 151,
            ],
        },
    )
    leaves.to_csv(tmp_path / "removed_leaf_classes_with_smiles.csv", index=False)
    leaves.to_csv(tmp_path / "removed_leaf_classes_with_inchikeys.csv", index=False)
    old = get_data_dir()
    set_data_dir(tmp_path)
    user_background._cache.clear()
    user_background._api_memo.clear()
    yield tmp_path
    set_data_dir(old)
    user_background._cache.clear()


def test_entries_are_linked_with_the_background_rules(toy_data):
    payload = user_background.build_user_background(
        [
            "CHEBI:99",  # obsolete: replaced by 10
            "CCO",  # exact InChIKey match: 10 again
            "CC(N)C(=O)O",  # no stereo: its two stereoisomers, not the 2H form
            "CHEBI:2",  # a class: its leaves
            "CHEBI:3",  # a class over the cap
            "C1CC1(",
            "CCO",  # a duplicate
        ],
        use_api=False,
    )
    entries = payload["entries"]
    assert entries["CHEBI:99"]["leaves"] == [f"{IRI}10"]
    assert entries["CCO"]["source"] == "inchikey"
    assert entries["CC(N)C(=O)O"]["leaves"] == [f"{IRI}11", f"{IRI}12"]
    assert entries["CC(N)C(=O)O"]["source"] == "skeleton_stereo_unspecified"
    assert entries["CHEBI:3"]["status"] == "over_cap"
    assert entries["C1CC1("]["status"] == "invalid_structure"
    assert payload["narrow_leaves"] == [f"{IRI}10", f"{IRI}11", f"{IRI}12"]
    assert payload["counts"]["entries"] == 6
    assert payload["counts"]["ok"] == 4


def test_structures_go_to_the_api_only_when_nothing_local_matches(
    toy_data,
    monkeypatch,
):
    from chebin.preparing_data.lotus import map_structures

    sent = []

    def fake_api(candidates, timeout):
        sent.append(candidates[0])
        return {"chebi_ids": "CHEBI_2", "source": "chebifier_parents"}

    monkeypatch.setattr(map_structures, "resolve_via_api", fake_api)
    progress = []
    payload = user_background.build_user_background(
        ["CCO", "CCCCO"],
        progress=lambda done, total: progress.append((done, total)),
    )
    assert sent == ["CCCCO"]
    assert payload["entries"]["CCCCO"]["chebi_ids"] == ["CHEBI_2"]
    assert progress[-1] == (2, 2)
    # Remembered: the same structure isn't sent again.
    user_background.build_user_background(["CCCCO"])
    assert sent == ["CCCCO"]


def test_saved_background_works_as_an_upload(toy_data, tmp_path):
    payload = user_background.build_user_background(["CCO"], use_api=False)
    payload["narrow_leaves"].append(f"{IRI}424242")  # not in this ChEBI
    path = user_background.save_background(payload, tmp_path / "bg.json")
    uploaded = user_background.load_background_upload(path.read_text())
    assert uploaded["narrow_leaves"] == [f"{IRI}10"]
    assert uploaded["counts"]["leaves_not_in_this_chebi"] == 1
    with pytest.raises(ValueError, match="narrow_leaves"):
        user_background.load_background_upload('{"a": 1}')


# --- Website ----------------------------------------------------------------


@pytest.fixture(scope="module")
def website_app():
    cwd = os.getcwd()
    sys.path.insert(0, str(WEBSITE_DIR))
    try:
        import app
    finally:
        sys.path.remove(str(WEBSITE_DIR))
        os.chdir(cwd)
    return app


@pytest.fixture
def client(website_app, monkeypatch, tmp_path):
    monkeypatch.chdir(PROJECT_DIR)
    monkeypatch.setattr(website_app, "OWN_DIR", str(tmp_path / "own"))
    return website_app.app.test_client()


def _submit(client, **extra):
    data = {
        "study_set": "CHEBI:17234",
        "classification": "structural",
        "background": "own",
        "expand_background": "true",
        **extra,
    }
    with contextlib.redirect_stdout(io.StringIO()):
        return client.post("/submission", data=data, content_type="multipart/form-data")


def test_an_empty_own_background_is_refused(client):
    html = _submit(client, own_background_text="  ").get_data(as_text=True)
    assert "Type or upload the metabolites of your background" in html


def test_a_long_build_shows_the_progress_page(client, website_app, monkeypatch):
    def slow_build(token, entries):  # never finishes within the wait
        import time

        time.sleep(0.5)

    monkeypatch.setattr(website_app, "OWN_WAIT_SECONDS", 0.01)
    monkeypatch.setattr(website_app, "_build_own_background", slow_build)
    html = _submit(client, own_background_text="CCO\nCHEBI:16236").get_data(
        as_text=True,
    )
    assert "Building your background" in html
    assert 'name="background" value="own:' in html
    token = html.split('name="background" value="own:')[1].split('"')[0]
    state = client.get(f"/own_background/{token}/status").get_json()
    assert state == {"state": "running", "done": 0, "total": 2}
    # Another visitor can't see it.
    other = website_app.app.test_client()
    assert other.get(f"/own_background/{token}/status").status_code == 404


def test_an_expired_own_background_is_reported(client):
    with client.session_transaction() as sess:
        sess["study_set"] = "CHEBI:17234"
    with contextlib.redirect_stdout(io.StringIO()):
        html = client.post(
            "/run_analysis",
            data={"background": "own:" + "0" * 32},
        ).get_data(as_text=True)
    assert "give your background again" in html


@needs_data
def test_analysis_with_an_own_background(client):
    response = _submit(
        client,
        study_set="CHEBI:16236\nCHEBI:15377",
        own_background_text="CHEBI:16236\nCHEBI:17234\nCHEBI:26020\nnot-a-thing!",
    )
    html = response.get_data(as_text=True)
    assert response.status_code == 200
    assert "your own background, based on 18 leaves from 2 of your 4 entries" in html
    assert "2 of your background entries add no leaves" in html
    assert "1 study-set leaf is not in your background" in html
    assert "# Background: your own, based on 18 leaves from 2 of 4 entries" in html
    download = html.split('href="/own_background/')[1].split('"')[0]
    payload = client.get("/own_background/" + download).get_json()
    assert len(payload["narrow_leaves"]) == 18

    # The downloaded file can be uploaded again.
    upload = (io.BytesIO(json.dumps(payload).encode()), "bg.json")
    html = _submit(client, own_background_file=upload).get_data(as_text=True)
    assert "your own background, based on 18 leaves from 2 of your 4 entries" in html
    assert html.split('href="/own_background/')[1].split('"')[0] != download


@needs_data
def test_counting_metabolites_on_the_website(client):
    html = _submit(
        client,
        study_set="CHEBI:17234\nCCO",
        own_background_text="CHEBI:17234\nCHEBI:16236\nCHEBI:15377\nCHEBI:4167",
        count="entries",
    ).get_data(as_text=True)
    assert "<strong>Counted:</strong> your entries" in html
    assert "2 study-set entries" in html
    assert "against 4 background entries" in html
    assert "# Counted: your entries (2 in the study set, 4 in the background)" in html
    assert 'id="rerun_count_entries" value="entries" checked' in html


@needs_data
def test_with_weights_leaves_are_counted(client):
    html = _submit(
        client,
        study_set="CHEBI:17234\t0.5\nCHEBI:16236\t0.9",
        own_background_text="CHEBI:17234\nCHEBI:16236",
        count="entries",
    ).get_data(as_text=True)
    assert "<strong>Counted:</strong> leaves, as your study set has weights" in html
    assert "# Counted" not in html
