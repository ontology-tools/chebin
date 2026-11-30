"""The website's run flow: one submit page, results opening on the graph.

The submit page carries the pruning and correction options (collapsed, with
looping pruning and Benjamini-Hochberg preselected), so one click runs the
analysis. The results page shows the graph first, with the table in a second
tab, and a banner on the graph when not everything submitted was analysed.
"""

import contextlib
import io
import os
import re
import sys
from pathlib import Path

import pytest

from chebin.config import data_path

WEBSITE_DIR = Path(__file__).resolve().parents[1] / "website"
PROJECT_DIR = WEBSITE_DIR.parent

needs_data = pytest.mark.skipif(
    not os.path.exists(data_path("class_to_leaf_descendants_map.json")),
    reason="needs the generated ChEBI data folder",
)

FORM = {
    "classification": "structural",
    "background": "full",
    "smiles_option": "use_parents",
    "expand_background": "true",
}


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
def client(website_app, monkeypatch):
    # run_analysis writes the graph JSON relative to the project root.
    monkeypatch.chdir(PROJECT_DIR)
    test_client = website_app.app.test_client()
    yield test_client
    with test_client.session_transaction() as session:
        session_id = session.get("session_id")
    if session_id:
        graph_file = WEBSITE_DIR / "static" / "data" / f"graph_{session_id}.json"
        graph_file.unlink(missing_ok=True)


def _post(client, url, data):
    with contextlib.redirect_stdout(io.StringIO()):
        return client.post(url, data=data)


def _session(client, key):
    with client.session_transaction() as session:
        return session.get(key)


def test_submit_page_preselects_the_defaults(client):
    html = client.get("/").get_data(as_text=True)
    assert 'id="advanced-options"' in html
    assert 'id="plain_enrich" value="plain_enrich" checked' in html
    assert 'value="benjamini_hochberg" selected' in html
    assert 'name="classification" value="structural" required checked' in html
    assert 'name="background" value="full" required checked' in html
    # The manual pruners are ignored with looping pruning, so start disabled.
    assert 'class="manual-pruners ms-4 mb-3" disabled' in html


def test_old_pruning_page_redirects_home(client):
    response = client.get("/submission")
    assert response.status_code == 302
    assert response.headers["Location"].endswith("/")


@needs_data
def test_one_click_runs_looping_pruning_and_opens_the_graph(client):
    response = _post(client, "/submission", {"study_set": "CHEBI:17234", **FORM})
    html = response.get_data(as_text=True)
    assert response.status_code == 200
    assert 'id="cy"' in html
    assert 'id="table-pane"' in html
    assert 'id="not-analysed-banner"' not in html
    assert _session(client, "pruning") == {"method": "plain_enrich"}


@needs_data
def test_banner_when_not_everything_was_analysed(client):
    response = _post(
        client,
        "/submission",
        {"study_set": "CHEBI:17234\nCHEBI:35222\nXx99", **FORM},
    )
    html = response.get_data(as_text=True)
    assert 'id="not-analysed-banner"' in html
    assert "2 of 3 entries were left out" in html
    assert 'id="not-analysed"' in html  # the full box in the Table tab


@needs_data
def test_advanced_options_are_used_and_kept(client):
    response = _post(
        client,
        "/submission",
        {
            "study_set": "CHEBI:17234",
            **FORM,
            "looping_prune_method": "no_loop_prune",
            "high_p_value_prune": "true",
            "p_value_threshold": "0.01",
            "p_value_correction_method": "bonferroni",
        },
    )
    pruning = _session(client, "pruning")
    assert pruning["method"] == "custom"
    assert pruning["high_p_value_prune"] is True
    assert pruning["p_value_threshold"] == 0.01
    # The Settings dialog on the results page shows the settings just used.
    html = response.get_data(as_text=True)
    assert 'id="no_loop_prune" value="no_loop_prune" checked' in html
    assert 'value="bonferroni" selected' in html


@needs_data
def test_settings_rerun_returns_to_the_graph_and_applies_smiles_option(client):
    _post(client, "/submission", {"study_set": "CHEBI:17234", **FORM})
    response = _post(
        client,
        "/run_analysis",
        {
            "background": "full",
            "classification": "structural",
            "looping_prune_method": "plain_enrich",
            "p_value_correction_method": "benjamini_hochberg",
            "smiles_option": "exclude",
        },
    )
    html = response.get_data(as_text=True)
    assert 'id="cy"' in html
    assert 'id="table-pane"' in html
    assert _session(client, "smiles_option") == "exclude"


def _tag(html, element_id):
    """The opening tag of the element with this id, whitespace normalised."""
    match = re.search(rf'<[^>]*id="{element_id}"[^>]*>', html)
    assert match, element_id
    return " ".join(match.group(0).split())


def test_submit_page_offers_elim_with_classic_preselected(client):
    html = client.get("/").get_data(as_text=True)
    assert "checked" in _tag(html, "scoring_classic")
    assert "checked" not in _tag(html, "scoring_elim")
    assert "disabled" not in _tag(html, "p_value_correction_method")


@needs_data
def test_elim_scoring_is_used_without_correction(client):
    study_set = "CHEBI:16977\nCHEBI:15603\nCHEBI:17191\nCHEBI:16414\nCHEBI:17115"
    response = _post(
        client,
        "/submission",
        {
            "study_set": study_set,
            **FORM,
            "scoring": "elim",
            "p_value_correction_method": "benjamini_hochberg",
        },
    )
    html = response.get_data(as_text=True)
    assert _session(client, "scoring_used") == "elim"
    assert "Scored with elim" in html
    assert "<th>elim p-value</th>" in html
    assert "# Scoring: elim (cutoff 0.01)" in html  # CSV download header
    assert "const defaultPThreshold = 0.01;" in html
    # The Settings dialog keeps elim, with the correction disabled.
    assert "checked" in _tag(html, "scoring_elim")
    assert "disabled" in _tag(html, "p_value_correction_method")


@needs_data
def test_elim_falls_back_to_classic_with_weights(client):
    response = _post(
        client,
        "/submission",
        {"study_set": "CHEBI:17234, 5\nCHEBI:15603, 2", **FORM, "scoring": "elim"},
    )
    html = response.get_data(as_text=True)
    assert _session(client, "scoring_used") == "classic"
    assert "elim is not available for weighted study sets" in html
    assert "disabled" in _tag(html, "scoring_elim")
    assert "checked" in _tag(html, "scoring_classic")


@needs_data
def test_study_set_breakdown_and_a_class_over_the_leaf_limit(client):
    # glucose (17 leaves), ATP (a leaf) and phosphate (over 8,000 leaves).
    response = _post(
        client,
        "/submission",
        {"study_set": "CHEBI:17234\nCHEBI:15422\nCHEBI:26020", **FORM},
    )
    html = response.get_data(as_text=True)
    assert "<strong>Study set:</strong> 2 entries linked to 18 leaves" in html
    assert "glucose (CHEBI:17234):" in html
    assert "17 leaves (94%)" in html
    assert "The other entry is linked to one leaf." in html
    assert '"# Study set: 2 inputs linked to 18 leaves"' in html  # CSV download
    # Phosphate is left out by the study-set leaf limit, with its leaf count.
    assert "1 of 3 entries was left out" in html
    assert "more than the 50 allowed for one input" in html


@needs_data
def test_dominant_input_banner_and_summary(client):
    # glucose: 17 of the 19 study-set leaves.
    response = _post(
        client,
        "/submission",
        {"study_set": "CHEBI:17234\nCHEBI:15422\nCHEBI:16236", **FORM},
    )
    html = response.get_data(as_text=True)
    banner = html[html.index('id="dominant-input-banner"') :]
    banner = banner[: banner.index("</div>")]
    assert "One input dominates the study set:" in banner
    assert "glucose (CHEBI:17234) makes up 17 of 19 study-set leaves (89%)." in banner
    assert 'data-target="study-set-breakdown"' in banner
    assert 'id="not-analysed-banner"' not in html
    assert 'id="dominant-inputs"' in html  # the full text in the Table tab
    assert "<strong>glucose (CHEBI:17234): 17 leaves (89%)</strong>" in html
    assert "# Warning: one input dominates the study set" in html  # CSV


@needs_data
def test_no_dominance_banner_for_leaves_only(client):
    response = _post(
        client,
        "/submission",
        {"study_set": "CHEBI:15422\nCHEBI:16236\nCHEBI:4167", **FORM},
    )
    html = response.get_data(as_text=True)
    assert 'id="dominant-input-banner"' not in html
    assert 'id="graph-banners"' not in html
