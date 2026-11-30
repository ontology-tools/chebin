import os
import sys

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
import glob
import json
import re
import time
import traceback
import uuid
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import TimeoutError as FutureTimeout

from flask import (
    Flask,
    abort,
    jsonify,
    redirect,
    render_template,
    request,
    send_file,
    session,
    url_for,
)

from chebin.calculations import lotus_backgrounds, user_background
from chebin.calculations.chebi_ids import collapse_chebi_prefixes, to_chebi_curie
from chebin.calculations.data_files import (
    NARROW_BACKGROUND_LEAVES,
    REMOVED_LEAVES_CSV,
    is_restricted_background,
)
from chebin.calculations.elim_scoring import SCORING_METHODS, default_p_value_threshold
from chebin.calculations.fishers_calculations import (
    run_enrichment_analysis,
    run_enrichment_analysis_plain_enrich_pruning_strategy,
)
from chebin.calculations.input_report import (
    DOMINANCE_SHARE,
    input_breakdown,
    study_set_header_lines,
)
from chebin.calculations.multiple_test_corrections import correction_method_from_flags
from chebin.calculations.predicted_parents import (
    LEAF_EXPANSION_LIMIT,
    STUDY_SET_LEAF_LIMIT,
)
from chebin.calculations.smiles_lookup import convert_smiles_to_chebi, is_smiles
from chebin.calculations.visualizations_and_pruning import graph_to_cytoscape_json
from chebin.calculations.weighted_calculations import (
    run_weighted_enrichment_analysis,
    run_weighted_enrichment_analysis_plain_enrich_pruning_strategy,
    run_weighted_narrow_background_enrichment_analysis,
    run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
)
from chebin.config import data_path, set_data_dir
from chebin.preparing_data.wikidata.narrow_background_fishers import (
    run_narrow_background_enrichment_analysis,
    run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy,
)

app = Flask(__name__)
app.secret_key = "your_secret_key"  # Replace with a secure secret key


@app.context_processor
def inject_leaf_expansion_limit():
    return {
        "leaf_expansion_limit": LEAF_EXPANSION_LIMIT,
        "study_set_leaf_limit": STUDY_SET_LEAF_LIMIT,
        "dominance_percent": round(100 * DOMINANCE_SHARE),
    }


BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.argv[0] = os.path.abspath(
    sys.argv[0],
)  # keep Werkzeug's debug-reloader re-exec working after chdir below
os.chdir(BASE_DIR)

# Tell chebin where the data files are, rather than relying on the chdir above:
# the package resolves them against the working directory by default.
set_data_dir(os.path.join(BASE_DIR, "data"))

# Human-readable names for the quick-option backgrounds.
BACKGROUND_LABELS = {
    "full": "Full background",
    "human": "Homo sapiens-based background - broad",
    "arabidopsis_thaliana": "Arabidopsis thaliana-based background",
    "endogenous_human": "Homo sapiens-based background - narrow",
}

_leaf_count_cache = {}


def _count_leaves(path, count):
    """Leaf count of a data file, cached until the file changes."""
    try:
        mtime = os.path.getmtime(path)
    except OSError:
        return None
    hit = _leaf_count_cache.get(path)
    if hit is None or hit[0] != mtime:
        hit = (mtime, count(path))
        _leaf_count_cache[path] = hit
    return hit[1]


def _json_leaf_count(path):
    with open(path) as f:
        return len(json.load(f)["narrow_leaves"])


def _csv_row_count(path):
    with open(path) as f:
        return max(sum(1 for _ in f) - 1, 0)


def quick_option_leaf_counts():
    """Number of leaves in the full and the quick-option backgrounds."""
    counts = {"full": _count_leaves(data_path(REMOVED_LEAVES_CSV), _csv_row_count)}
    for name, filename in NARROW_BACKGROUND_LEAVES.items():
        counts[name] = _count_leaves(data_path(filename), _json_leaf_count)
    return counts


# --- Your own background ---------------------------------------------------
# Built from the user's list in a worker thread (a long list can take minutes,
# longer than a request should), saved as website/user_backgrounds/<token>.json
# with a <token>.status.json next to it, so any server process can report its
# progress. The session only holds the tokens (the cookie is too small for the
# background itself). Files are deleted after OWN_MAX_AGE_HOURS.

OWN_PREFIX = "own:"
OWN_LABEL = "Your own background"
OWN_DIR = os.path.join(BASE_DIR, "website", "user_backgrounds")
OWN_MAX_AGE_HOURS = 24
#: Entries whose problems are listed on the results page; the rest are in the
#: downloadable file.
OWN_LIST_LIMIT = 500
#: How long the submission waits for a build before showing the progress page.
OWN_WAIT_SECONDS = 3
_own_builds = ThreadPoolExecutor(max_workers=2)

OWN_STATUS_TEXT = {
    "over_cap": "its ChEBI classes together have more than {limit} leaves",
    "unresolved": "no ChEBI match",
    "unknown_id": "no structure in this ChEBI release (for example a role, or an obsolete ID)",
    "invalid_structure": "could not be read as a SMILES or InChI",
    "unrecognised": "not a ChEBI ID, SMILES or InChI",
    "lookup_failed": "Chebifier could not be reached; try again later",
}


def is_own_background(value):
    return isinstance(value, str) and value.startswith(OWN_PREFIX)


def _own_token(value):
    """The token of an ``own:<token>`` value, or None if it isn't a valid one."""
    token = str(value).removeprefix(OWN_PREFIX)
    return token if re.fullmatch(r"[0-9a-f]{32}", token) else None


def _own_paths(token):
    base = os.path.join(OWN_DIR, token)
    return base + ".json", base + ".status.json"


def _own_allowed(token):
    """Only the session that made a background can use or download it."""
    return token is not None and token in session.get("own_backgrounds", [])


def _write_json_atomic(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{uuid.uuid4().hex}.part"
    with open(tmp, "w") as f:
        json.dump(data, f)
    os.replace(tmp, path)


def _build_own_background(token, entries):
    """Runs in a worker thread: build, save, and keep the status file current."""
    json_path, status_path = _own_paths(token)
    last = [0.0]

    def progress(done, total):
        now = time.monotonic()
        if done == total or now - last[0] > 0.5:
            last[0] = now
            _write_json_atomic(
                status_path,
                {"state": "running", "done": done, "total": total},
            )

    try:
        payload = user_background.build_user_background(entries, progress=progress)
        user_background.save_background(payload, json_path)
        _write_json_atomic(
            status_path,
            {
                "state": "done",
                "done": len(payload["entries"]),
                "total": len(payload["entries"]),
            },
        )
    except Exception as err:  # noqa: BLE001 -- reported on the progress page
        traceback.print_exc()
        _write_json_atomic(
            status_path,
            {"state": "failed", "error": f"{type(err).__name__}: {err}"},
        )


def own_background_state(token):
    """{"state": "running" | "done" | "failed" | "missing", ...}."""
    json_path, status_path = _own_paths(token)
    try:
        with open(status_path) as f:
            return json.load(f)
    except (OSError, ValueError):
        if os.path.exists(json_path):
            return {"state": "done"}
        return {"state": "missing"}


_own_payload_cache = {}


def own_background_payload(token):
    """The saved background (cached until the file changes), or None."""
    json_path, _ = _own_paths(token)
    try:
        mtime = os.path.getmtime(json_path)
    except OSError:
        return None
    hit = _own_payload_cache.get(token)
    if hit is None or hit[0] != mtime:
        with open(json_path) as f:
            hit = (mtime, json.load(f))
        _own_payload_cache[token] = hit
    return hit[1]


def _own_summary(token, payload):
    """What the results page shows about an own background."""
    counts = payload.get("counts", {})
    entries = payload.get("entries") or {}
    problems = [
        {
            "entry": entry,
            "status": item.get("status"),
            "reason": OWN_STATUS_TEXT.get(
                item.get("status"),
                item.get("status"),
            ).format(
                limit=LEAF_EXPANSION_LIMIT,
            ),
        }
        for entry, item in entries.items()
        if item.get("status") != "ok"
    ]
    return {
        "token": token,
        "n_entries": counts.get("entries", len(entries)),
        "n_ok": counts.get("ok", len(entries) - len(problems)),
        "n_problems": len(problems),
        "problems": problems[:OWN_LIST_LIMIT],
        "from_upload": not entries,
        "leaves_not_in_this_chebi": counts.get("leaves_not_in_this_chebi", 0),
        "download_url": url_for("own_background_download", token=token),
    }


def narrow_background_json(background):
    """What to pass as narrow_background_leaves_json: a path for an own background."""
    if is_own_background(background):
        return _own_paths(_own_token(background))[0]
    return background


def is_restricted(background):
    return is_restricted_background(background) or is_own_background(background)


def cleanup_old_own_backgrounds(max_age_hours=OWN_MAX_AGE_HOURS):
    cutoff = time.time() - max_age_hours * 3600
    for filepath in glob.glob(os.path.join(OWN_DIR, "*.json")):
        try:
            if os.path.getmtime(filepath) < cutoff:
                os.remove(filepath)
        except OSError:
            pass


def _own_entries_from_request():
    """(entries, uploaded background payload or None) from the start-page form.

    Raises ValueError with a message for the user.
    """
    entries = user_background.entries_from_text(
        request.form.get("own_background_text", ""),
    )
    upload = request.files.get("own_background_file")
    uploaded = None
    if upload and upload.filename:
        raw = upload.read().decode("utf-8-sig", errors="replace")
        if upload.filename.lower().endswith(".json"):
            if entries:
                msg = (
                    "Give either a background file downloaded earlier (.json) or "
                    "a list of metabolites, not both."
                )
                raise ValueError(msg)
            uploaded = user_background.load_background_upload(raw)
        else:
            entries += user_background.entries_from_upload(raw, upload.filename)
    if not entries and uploaded is None:
        msg = "Type or upload the metabolites of your background."
        raise ValueError(msg)
    return entries, uploaded


def start_own_background(entries, uploaded):
    """Save or start building a new own background; return its token."""
    token = uuid.uuid4().hex
    session["own_backgrounds"] = [token, *session.get("own_backgrounds", [])][:5]
    json_path, status_path = _own_paths(token)
    if uploaded is not None:
        user_background.save_background(uploaded, json_path)
        _write_json_atomic(status_path, {"state": "done"})
        return token, None
    total = len(user_background.unique_entries(entries))
    _write_json_atomic(status_path, {"state": "running", "done": 0, "total": total})
    return token, _own_builds.submit(_build_own_background, token, entries)


@app.route("/own_background/<token>/status")
def own_background_status(token):
    if not _own_allowed(_own_token(token)):
        abort(404)
    return jsonify(own_background_state(token))


@app.route("/own_background/<token>/download")
def own_background_download(token):
    if not _own_allowed(_own_token(token)):
        abort(404)
    json_path, _ = _own_paths(token)
    if not os.path.exists(json_path):
        abort(404)
    return send_file(
        json_path,
        mimetype="application/json",
        as_attachment=True,
        download_name="chebin_own_background.json",
    )


def background_info(background):
    """What the pages show about the chosen background: label, size, source."""
    background = background or "full"
    if is_own_background(background):
        token = _own_token(background)
        payload = own_background_payload(token) if _own_allowed(token) else None
        if payload is None:
            return {"value": background, "label": OWN_LABEL, "lotus": None, "own": None}
        return {
            "value": background,
            "label": OWN_LABEL,
            "n_leaves": len(payload.get("narrow_leaves", [])),
            "lotus": None,
            "own": _own_summary(token, payload),
        }
    if lotus_backgrounds.is_lotus_background(background):
        try:
            info = lotus_backgrounds.background_metadata(background)
        except lotus_backgrounds.LotusBackgroundError:
            return {"value": background, "label": background, "lotus": None}
        return {
            "value": background,
            "label": f"{info['name']} (LOTUS)",
            "n_leaves": info["n_leaves"],
            "lotus": info,
        }
    return {
        "value": background,
        "label": BACKGROUND_LABELS.get(background, background),
        "n_leaves": quick_option_leaf_counts().get(background),
        "lotus": None,
    }


def _background_problem(background):
    """Why a chosen background can't be used (a dict for the page), or None.

    Some backgrounds are optional in the data pipeline: the broad human background is
    only built when the HMDB XML was present, and the LOTUS taxa need data/lotus.
    Checked per request rather than at import, since the files appear as soon as the
    pipeline is re-run.
    """
    if is_own_background(background):
        token = _own_token(background)
        state = own_background_state(token) if _own_allowed(token) else {}
        if state.get("state") == "done" and own_background_payload(token):
            return None
        if state.get("state") == "failed":
            reason = f"Building your background failed: {state.get('error')}"
        else:
            reason = (
                f"It is not available any more: your own backgrounds are kept for "
                f"{OWN_MAX_AGE_HOURS} hours. Give the metabolites again on the "
                f"start page."
            )
        return {"label": OWN_LABEL.lower(), "reason": reason, "own": True}
    if lotus_backgrounds.is_lotus_background(background):
        try:
            lotus_backgrounds.taxon_info(background)
        except lotus_backgrounds.LotusBackgroundError as err:
            return {"label": "chosen LOTUS background", "reason": str(err)}
        if not lotus_backgrounds.available():
            return {
                "label": "chosen LOTUS background",
                "reason": "The LOTUS data in data/lotus is incomplete.",
            }
        return None
    filename = NARROW_BACKGROUND_LEAVES.get(background)
    if filename is None:
        return None
    leaves_json = data_path(filename)
    if os.path.exists(leaves_json):
        return None
    return {
        "label": BACKGROUND_LABELS.get(background, background),
        "leaves_json": leaves_json,
    }


def _render_background_unavailable(problem):
    return render_template(
        "background_unavailable.html",
        background_label=problem["label"],
        leaves_json=problem.get("leaves_json"),
        reason=problem.get("reason"),
        own=problem.get("own", False),
    )


@app.route("/lotus_taxa")
def lotus_taxa():
    """Type-ahead search over the LOTUS taxa that can be used as a background."""
    if not lotus_backgrounds.available():
        return jsonify({"available": False, "results": []})
    query = request.args.get("q", "")
    return jsonify(
        {"available": True, "results": lotus_backgrounds.search_taxa(query)},
    )


def cleanup_old_graph_files(max_age_hours=24):
    """Remove graph files older than max_age_hours"""
    cutoff = time.time() - (max_age_hours * 3600)
    for filepath in glob.glob("website/static/data/graph_*.json"):
        try:
            if os.path.getmtime(filepath) < cutoff:
                os.remove(filepath)
        except OSError:
            pass


# Load last update time
def get_data_version():
    try:
        with open(os.path.join(BASE_DIR, "data_version.txt")) as f:
            return f.read().strip()
    except FileNotFoundError:
        return "unknown"


@app.context_processor
def inject_data_version():
    return {"data_version": get_data_version()}


@app.route("/")
def index():
    return render_template(
        "index.html",
        leaf_counts=quick_option_leaf_counts(),
        lotus_available=lotus_backgrounds.available(),
    )


@app.route("/submission", methods=["GET", "POST"])
def submission():
    if request.method == "POST":
        study_set = request.form.get("study_set")
        session["study_set"] = study_set  # Store the study set in session
        classification = request.form.get("classification")
        if classification:
            session["classification"] = (
                classification  # Store classification in session
            )
        smiles_option = request.form.get("smiles_option")
        session["smiles_option"] = smiles_option  # Store smiles option in session
        background = request.form.get("background")
        # Store user's preference for expanding the human background (checkbox)
        expand_background = bool(request.form.get("expand_background"))
        session["expand_background"] = expand_background
        # Leaves or metabolites ("entries"); metabolites only with an own
        # background and without weights (see count_mode).
        session["count"] = request.form.get("count") or "leaves"
        if background == "own":
            return _submit_own_background()
        # Catch an unavailable background here, before the analysis runs.
        problem = _background_problem(background)
        if problem:
            return _render_background_unavailable(problem)
        session["background"] = background  # Store background in session

        # The submit page carries the pruning and correction options too
        # (collapsed under "Advanced options", with looping pruning and
        # Benjamini-Hochberg preselected), so one click runs the analysis.
        return run_analysis()

    return redirect(url_for("index"))


def _submit_own_background():
    """Start building the user's background, then run the analysis on it.

    A short list (or one the LOTUS cache covers) is ready within a few
    seconds and the analysis runs straight away; otherwise a progress page
    polls the build and then posts the same form to /run_analysis.
    """
    try:
        entries, uploaded = _own_entries_from_request()
    except ValueError as err:
        return _render_background_unavailable(
            {"label": OWN_LABEL.lower(), "reason": str(err), "own": True},
        )
    token, future = start_own_background(entries, uploaded)
    session["background"] = OWN_PREFIX + token
    if future is not None:
        try:
            future.result(timeout=OWN_WAIT_SECONDS)
        except FutureTimeout:
            fields = [
                (key, OWN_PREFIX + token if key == "background" else value)
                for key, value in request.form.items(multi=True)
                if key not in ("own_background_text", "study_set")
            ]
            return render_template(
                "building_background.html",
                token=token,
                fields=fields,
                state=own_background_state(token),
            )
    problem = _background_problem(session["background"])
    if problem:
        return _render_background_unavailable(problem)
    return run_analysis()


def _split_entries(line):
    """Split a study-set line into entries on whitespace and commas.

    Commas separate entries, but an InChI also contains them, so comma-splitting is
    applied only to tokens that aren't InChIs -- a plain ``[\\s,]+`` split shatters
    one InChI into six entries. An InChI never contains whitespace, so this leaves it
    intact; the cost is that InChI entries must be whitespace- or newline-separated
    rather than comma-separated.
    """
    entries = []
    for token in line.split():
        if token.startswith("InChI="):
            entries.append(token)
        else:
            entries.extend(part for part in token.split(",") if part)
    return entries


def _line_weight(parts):
    """The weight of a ``<id> <weight>`` study-set line, or None if there isn't one.

    A bare number is a valid ChEBI ID, so a line of two of them (``17079 17080``,
    or ``17079, 17080``) is two IDs rather than an ID and a weight. A second token
    only counts as a weight when the line says so unambiguously: either the first
    token carries a CHEBI prefix, or the weight isn't a whole number.
    """
    if len(parts) < 2:
        return None
    try:
        weight = float(parts[1])
    except ValueError:
        return None
    if parts[0].isdigit() and parts[1].isdigit():
        return None
    return weight


# Used in run_analysis route to parse user input
def parse_studyset(studyset: str):
    # Remove surrounding quotes if present
    studyset = studyset.strip()

    studyset_list = []
    weights_dict = {}
    unresolved_smiles = []
    ambiguous_smiles_matches = []
    unrecognised_entries = []
    # Structures Chebifier couldn't look up, kept apart from unresolved_smiles
    # (genuinely no ChEBI match) because the advice to the user differs: an
    # unreachable service is worth retrying, an error response usually isn't.
    lookup_unreachable_entries = []
    lookup_error_entries = []
    # Structures whose predicted parents were (partly) too general to expand.
    too_general_parent_matches = []
    # Every submitted entry with the ChEBI IDs it resolved to (none if it was
    # rejected), so the results page can count how many were analysed.
    submitted_entries = []

    def diagnostics():
        return {
            "unresolved_smiles": unresolved_smiles,
            "ambiguous_smiles_matches": ambiguous_smiles_matches,
            "unrecognised_entries": unrecognised_entries,
            "lookup_unreachable_entries": lookup_unreachable_entries,
            "lookup_error_entries": lookup_error_entries,
            "too_general_parent_matches": too_general_parent_matches,
            "submitted_entries": submitted_entries,
        }

    if not studyset:
        return studyset_list, weights_dict, diagnostics()

    def normalize_id(raw_id: str) -> str:
        """Fold the ChEBI ID spellings users type into the single CHEBI_12345 form.

        The analysis functions normalize to full IRIs themselves (see
        chebin.calculations.fishers_calculations.normalize_id), so this only has
        to make the ID recognisable to them; anything that isn't a ChEBI ID is
        passed through for them to reject.
        """
        curie = to_chebi_curie(raw_id)
        if curie is not None:
            return curie.replace(":", "_")
        value = raw_id.strip().replace('"', "")
        if value.startswith(("http://", "https://")):
            return value
        return value.replace(":", "_")

    def record_ambiguous(smiles, ambiguous_match):
        if ambiguous_match is None:
            return
        chosen, all_ids = ambiguous_match
        ambiguous_smiles_matches.append(
            {
                "smiles": smiles,
                "chosen": chosen,
                "alternatives": [cid for cid in all_ids if cid != chosen],
            },
        )

    use_parents = session.get("smiles_option") == "use_parents"
    # How the last structure resolve_structure handled was linked ("exact",
    # "stereoisomers", "predicted_parents" or None), so its entry can record it.
    last_match_type = [None]

    def resolve_structure(entry):
        """Resolve one SMILES/InChI entry, recording why it failed if it did.

        An entry RDKit can't read is a typo rather than a gap in ChEBI, so it is
        reported separately from a valid structure ChEBI simply doesn't have.
        """
        (
            chebi_ids,
            was_resolved,
            ambiguous_match,
            failure_reason,
            too_general,
            match_type,
        ) = convert_smiles_to_chebi(
            entry,
            use_parents=use_parents,
            return_match_type=True,
        )
        last_match_type[0] = match_type
        if too_general:
            too_general_parent_matches.append(
                {
                    "smiles": entry,
                    "skipped": too_general,
                    "used": chebi_ids,
                },
            )
        if not was_resolved:
            if failure_reason == "invalid_structure":
                unrecognised_entries.append(entry)
            elif failure_reason == "lookup_unreachable":
                lookup_unreachable_entries.append(entry)
            elif failure_reason == "lookup_error":
                lookup_error_entries.append(entry)
            elif failure_reason != "parents_too_general":
                # A structure whose parents were all too general is reported in
                # too_general_parent_matches, not as having no ChEBI match.
                unresolved_smiles.append(entry)
        record_ambiguous(entry, ambiguous_match)
        return chebi_ids

    def resolve_identifier(entry):
        """Normalize a non-structure entry, or None if it isn't an identifier.

        normalize_id passes anything unrecognised straight through, which used to
        put junk into the study set to be dropped silently downstream; returning
        None instead lets the caller report it back to the user.
        """
        if to_chebi_curie(entry) is None and not entry.startswith(
            ("http://", "https://"),
        ):
            unrecognised_entries.append(entry)
            return None
        return normalize_id(entry)

    # Split by lines first to support optional weights per line
    for line in studyset.splitlines():
        line = line.strip()
        if not line:
            continue

        # Fold "CHEBI ID: 17079" and friends into "CHEBI:17079" first: the split
        # below would otherwise scatter one ID across several tokens.
        line = collapse_chebi_prefixes(line)

        parts = _split_entries(line)

        weight = _line_weight(parts)
        if weight is not None:
            # A class can arrive more than once (typed twice, or a parent predicted
            # for several structures); the highest weight wins, as it does when
            # overlapping classes propagate weights to a shared leaf.
            if is_smiles(parts[0]):
                # Apply the same weight to all resulting ChEBI IDs
                class_ids = [normalize_id(cid) for cid in resolve_structure(parts[0])]
                linked_via = last_match_type[0]
            else:
                class_id = resolve_identifier(parts[0])
                class_ids = [class_id] if class_id is not None else []
                linked_via = "id" if class_ids else None
            submitted_entries.append(
                {"entry": parts[0], "ids": class_ids, "linked_via": linked_via},
            )
            for class_id in class_ids:
                studyset_list.append(class_id)
                weights_dict[class_id] = max(
                    weight,
                    weights_dict.get(class_id, weight),
                )
            continue

        # Fallback: treat all parts as IDs without weights
        for part in parts:
            if is_smiles(part):
                class_ids = [normalize_id(cid) for cid in resolve_structure(part)]
                linked_via = last_match_type[0]
            else:
                class_id = resolve_identifier(part)
                class_ids = [class_id] if class_id is not None else []
                linked_via = "id" if class_ids else None
            submitted_entries.append(
                {"entry": part, "ids": class_ids, "linked_via": linked_via},
            )
            studyset_list.extend(class_ids)

    return studyset_list, weights_dict, diagnostics()


def study_set_breakdown(submitted_entries, results):
    """How many of the study set's leaves each submitted entry was linked to.

    Per entry as typed, so a structure linked to several ChEBI IDs (its
    stereoisomers or predicted parents) is one entry. Returns "study_set" (rows
    from input_breakdown, the most leaves first) and "study_set_csv_lines" (the
    "# " lines for the CSV download).
    """
    rows_by_id = {row["input"]: row for row in results.get("study_set_inputs", [])}
    entries = []
    for item in submitted_entries:
        rows = [
            rows_by_id[curie]
            for curie in dict.fromkeys(to_chebi_curie(cid) for cid in item["ids"])
            if curie in rows_by_id
        ]
        if not rows:
            continue
        typed_id = to_chebi_curie(item["entry"])
        if len(rows) == 1 and rows[0]["input"] == typed_id:
            entries.append({**rows[0], "entry": None})
        else:
            entries.append(
                {
                    "entry": item["entry"],
                    "linked_to": [(row["input"], row["name"]) for row in rows],
                    "leaves": set().union(*(row["leaves"] for row in rows)),
                },
            )
    breakdown = {
        "study_set_inputs": input_breakdown(
            entries,
            len(results.get("study_set", [])),
            # Counting metabolites, an entry counts once.
            warn=not results.get("entry_counting"),
        ),
        "study_set": results.get("study_set", []),
    }
    return {
        "study_set": breakdown["study_set_inputs"],
        "study_set_csv_lines": study_set_header_lines(breakdown),
    }


def summarise_entries(submitted_entries, results):
    """Count the submitted entries that were and weren't analysed.

    An entry (a ChEBI ID, SMILES or InChI as typed) is analysed if at least one
    ChEBI ID it resolved to was linked to an analysed leaf. It isn't if it was
    rejected before the analysis (no IDs), or if every ID it resolved to is in
    the analysis' unlinked_inputs (see chebin.calculations.input_report).
    """
    unlinked = {item["input"] for item in results.get("unlinked_inputs", [])}
    unique = {item["entry"]: item for item in submitted_entries}
    analysed = [
        item
        for item in unique.values()
        if any(to_chebi_curie(cid) not in unlinked for cid in item["ids"])
    ]
    return {
        "submitted": len(unique),
        "analysed": len(analysed),
        # The analysed entries with how many leaves each was linked to.
        **study_set_breakdown(unique.values(), results),
        "not_analysed": len(unique) - len(analysed),
        # Structures without a ChEBI entry of their own, analysed through the
        # parent classes Chebifier predicted for them.
        "via_predicted_parents": sum(
            1 for item in analysed if item.get("linked_via") == "predicted_parents"
        ),
        # Structures without stereochemistry, analysed through their ChEBI
        # stereoisomers (the skeleton match).
        "via_stereoisomers": sum(
            1 for item in analysed if item.get("linked_via") == "stereoisomers"
        ),
    }


def count_mode(background, weights_dict):
    """What the Fisher test counts: "entries" (metabolites) only when chosen,
    with an own background and without weights; "leaves" otherwise."""
    wanted = session.get("count", "leaves")
    if wanted == "entries" and is_own_background(background) and not weights_dict:
        return "entries"
    return "leaves"


def count_studyset(count, studyset_list, smiles_diagnostics):
    """The study set as the analysis takes it: one ID list per entry for "entries"."""
    if count != "entries":
        return studyset_list
    return [
        item["ids"] for item in smiles_diagnostics["submitted_entries"] if item["ids"]
    ]


def map_p_value_correction_method(method_name):
    if method_name == "bonferroni":
        return True, False
    elif method_name == "benjamini_hochberg":
        return False, True
    else:
        return False, False  # No correction method selected


@app.route("/run_analysis", methods=["GET", "POST"])
# option to choose pruning methods
def run_analysis():
    # Cleanup old graph files
    cleanup_old_graph_files(max_age_hours=24)
    cleanup_old_own_backgrounds()

    # Generate or retrieve session ID
    if "session_id" not in session:
        session["session_id"] = str(uuid.uuid4())

    raw_studyset = session.get("study_set")
    if not raw_studyset:
        return redirect(url_for("index"))
    # The Settings form on the graph page can change how unmapped structures
    # are handled; it used to be sent but ignored.
    if request.form.get("smiles_option"):
        session["smiles_option"] = request.form["smiles_option"]
    # Convert multi-line or comma-separated input into a list
    studyset_list, weights_dict, smiles_diagnostics = parse_studyset(raw_studyset)

    # Auto-scale weights if present (only scales up if max < 1000)
    # if weights_dict:
    #     weights_dict = auto_scale_weights(weights_dict, target_max=1000)

    session["weights_dict"] = weights_dict

    # Get classification from form (allow changing it during re-run)
    classification = request.form.get("classification")
    if classification:
        session["classification"] = classification

    # Get background from form (allow changing it during re-run)
    background_from_form = request.form.get("background")
    # "own" is only the start-page choice; the background itself is own:<token>.
    if background_from_form and background_from_form != "own":
        # Same guard as in submission(), for the re-run form on the graph page.
        problem = _background_problem(background_from_form)
        if problem:
            return _render_background_unavailable(problem)
        session["background"] = background_from_form

    if request.form.get("count") in ("leaves", "entries"):
        session["count"] = request.form["count"]

    # Get expand_background from form (allow changing it during re-run)
    if request.method == "POST" and "expand_background" in request.form:
        session["expand_background"] = bool(request.form.get("expand_background"))

    # Keep the correction selection stable across re-runs.
    # Benjamini-Hochberg is the default whenever no choice has been made yet.
    previous_correction = session.get(
        "correction_method",
        {
            "bonferroni_correct": False,
            "benjamini_hochberg_correct": True,
        },
    )
    method = request.form.get("p_value_correction_method")
    if method:
        bonferroni_correct, benjamini_hochberg_correct = map_p_value_correction_method(
            method,
        )
    else:
        bonferroni_correct = previous_correction.get("bonferroni_correct", False)
        benjamini_hochberg_correct = previous_correction.get(
            "benjamini_hochberg_correct",
            True,
        )

    session["correction_method"] = {
        "bonferroni_correct": bonferroni_correct,
        "benjamini_hochberg_correct": benjamini_hochberg_correct,
    }
    # The plain enrichment strategy takes the method by name; it used to ignore
    # the user's choice and always apply Benjamini-Hochberg.
    correction_method = correction_method_from_flags(
        bonferroni_correct,
        benjamini_hochberg_correct,
    )

    background = session.get("background")
    count = count_mode(background, weights_dict)

    if request.form.get("scoring") in SCORING_METHODS:
        session["scoring"] = request.form["scoring"]
    # elim is not available for weighted study sets.
    scoring = (
        "elim" if session.get("scoring") == "elim" and not weights_dict else "classic"
    )
    session["scoring_used"] = scoring

    # Looping pruning is the default when no choice was sent.
    looping_prune_method = request.form.get("looping_prune_method") or "plain_enrich"

    if looping_prune_method == "no_loop_prune":
        # User chose no looping pruning, proceed to other pruning options
        pass
    elif looping_prune_method == "plain_enrich":
        if background == "full":
            # Use weighted analysis if weights are present, otherwise use standard analysis
            if weights_dict:
                results, pruned_G = (
                    run_weighted_enrichment_analysis_plain_enrich_pruning_strategy(
                        weights_dict,
                        classification=session.get("classification") or "structural",
                        correction_method=correction_method,
                    )
                )
            else:
                results, pruned_G = (
                    run_enrichment_analysis_plain_enrich_pruning_strategy(
                        studyset_list,
                        classification=session.get("classification") or "structural",
                        correction_method=correction_method,
                        scoring=scoring,
                    )
                )
            # Save JSON representation of pruned_G in session for graph visualization
            graph_json_file = f"website/static/data/graph_{session['session_id']}.json"
            graph_to_cytoscape_json(pruned_G, graph_json_file, results)
            session["graph_file"] = f"graph_{session['session_id']}.json"

            session["pruning"] = {
                "method": "plain_enrich",
            }

            session.update(smiles_diagnostics)

            return render_template(
                "graph.html",
                **_graph_page_context(),
                results=results,
                entry_summary=summarise_entries(
                    smiles_diagnostics["submitted_entries"],
                    results,
                ),
                graph_json_file=graph_json_file,
                **smiles_diagnostics,
                smiles_option=session.get("smiles_option"),
                expand_background=session.get("expand_background", True),
                background=session.get("background", "full"),
            )

        elif is_restricted(background):
            if weights_dict:
                (
                    results,
                    pruned_G,
                    leaves_to_expand_background,
                    parents_to_expand_background,
                ) = run_weighted_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
                    weights_dict,
                    classification=session.get("classification") or "structural",
                    correction_method=correction_method,
                    narrow_background_leaves_json=narrow_background_json(background),
                    expand_background=session.get("expand_background", True),
                )
            else:
                (
                    results,
                    pruned_G,
                    leaves_to_expand_background,
                    parents_to_expand_background,
                ) = run_narrow_background_enrichment_analysis_plain_enrich_pruning_strategy(
                    count_studyset(count, studyset_list, smiles_diagnostics),
                    classification=session.get("classification") or "structural",
                    correction_method=correction_method,
                    narrow_background_leaves_json=narrow_background_json(background),
                    expand_background=session.get("expand_background", True),
                    count=count,
                    scoring=scoring,
                )

            graph_json_file = f"website/static/data/graph_{session['session_id']}.json"
            graph_to_cytoscape_json(pruned_G, graph_json_file, results)
            session["graph_file"] = f"graph_{session['session_id']}.json"

            session["pruning"] = {
                "method": "plain_enrich",
            }

            session.update(smiles_diagnostics)

            return render_template(
                "graph.html",
                **_graph_page_context(),
                results=results,
                entry_summary=summarise_entries(
                    smiles_diagnostics["submitted_entries"],
                    results,
                ),
                graph_json_file=graph_json_file,
                **smiles_diagnostics,
                smiles_option=session.get("smiles_option"),
                leaves_to_expand_background=leaves_to_expand_background,
                parents_to_expand_background=parents_to_expand_background,
                expand_background=session.get("expand_background", True),
                background=session.get("background", "full"),
            )

    # PRUNING OPTIONS
    root_children_prune = request.form.get("root_children_prune") == "true"
    levels = int(request.form.get("levels", 2))

    linear_branch_prune = request.form.get("linear_branch_prune") == "true"
    linear_branch_n = int(request.form.get("linear_branch_n", 2))

    high_p_value_prune = request.form.get("high_p_value_prune") == "true"
    form_threshold = request.form.get("p_value_threshold")
    p_value_threshold = default_p_value_threshold(
        scoring,
        float(form_threshold) if form_threshold else None,
    )

    zero_degree_prune = request.form.get("zero_degree_prune") == "true"

    background = session.get("background")

    # Initialize expanded leaves/parents tracking (for restricted backgrounds)
    leaves_to_expand_background = set()
    parents_to_expand_background = set()

    # Use weighted analysis if weights are present, otherwise use standard analysis
    if weights_dict:
        if is_restricted(background):
            (
                results,
                pruned_G,
                leaves_to_expand_background,
                parents_to_expand_background,
            ) = run_weighted_narrow_background_enrichment_analysis(
                weights_dict,
                levels=levels,
                n=linear_branch_n,
                p_value_threshold=p_value_threshold,
                classification=session.get("classification") or "structural",
                root_children_prune=root_children_prune,
                linear_branch_prune=linear_branch_prune,
                high_p_value_prune=high_p_value_prune,
                zero_degree_prune=zero_degree_prune,
                bonferroni_correct=bonferroni_correct,
                benjamini_hochberg_correct=benjamini_hochberg_correct,
                narrow_background_leaves_json=narrow_background_json(background),
                expand_background=session.get("expand_background", True),
            )
        else:
            results, pruned_G = run_weighted_enrichment_analysis(
                weights_dict,
                levels=levels,
                n=linear_branch_n,
                p_value_threshold=p_value_threshold,
                classification=session.get("classification") or "structural",
                root_children_prune=root_children_prune,
                linear_branch_prune=linear_branch_prune,
                high_p_value_prune=high_p_value_prune,
                zero_degree_prune=zero_degree_prune,
                bonferroni_correct=bonferroni_correct,
                benjamini_hochberg_correct=benjamini_hochberg_correct,
            )
    else:
        if is_restricted(background):
            (
                results,
                pruned_G,
                leaves_to_expand_background,
                parents_to_expand_background,
            ) = run_narrow_background_enrichment_analysis(
                count_studyset(count, studyset_list, smiles_diagnostics),
                count=count,
                bonferroni_correct=bonferroni_correct,
                benjamini_hochberg_correct=benjamini_hochberg_correct,
                root_children_prune=root_children_prune,
                levels=levels,
                linear_branch_prune=linear_branch_prune,
                n=linear_branch_n,
                high_p_value_prune=high_p_value_prune,
                p_value_threshold=p_value_threshold,
                zero_degree_prune=zero_degree_prune,
                classification=session.get("classification") or "structural",
                narrow_background_leaves_json=narrow_background_json(background),
                expand_background=session.get("expand_background", True),
                scoring=scoring,
            )
        else:
            results, pruned_G = run_enrichment_analysis(
                studyset_list,
                bonferroni_correct=bonferroni_correct,
                benjamini_hochberg_correct=benjamini_hochberg_correct,
                root_children_prune=root_children_prune,
                levels=levels,
                linear_branch_prune=linear_branch_prune,
                n=linear_branch_n,
                high_p_value_prune=high_p_value_prune,
                p_value_threshold=p_value_threshold,
                zero_degree_prune=zero_degree_prune,
                classification=session.get("classification") or "structural",
                scoring=scoring,
            )

    # Save JSON representation of pruned_G in session for graph visualization
    graph_json_file = f"website/static/data/graph_{session['session_id']}.json"
    graph_to_cytoscape_json(pruned_G, graph_json_file, results)
    session["graph_file"] = f"graph_{session['session_id']}.json"

    session["pruning"] = {
        "method": "custom",
        "root_children_prune": root_children_prune,
        "levels": levels,
        "linear_branch_prune": linear_branch_prune,
        "linear_branch_n": linear_branch_n,
        "high_p_value_prune": high_p_value_prune,
        "p_value_threshold": p_value_threshold,
        "zero_degree_prune": zero_degree_prune,
    }

    session.update(smiles_diagnostics)

    return render_template(
        "graph.html",
        **_graph_page_context(),
        results=results,
        entry_summary=summarise_entries(
            smiles_diagnostics["submitted_entries"],
            results,
        ),
        graph_json_file=graph_json_file,
        **smiles_diagnostics,
        smiles_option=session.get("smiles_option"),
        leaves_to_expand_background=leaves_to_expand_background,
        parents_to_expand_background=parents_to_expand_background,
        expand_background=session.get("expand_background", True),
        background=session.get("background", "full"),
    )


def _graph_page_context():
    """What graph.html needs besides the results: graph file and current settings."""
    session_id = session.get("session_id")
    return {
        "graph_file": f"graph_{session_id}.json" if session_id else "graph.json",
        "pruning": session.get("pruning", {}),
        "correction_method": session.get(
            "correction_method",
            {"bonferroni_correct": False, "benjamini_hochberg_correct": True},
        ),
        "classification": session.get("classification", "structural"),
        "background_info": background_info(session.get("background", "full")),
        "leaf_counts": quick_option_leaf_counts(),
        "lotus_available": lotus_backgrounds.available(),
        "count": session.get("count", "leaves"),
        "has_weights": bool(session.get("weights_dict")),
        # The choice in the form, and what the last run used (classic with weights).
        "scoring": session.get("scoring", "classic"),
        "scoring_requested": session.get("scoring", "classic"),
        "p_threshold_default": default_p_value_threshold(
            session.get("scoring_used", "classic"),
            None,
        ),
    }


@app.route("/graph")
def graph():
    """The graph of the last run, without the results table (kept for old links).

    Running an analysis renders graph.html itself, with the table in a second tab.
    """
    return render_template(
        "graph.html",
        **_graph_page_context(),
        background=session.get("background", "full"),
        smiles_option=session.get("smiles_option"),
        expand_background=session.get("expand_background", True),
    )


if __name__ == "__main__":
    app.run(debug=True)
