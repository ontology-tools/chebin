"""SMILES -> ChEBI ID resolution.

Shared by the ``_from_smiles`` enrichment wrappers (:mod:`chebin.calculations.fishers_calculations`,
:mod:`chebin.calculations.weighted_calculations`,
:mod:`chebin.preparing_data.wikidata.narrow_background_fishers`) and the website, so there's
one implementation of the lookup cascade instead of one per caller.
"""

from __future__ import annotations

import csv
import re

import requests
from rdkit import Chem
from rdkit.Chem import inchi

from chebin.calculations.chebi_ids import looks_like_chebi_id, to_chebi_curie
from chebin.calculations.log_utils import preview
from chebin.calculations.predicted_parents import (
    STUDY_SET_LEAF_LIMIT,
    select_expandable_parents,
)
from chebin.config import require_data_path
from chebin.preparing_data.skeleton_match import (
    load_skeleton_index,
    skeleton_match,
)

#: Local table asserting SMILES/InChIKey -> ChEBI ID for removed leaf classes, relative
#: to the data folder (see chebin.config).
SMILES_INCHIKEY_LOOKUP_CSV = "removed_leaf_classes_with_inchikeys.csv"

CHEBIFIER_DETAILS_URL = "https://chebifier.hastingslab.org/api/details"
CHEBIFIER_CLASSIFY_URL = "https://chebifier.hastingslab.org/api/classify"

#: Model used to predict parent classes. An alias Chebifier resolves server-side,
#: so predictions can change without notice if it is repointed; the previous
#: "ELECTRA (ChEBI50-3STAR)" was withdrawn (HTTP 400) as of 2026-10.
CHEBIFIER_CLASSIFY_MODEL = "best_model"

#: (connect, read) timeouts for the Chebifier calls, so a hung service can't stall
#: a web request indefinitely.
CHEBIFIER_TIMEOUT = (5, 30)


def _post_chebifier_json(url, payload, label):
    """POST to Chebifier and return (decoded JSON, None), or (None, failure_reason).

    failure_reason tells apart a service that couldn't be reached at all
    (``"lookup_unreachable"``: connection error or timeout, worth retrying later)
    from one that answered but unusably (``"lookup_error"``: an error status or a
    non-JSON body, which a retry won't fix -- e.g. a 400 for a model name it no
    longer knows, or the 502 HTML page it sends for some malformed structures).
    Decoding is guarded as well as the request itself, so the caller can report
    the entry as unresolved instead of raising.
    """
    response = None
    try:
        response = requests.post(url, json=payload, timeout=CHEBIFIER_TIMEOUT)
        response.raise_for_status()
        return response.json(), None
    except Exception as error:  # noqa: BLE001
        print(f"Warning: Chebifier {label} lookup failed: {error}")
        if response is not None:
            print(f"{label} response content: {preview(response.content)}")
        if isinstance(error, (requests.ConnectionError, requests.Timeout)):
            return None, "lookup_unreachable"
        return None, "lookup_error"


def _clean_lookup_value(value):
    if value is None:
        return ""
    return str(value).strip().strip('"')


def _normalize_chebi_id(raw_value):
    value = _clean_lookup_value(raw_value)
    if not value:
        return ""

    curie = to_chebi_curie(value)
    if curie is not None:
        return curie.replace(":", "_", 1)

    return value


def _chebi_sort_key(chebi_id):
    """Numeric sort key for 'CHEBI_12345' ids, so collision tie-breaks are by
    ChEBI ID number rather than CSV row order (which is incidental).
    """
    try:
        return int(chebi_id.rsplit("_", 1)[-1])
    except (ValueError, AttributeError):
        return float("inf")


def _resolve_lookup_collisions(candidates, label):
    """Pick a deterministic winner (lowest ChEBI ID) for each key asserted by more
    than one ChEBI term, and return both the winner map and a {key: [all_ids]} map
    of only the keys that actually collided, so callers can surface the ones that
    were dropped. Logs a single summary line rather than one line per collision,
    since this table has thousands of them; per-match ambiguity is surfaced to end
    users via the ambiguous_matches returned by smiles_list_to_studyset /
    smiles_weights_to_chebi_weights instead.
    """
    resolved = {}
    collisions = {}
    for key, chebi_ids in candidates.items():
        ordered = sorted(chebi_ids, key=_chebi_sort_key)
        resolved[key] = ordered[0]
        if len(ordered) > 1:
            collisions[key] = ordered
    if collisions:
        print(
            f"Warning: {len(collisions)} distinct {label} values in {SMILES_INCHIKEY_LOOKUP_CSV} "
            f"are each asserted by more than one ChEBI term; using the lowest ChEBI ID "
            f"as a deterministic tie-break for each.",
        )
    return resolved, collisions


def _load_local_smiles_and_inchikey_maps():
    smiles_candidates = {}
    inchikey_candidates = {}

    lookup_file = require_data_path(SMILES_INCHIKEY_LOOKUP_CSV)
    with open(lookup_file, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []

        smiles_column = None
        inchikey_column = None
        iri_column = None

        for candidate in ("SMILES", "smiles"):
            if candidate in fieldnames:
                smiles_column = candidate
                break

        for candidate in ("InChIKey", "InChIkey", "inchikey", "InChIKEY"):
            if candidate in fieldnames:
                inchikey_column = candidate
                break

        for candidate in ("IRI", "iri"):
            if candidate in fieldnames:
                iri_column = candidate
                break

        if smiles_column is None or iri_column is None:
            raise KeyError(
                f"{lookup_file} must contain SMILES and IRI columns to build local lookup maps",
            )

        for row in reader:
            chebi_id = _normalize_chebi_id(row.get(iri_column))
            smiles = _clean_lookup_value(row.get(smiles_column))
            inchikey_value = (
                _clean_lookup_value(row.get(inchikey_column)) if inchikey_column else ""
            )

            if smiles:
                ids = smiles_candidates.setdefault(smiles, [])
                if chebi_id not in ids:
                    ids.append(chebi_id)
            if inchikey_value:
                inchikey_key = inchikey_value.upper()
                ids = inchikey_candidates.setdefault(inchikey_key, [])
                if chebi_id not in ids:
                    ids.append(chebi_id)

    smiles_to_chebi, smiles_collisions = _resolve_lookup_collisions(
        smiles_candidates,
        "SMILES",
    )
    inchikey_to_chebi, inchikey_collisions = _resolve_lookup_collisions(
        inchikey_candidates,
        "InChIKey",
    )

    return smiles_to_chebi, inchikey_to_chebi, smiles_collisions, inchikey_collisions


_local_maps = None


def _get_local_maps():
    """Lazily load and memoize the local SMILES/InChIKey -> ChEBI lookup tables.

    Loaded on first use rather than at import time, so importing this module doesn't
    require the data folder to be configured yet (see chebin.config.set_data_dir).
    """
    global _local_maps
    if _local_maps is None:
        _local_maps = _load_local_smiles_and_inchikey_maps()
    return _local_maps


_skeleton_index = None


def _get_skeleton_index():
    """Lazily load the skeleton index (same leaf table as the local maps)."""
    global _skeleton_index
    if _skeleton_index is None:
        _skeleton_index = load_skeleton_index(
            require_data_path(SMILES_INCHIKEY_LOOKUP_CSV),
        )
    return _skeleton_index


def convert_smiles_to_chebi(smiles_string, use_parents=False, return_match_type=False):
    """Convert a single SMILES or InChI string to ChEBI IDs.

    An ``InChI=``-prefixed input is parsed with RDKit's InChI reader; every lookup
    after that keys off the parsed molecule, so both input forms share one cascade.
    A bare InChIKey is not accepted -- it's a hash with no recoverable structure.

    Returns (chebi_ids_list, was_resolved, ambiguous_match, failure_reason,
    too_general_parents), plus match_type when return_match_type is set.
    ambiguous_match is None unless the matched SMILES/InChIKey is asserted by more
    than one ChEBI term in the local lookup table, in which case it's
    (chosen_chebi_id, all_chebi_ids) so the caller can surface the ambiguity to the
    user.

    failure_reason is None when the input resolved, and otherwise says why it did
    not, so callers can tell the cases apart for the user:

    - ``"invalid_structure"``: RDKit could not read the input as a molecule at all,
      so it's a typo rather than a gap in ChEBI. No remote call is made for these.
    - ``"no_chebi_match"``: a valid structure with no ChEBI entry (and no predicted
      parents, when use_parents is set).
    - ``"lookup_unreachable"``: Chebifier could not be reached (connection error
      or timeout), so trying again later may well work.
    - ``"lookup_error"``: Chebifier was reached but answered with an error or an
      unusable response, so a retry is unlikely to help.

    - ``"parents_too_general"``: parents were predicted, but together they
      have more leaves than the expansion limit (see too_general_parents).

    In both lookup cases the structure may well be fine, so it must not be
    reported as invalid.

    match_type (only returned when return_match_type is True) says how the input
    was linked: ``"exact"`` for its own ChEBI entry, ``"stereoisomers"`` for
    the skeleton match, ``"predicted_parents"`` for Chebifier's predicted parent
    classes, or None if it wasn't linked.

    use_parents: if no direct ChEBI ID can be found (local table or remote
    lookup), first try the skeleton match: a structure without stereochemistry
    (InChIKey middle block ``UHFFFAOYSA``) is linked to its ChEBI stereoisomers
    (see :mod:`chebin.preparing_data.skeleton_match`), as when the restricted
    backgrounds are built. Otherwise fall back to a remote classification call
    and use its direct parent ChEBI IDs instead of leaving the SMILES
    unresolved. As when the
    restricted backgrounds are built (see :mod:`chebin.calculations.predicted_parents`),
    only the deepest predicted parents are used, and if together they have
    more than STUDY_SET_LEAF_LIMIT leaves, none is used: they are all listed
    in too_general_parents and the structure is left out.
    """
    (
        local_smiles_to_chebi,
        local_inchikey_to_chebi,
        local_smiles_collisions,
        local_inchikey_collisions,
    ) = _get_local_maps()

    chebi_ids = []
    was_resolved = False
    ambiguous_match = None
    too_general_parents = []
    match_type = None

    def finish(failure_reason):
        result = (
            chebi_ids,
            was_resolved,
            ambiguous_match,
            failure_reason,
            too_general_parents,
        )
        return (*result, match_type) if return_match_type else result

    cleaned_smiles = _clean_lookup_value(smiles_string)
    is_inchi = cleaned_smiles.startswith("InChI=")
    try:
        mol = (
            Chem.MolFromInchi(cleaned_smiles)
            if is_inchi
            else Chem.MolFromSmiles(cleaned_smiles)
        )
    except Exception as error:  # noqa: BLE001
        print(
            f"Warning: failed to parse {'InChI' if is_inchi else 'SMILES'} "
            f"{cleaned_smiles}: {error}",
        )
        mol = None
    canonical_smiles = Chem.MolToSmiles(mol) if mol is not None else None

    # First try a direct SMILES lookup against the local leaf-class table, comparing
    # canonical forms so the match doesn't depend on how either SMILES was written.
    lookup_key = canonical_smiles or cleaned_smiles
    local_chebi_id = local_smiles_to_chebi.get(lookup_key)
    if local_chebi_id:
        chosen_id = local_chebi_id.replace("_", ":", 1)
        chebi_ids.append(chosen_id)
        was_resolved = True
        if lookup_key in local_smiles_collisions:
            ambiguous_match = (
                chosen_id,
                [
                    candidate.replace("_", ":", 1)
                    for candidate in local_smiles_collisions[lookup_key]
                ],
            )
        print(
            f"Found local ChEBI ID from exact SMILES match: {chosen_id} for SMILES {cleaned_smiles}",
        )
        match_type = "exact"
        return finish(None)

    # If no direct SMILES match exists, try InChIKey -> ChEBI using RDKit to compute
    # the InChIKey for the submitted SMILES.
    user_inchikey = None
    try:
        if mol is not None:
            user_inchikey = inchi.MolToInchiKey(mol).upper()
            local_chebi_id = local_inchikey_to_chebi.get(user_inchikey)
            if local_chebi_id:
                chosen_id = local_chebi_id.replace("_", ":", 1)
                chebi_ids.append(chosen_id)
                was_resolved = True
                if user_inchikey in local_inchikey_collisions:
                    ambiguous_match = (
                        chosen_id,
                        [
                            candidate.replace("_", ":", 1)
                            for candidate in local_inchikey_collisions[user_inchikey]
                        ],
                    )
                print(
                    f"Found local ChEBI ID from InChIKey match: {chosen_id} "
                    f"for SMILES {cleaned_smiles} (InChIKey {user_inchikey})",
                )
                match_type = "exact"
                return finish(None)
    except Exception as error:  # noqa: BLE001
        print(
            f"Warning: failed to compute InChIKey for SMILES {cleaned_smiles}: {error}",
        )

    # Anything RDKit couldn't read is a typo, not a gap in ChEBI, so stop here: the
    # remote lookups take SMILES and have nothing to offer an unparsable string.
    # Checked after the local tables so a tabled-but-odd string can still match.
    if mol is None:
        print(
            f"Could not read {'InChI' if is_inchi else 'SMILES'} {cleaned_smiles} "
            f"as a chemical structure, excluding from analysis.",
        )
        return finish("invalid_structure")

    # Get details from ChEBI lookup to check for a direct match to a ChEBI ID.
    # The remote API only accepts SMILES, so an InChI input has to go over the wire
    # as the SMILES RDKit parsed it into.
    details, lookup_failure = _post_chebifier_json(
        CHEBIFIER_DETAILS_URL,
        {
            "type": "type",
            "smiles": canonical_smiles or cleaned_smiles,
            "selectedModels": {
                "ChEBI Lookup": True,
            },
        },
        "details",
    )
    if details is None:
        return finish(lookup_failure)

    lookup_model = details.get("models", {}).get("ChEBI Lookup", {})

    # Prefer the API's structured chebi_ids list, falling back to pulling the IDs
    # out of the human-readable highlights text (as of 2026-08 the API's chebi_ids
    # field isn't reliably populated, so this fallback is load-bearing).
    lookup_ids = lookup_model.get("chebi_ids")
    if not lookup_ids:
        lookup_infotext = lookup_model.get("highlights", [])
        if lookup_infotext:
            lookup_ids = re.findall(r"CHEBI:(\d+)", lookup_infotext[0][1])

    if lookup_ids:
        # As with the local lookups above, an ambiguous hit contributes a single
        # node and reports the runners-up as alternatives rather than adding every
        # candidate to the study set. The lowest ChEBI ID is used as the tie-break
        # so that every ambiguous match resolves the same way, whichever table or
        # lookup produced it.
        matched_ids = sorted(
            (f"CHEBI:{chebi_id}" for chebi_id in lookup_ids),
            key=lambda cid: int(cid.split(":")[1]),
        )
        chebi_ids.append(matched_ids[0])
        was_resolved = True
        match_type = "exact"
        if len(matched_ids) > 1:
            ambiguous_match = (matched_ids[0], matched_ids[1:])
        print(
            f"Found ChEBI ID from lookup: {matched_ids[0]} for SMILES {cleaned_smiles}"
            + (
                f" (ambiguous, also matched {', '.join(matched_ids[1:])})"
                if len(matched_ids) > 1
                else ""
            ),
        )
    elif use_parents and (
        stereoisomers := skeleton_match(user_inchikey, _get_skeleton_index())
    ):
        # Same order as for the backgrounds: a structure without stereochemistry
        # stands for its stereoisomers, which ChEBI has as leaves of their own.
        chebi_ids.extend(leaf.replace("_", ":", 1) for leaf in stereoisomers)
        was_resolved = True
        match_type = "stereoisomers"
        print(
            f"Linked SMILES {cleaned_smiles} (no stereochemistry) to its ChEBI "
            f"stereoisomers: {chebi_ids}",
        )
    elif use_parents:
        print(
            f"No direct ChEBI ID found from lookup for SMILES {cleaned_smiles}, attempting classification...",
        )
        classification, lookup_failure = _post_chebifier_json(
            CHEBIFIER_CLASSIFY_URL,
            {
                "smiles": canonical_smiles or cleaned_smiles,
                "ontology": False,
                "selectedModels": {
                    CHEBIFIER_CLASSIFY_MODEL: True,
                },
            },
            "classification",
        )
        if classification is None:
            return finish(lookup_failure)

        direct_parents = classification.get("direct_parents")
        if direct_parents:
            # Extract ChEBI IDs from all parent lists
            predicted_ids = []
            for parent_list in direct_parents:
                if parent_list is not None:
                    parent_ids = [f"CHEBI:{parent[0]}" for parent in parent_list]
                    predicted_ids.extend(parent_ids)
                    print(
                        f"Found direct parent ChEBI IDs from classification for SMILES {cleaned_smiles}: {parent_ids}",
                    )
                else:
                    print(
                        f"No parents found in one of the classification results for SMILES {cleaned_smiles}",
                    )
                    print(
                        f"Classification response content: {preview(classification)}",
                    )
            # The rules used when the restricted backgrounds are built: only the
            # deepest predicted parents, and only if together they aren't too
            # general to expand (with the study set's stricter leaf limit).
            kept_ids, too_general_parents = select_expandable_parents(
                list(dict.fromkeys(predicted_ids)),
            )
            if too_general_parents:
                print(
                    f"Not expanding predicted parents with together over "
                    f"{STUDY_SET_LEAF_LIMIT} leaves for SMILES {cleaned_smiles}: "
                    f"{too_general_parents}",
                )
            chebi_ids.extend(kept_ids)
            if chebi_ids:
                was_resolved = True
                match_type = "predicted_parents"

            print(
                f"Found {len(chebi_ids)} ChEBI IDs from classification for SMILES {cleaned_smiles}",
            )

    else:
        print(
            f"No direct ChEBI ID found from lookup for SMILES {cleaned_smiles}, excluding from analysis.",
        )

    if was_resolved:
        failure_reason = None
    elif too_general_parents:
        failure_reason = "parents_too_general"
    else:
        failure_reason = "no_chebi_match"
    return finish(failure_reason)


def is_smiles(value: str) -> bool:
    """Heuristic: does this string look like a SMILES rather than a ChEBI ID?

    Not a SMILES if it's already a ChEBI ID in any of the forms
    :mod:`chebin.calculations.chebi_ids` recognises (``CHEBI:12345``,
    ``chebi:12345``, ``CHEBI_12345``, the bare number, ...) or an IRI; otherwise a
    SMILES typically contains lowercase letters, parentheses, or other structural
    characters a bare ChEBI ID never does. The ChEBI check has to come first: the
    letters in ``chebi`` are themselves SMILES atoms, so a lowercased prefix would
    otherwise be read as a structure.
    """
    value = value.strip()
    if looks_like_chebi_id(value) or value.startswith(("http://", "https://")):
        return False
    smiles_chars = set("cCnNoOpPsSFfIiBbr[]()=#@+-\\/")
    return any(c in smiles_chars for c in value)


def _record_ambiguous(ambiguous_matches, smiles, ambiguous_match):
    if ambiguous_match is None:
        return
    chosen, all_ids = ambiguous_match
    ambiguous_matches.append(
        {
            "smiles": smiles,
            "chosen": chosen,
            "alternatives": [cid for cid in all_ids if cid != chosen],
        },
    )


def smiles_list_to_studyset(smiles_list, use_parents=False, group=False):
    """Resolve a list of SMILES strings (ChEBI IDs allowed too) to a ChEBI-ID study set.

    Entries that are already ChEBI IDs (``CHEBI:12345``/``CHEBI_12345`` or a full
    IRI, per is_smiles()) are passed through unchanged rather than run through the
    SMILES lookup -- so a list can freely mix SMILES and ChEBI IDs.

    Returns (studyset_list, unresolved_smiles, ambiguous_matches,
    invalid_structures). studyset_list is ready to pass to run_enrichment_analysis
    and friends -- they normalize ChEBI ID strings to full IRIs themselves via
    normalize_id().

    invalid_structures lists the inputs RDKit could not read as a molecule at all,
    as a subset of unresolved_smiles rather than instead of it, so a caller that
    only reads unresolved_smiles still sees every input that failed.

    group: return one list of ChEBI IDs per resolved input instead of one flat
    list (for counting metabolites, see chebin.calculations.entry_counting).
    """
    studyset_list = []
    unresolved_smiles = []
    ambiguous_matches = []
    invalid_structures = []

    for entry in smiles_list:
        if not is_smiles(entry):
            studyset_list.append([entry] if group else entry)
            continue
        chebi_ids, was_resolved, ambiguous_match, failure_reason, _ = (
            convert_smiles_to_chebi(entry, use_parents=use_parents)
        )
        if not was_resolved:
            unresolved_smiles.append(entry)
            if failure_reason == "invalid_structure":
                invalid_structures.append(entry)
        _record_ambiguous(ambiguous_matches, entry, ambiguous_match)
        if group:
            if chebi_ids:
                studyset_list.append(list(chebi_ids))
        else:
            studyset_list.extend(chebi_ids)

    return studyset_list, unresolved_smiles, ambiguous_matches, invalid_structures


def smiles_weights_to_chebi_weights(smiles_weights, use_parents=False):
    """Resolve a {SMILES: weight} dict (ChEBI IDs allowed too) to a {ChEBI ID: weight} dict.

    Keys that are already ChEBI IDs (per is_smiles()) are passed through unchanged
    rather than run through the SMILES lookup -- so a dict can freely mix SMILES
    and ChEBI ID keys. Each SMILES's weight is applied to every ChEBI ID it
    resolves to. Returns (weights_dict, unresolved_smiles, ambiguous_matches,
    invalid_structures), with invalid_structures a subset of unresolved_smiles as
    in smiles_list_to_studyset().
    """
    weights_dict = {}
    unresolved_smiles = []
    ambiguous_matches = []
    invalid_structures = []

    for entry, weight in smiles_weights.items():
        if not is_smiles(entry):
            weights_dict[entry] = weight
            continue
        chebi_ids, was_resolved, ambiguous_match, failure_reason, _ = (
            convert_smiles_to_chebi(entry, use_parents=use_parents)
        )
        if not was_resolved:
            unresolved_smiles.append(entry)
            if failure_reason == "invalid_structure":
                invalid_structures.append(entry)
        _record_ambiguous(ambiguous_matches, entry, ambiguous_match)
        # Several structures can resolve to the same ChEBI ID (e.g. a shared
        # predicted parent); the highest weight wins rather than the last one.
        for chebi_id in chebi_ids:
            weights_dict[chebi_id] = max(weight, weights_dict.get(chebi_id, weight))

    return weights_dict, unresolved_smiles, ambiguous_matches, invalid_structures
