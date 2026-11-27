"""Match structures without stereochemistry to their ChEBI stereoisomers.

A structure whose InChIKey has no stereo layer (middle block ``UHFFFAOYSA``)
stands for "one of the stereoisomers of this skeleton". When ChEBI has no
entry with exactly that InChIKey, the exact InChIKey/SMILES matches and ChEBI
Lookup all fail, and Chebifier then predicts its broad parent classes (often
above the 150-leaf cap). Example: LOTUS tetrahydrofolic acid
(MSTNYGQPCMXVAQ-UHFFFAOYSA-N) vs ChEBI's (6S)-, (6R)- and 5,6,7,8-forms.

The skeleton match instead returns the ChEBI leaves with the same skeleton
(first InChIKey block) and the same protonation (last block). It is only used
for stereo-unspecified InChIKeys, and only where the result would otherwise
come from Chebifier's predicted parents; a structure whose stereochemistry
differs from ChEBI's is left to Chebifier, because that can be a different
compound (e.g. an epimer).
"""

from collections import defaultdict
from pathlib import Path

import pandas as pd

#: Middle InChIKey block of a structure with no stereo (or isotope) layer.
NO_STEREO_BLOCK = "UHFFFAOYSA"
#: chebi_source / source value recorded for a skeleton match.
SKELETON_SOURCE = "skeleton_stereo_unspecified"

SkeletonIndex = dict[tuple[str, str], list[str]]


def load_skeleton_index(inchikeys_csv: str | Path) -> SkeletonIndex:
    """(skeleton block, protonation block) -> ChEBI leaf IDs (``CHEBI_123``)."""
    leaves = pd.read_csv(inchikeys_csv, usecols=["IRI", "InChIKey"], dtype=str)
    index: defaultdict[tuple[str, str], list[str]] = defaultdict(list)
    for iri, inchikey in zip(leaves["IRI"], leaves["InChIKey"]):
        if not isinstance(inchikey, str) or not isinstance(iri, str):
            continue
        parts = inchikey.strip().split("-")
        if len(parts) == 3:
            index[(parts[0], parts[2])].append(iri.rsplit("/", 1)[-1])
    return {
        key: sorted(set(ids), key=lambda i: int(i.split("_")[1]))
        for key, ids in index.items()
    }


def skeleton_match(inchikey: object, index: SkeletonIndex) -> list[str] | None:
    """ChEBI leaf IDs for a stereo-unspecified InChIKey, or None."""
    if not isinstance(inchikey, str):
        return None
    parts = inchikey.strip().split("-")
    if len(parts) != 3 or parts[1] != NO_STEREO_BLOCK:
        return None
    return index.get((parts[0], parts[2])) or None
