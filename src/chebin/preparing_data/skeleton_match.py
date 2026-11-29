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

Isotope-labelled leaves (SMILES with an isotope mass, e.g. ``[13C]``,
``[2H]``; about 560 in ChEBI) share the skeleton and protonation blocks of
the unlabelled compound but are never what a stereo-unspecified structure
means, so they are left out of the index.
"""

import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

#: Middle InChIKey block of a structure with no stereo (or isotope) layer.
NO_STEREO_BLOCK = "UHFFFAOYSA"
#: chebi_source / source value recorded for a skeleton match.
SKELETON_SOURCE = "skeleton_stereo_unspecified"

SkeletonIndex = dict[tuple[str, str], list[str]]

#: A bracket atom with an isotope mass: ``[13C]``, ``[2H]``, ``[18OH]``.
_ISOTOPE_ATOM = re.compile(r"\[\d+[A-Za-z]")


def is_isotope_labelled(smiles: object) -> bool:
    """True when the SMILES has an atom with an explicit isotope mass."""
    return isinstance(smiles, str) and bool(_ISOTOPE_ATOM.search(smiles))


def load_skeleton_index(inchikeys_csv: str | Path) -> SkeletonIndex:
    """(skeleton block, protonation block) -> ChEBI leaf IDs (``CHEBI_123``).

    Isotope-labelled leaves are left out (see the module docstring).
    """
    leaves = pd.read_csv(
        inchikeys_csv,
        usecols=lambda c: c in {"IRI", "InChIKey", "SMILES"},
        dtype=str,
    )
    smiles = leaves["SMILES"] if "SMILES" in leaves else [None] * len(leaves)
    index: defaultdict[tuple[str, str], list[str]] = defaultdict(list)
    for iri, inchikey, smi in zip(leaves["IRI"], leaves["InChIKey"], smiles):
        if not isinstance(inchikey, str) or not isinstance(iri, str):
            continue
        if is_isotope_labelled(smi):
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
