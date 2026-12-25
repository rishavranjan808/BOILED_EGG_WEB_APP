"""Structure standardization before descriptor calculation.

A salt, a charged form or a solvate gives a different TPSA and WLogP from the
parent molecule, so classifying the raw input silently produces wrong answers.
Every molecule is reduced to its neutral parent first.

``chembl_structure_pipeline`` is used when installed because it is the de facto
reference implementation. When it is absent the RDKit standardizer is used
instead, and :func:`backend_name` reports which one ran so the app can show it.
"""

from __future__ import annotations

import logging
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

__all__ = ["standardize", "backend_name", "StandardizationError"]

_log = logging.getLogger(__name__)

try:  # pragma: no cover - depends on the deployment environment
    from chembl_structure_pipeline import get_parent_mol, standardize_mol

    _HAVE_CSP = True
except Exception:  # pragma: no cover - optional dependency
    _HAVE_CSP = False


class StandardizationError(ValueError):
    """Raised when a molecule cannot be reduced to a usable parent."""


def backend_name() -> str:
    """Name of the standardization backend actually in use."""
    return "chembl_structure_pipeline" if _HAVE_CSP else "rdkit.MolStandardize"


@lru_cache(maxsize=1)
def _rdkit_tools() -> tuple[rdMolStandardize.LargestFragmentChooser, rdMolStandardize.Uncharger]:
    return rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()


def _single_neutral_fragment(mol: Chem.Mol) -> Chem.Mol:
    """Reduce to the largest fragment and neutralize it.

    Applied after either backend. chembl_structure_pipeline intentionally leaves
    some counterion pairs intact (sodium acetate, for one), but a screening run
    needs one neutral organic species per row or the descriptors describe the
    mixture rather than the drug. RDKit's Uncharger leaves permanently charged
    centres such as quaternary ammonium alone, which is the behaviour we want.
    """
    chooser, uncharger = _rdkit_tools()
    mol = chooser.choose(mol)
    mol = uncharger.uncharge(mol)
    Chem.SanitizeMol(mol)
    return mol


def _standardize_rdkit(mol: Chem.Mol) -> Chem.Mol:
    return _single_neutral_fragment(rdMolStandardize.Cleanup(mol))


def _standardize_csp(mol: Chem.Mol) -> Chem.Mol:  # pragma: no cover - optional dep
    mol = standardize_mol(mol)
    parent, _ = get_parent_mol(mol)
    return _single_neutral_fragment(parent)


def standardize(mol: Chem.Mol) -> tuple[Chem.Mol, bool]:
    """Reduce ``mol`` to its neutral parent fragment.

    Returns:
        ``(parent, changed)`` where ``changed`` is True if standardization
        altered the structure, so the UI can show the user what was done.

    Raises:
        StandardizationError: the molecule is None or cannot be sanitized.
    """
    if mol is None:
        raise StandardizationError("molecule is None")

    try:
        before = Chem.MolToSmiles(mol)
    except Exception as exc:  # pragma: no cover - unparseable input
        raise StandardizationError(f"could not canonicalize input: {exc}") from exc

    try:
        parent = _standardize_csp(mol) if _HAVE_CSP else _standardize_rdkit(mol)
    except Exception as exc:
        # Standardization failing is not fatal: fall back to the input molecule
        # so one awkward structure does not abort a whole run. The applicability
        # domain check downstream still flags anything unusual about it.
        _log.warning("standardization failed, using input as-is: %s", exc)
        try:
            Chem.SanitizeMol(mol)
        except Exception as inner:
            raise StandardizationError(f"molecule cannot be sanitized: {inner}") from inner
        return mol, False

    if parent is None or parent.GetNumAtoms() == 0:
        raise StandardizationError("standardization produced an empty molecule")

    return parent, Chem.MolToSmiles(parent) != before
