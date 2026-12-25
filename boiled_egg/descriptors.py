"""Descriptor calculation and applicability-domain checks.

TPSA is computed with sulfur and phosphorus contributions included and WLogP is
the Wildman-Crippen estimate, matching the descriptors the BOILED-Egg model was
built on. Both come from RDKit; neither is reimplemented here.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Final

from rdkit import Chem
from rdkit.Chem import Descriptors

from .regions import PLOT_XLIM, PLOT_YLIM, classify
from .standardize import StandardizationError, standardize

__all__ = [
    "MoleculeResult",
    "evaluate",
    "evaluate_mol",
    "MAX_PARENT_MW",
    "APPLICABILITY_NOTES",
]

# The model was derived from small drug-like molecules. Past this mass the two
# descriptors stop being meaningful, so a prediction is reported as
# out-of-domain rather than given a confident label.
MAX_PARENT_MW: Final[float] = 700.0
MIN_HEAVY_ATOMS: Final[int] = 3

# Elements outside organic small-molecule space. Anything containing one of
# these is flagged: the model has no coverage for it.
_NON_ORGANIC: Final[frozenset[str]] = frozenset(
    {
        "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
        "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Rb", "Sr", "Y",
        "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb",
        "Te", "Cs", "Ba", "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au",
        "Hg", "Tl", "Pb", "Bi", "Po", "At", "Ra", "U",
    }
)

APPLICABILITY_NOTES: Final[dict[str, str]] = {
    "no_carbon": "contains no carbon - outside small-molecule chemical space",
    "non_organic": "contains a metal or metalloid the model does not cover",
    "mixture": "still a mixture after standardization",
    "too_small": f"fewer than {MIN_HEAVY_ATOMS} heavy atoms",
    "too_heavy": f"parent MW above {MAX_PARENT_MW:.0f} Da",
    "off_plot": "descriptors fall outside the plotted BOILED-Egg space",
    "peptide_like": "peptide-like backbone - permeability is not descriptor-driven",
}


@dataclass(slots=True)
class MoleculeResult:
    """One molecule's descriptors, classification and domain assessment."""

    name: str
    source: str
    smiles: str
    tpsa: float
    wlogp: float
    mw: float
    gia: bool
    bbb: bool
    inchikey: str = ""
    standardized: bool = False
    in_domain: bool = True
    domain_flags: tuple[str, ...] = field(default_factory=tuple)

    @property
    def domain_note(self) -> str:
        """Human-readable reason the molecule is out of domain ("" if in domain)."""
        return "; ".join(APPLICABILITY_NOTES.get(f, f) for f in self.domain_flags)

    @property
    def gia_label(self) -> str:
        return "Unreliable" if not self.in_domain else ("Yes" if self.gia else "No")

    @property
    def bbb_label(self) -> str:
        return "Unreliable" if not self.in_domain else ("Yes" if self.bbb else "No")

    def as_row(self) -> dict:
        row = asdict(self)
        row.pop("domain_flags", None)
        row["domain_note"] = self.domain_note
        return row


def _inchikey(mol: Chem.Mol) -> str:
    """InChIKey for caching, across RDKit versions and without the InChI backend.

    The API moved between RDKit releases and the InChI toolkit is an optional
    build component, so a missing key is treated as "no cache key available"
    rather than an error.
    """
    for getter in (
        getattr(Chem, "MolToInchiKey", None),
        getattr(getattr(Chem, "inchi", None), "MolToInchiKey", None),
    ):
        if getter is None:
            continue
        try:
            key = getter(mol)
        except Exception:
            continue
        if key:
            return key
    return ""


def _peptide_like(mol: Chem.Mol) -> bool:
    """True for molecules dominated by a peptide backbone."""
    pattern = Chem.MolFromSmarts("[NX3][CX4H1,CX4H2][CX3](=O)[NX3][CX4H1,CX4H2][CX3]=O")
    if pattern is None:  # pragma: no cover - static SMARTS, always parses
        return False
    return len(mol.GetSubstructMatches(pattern)) >= 2


def _domain_flags(mol: Chem.Mol, tpsa: float, wlogp: float, mw: float) -> tuple[str, ...]:
    flags: list[str] = []
    symbols = {atom.GetSymbol() for atom in mol.GetAtoms()}

    if "C" not in symbols:
        flags.append("no_carbon")
    if symbols & _NON_ORGANIC:
        flags.append("non_organic")
    if len(Chem.GetMolFrags(mol)) > 1:
        flags.append("mixture")
    if mol.GetNumHeavyAtoms() < MIN_HEAVY_ATOMS:
        flags.append("too_small")
    if mw > MAX_PARENT_MW:
        flags.append("too_heavy")
    if not (PLOT_XLIM[0] <= tpsa <= PLOT_XLIM[1] and PLOT_YLIM[0] <= wlogp <= PLOT_YLIM[1]):
        flags.append("off_plot")
    if _peptide_like(mol):
        flags.append("peptide_like")

    return tuple(flags)


def evaluate_mol(
    mol: Chem.Mol,
    *,
    name: str = "",
    source: str = "",
    standardize_input: bool = True,
) -> MoleculeResult:
    """Compute descriptors and classify one RDKit molecule.

    Raises:
        StandardizationError: the molecule cannot be sanitized or standardized.
    """
    if mol is None:
        raise StandardizationError("molecule is None")

    if standardize_input:
        parent, changed = standardize(mol)
    else:
        Chem.SanitizeMol(mol)
        parent, changed = mol, False

    tpsa = round(Descriptors.TPSA(parent, includeSandP=True), 2)
    wlogp = round(Descriptors.MolLogP(parent), 2)
    mw = round(Descriptors.MolWt(parent), 2)
    gia, bbb = classify(tpsa, wlogp)
    flags = _domain_flags(parent, tpsa, wlogp, mw)

    inchikey = _inchikey(parent)

    return MoleculeResult(
        name=name or "Unnamed",
        source=source,
        smiles=Chem.MolToSmiles(parent),
        tpsa=tpsa,
        wlogp=wlogp,
        mw=mw,
        gia=gia,
        bbb=bbb,
        inchikey=inchikey,
        standardized=changed,
        in_domain=not flags,
        domain_flags=flags,
    )


def evaluate(smiles: str, *, name: str = "", source: str = "SMILES") -> MoleculeResult:
    """Convenience wrapper: evaluate a molecule given as a SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise StandardizationError(f"could not parse SMILES: {smiles!r}")
    return evaluate_mol(mol, name=name or smiles, source=source)
