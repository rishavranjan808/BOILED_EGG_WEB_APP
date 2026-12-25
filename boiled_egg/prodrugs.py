"""Prodrug masking transformations and their effect on predicted permeability.

Given a molecule that falls outside the GIA region, the question a chemist
actually asks is not "is it absorbed?" but "what would make it absorbed?".
Each transformation below masks a polar group with a well-established,
enzymatically cleavable promoiety, and the analogue is re-scored so the
permeability shift is visible.

Scope: this enumerates *candidates for a chemist to evaluate*. It predicts the
descriptor consequence of a modification, not whether the promoiety is actually
cleaved in vivo, nor the stability, toxicity or synthetic accessibility of the
analogue. Those decide whether a prodrug works, and none of them are modelled
by two descriptors.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Final, Iterable

from rdkit import Chem
from rdkit.Chem import AllChem

from .descriptors import MoleculeResult, evaluate_mol
from .standardize import StandardizationError

__all__ = [
    "Transformation",
    "ProdrugCandidate",
    "TRANSFORMATIONS",
    "enumerate_prodrugs",
    "MAX_ANALOGUES_PER_MOLECULE",
]

_log = logging.getLogger(__name__)

MAX_ANALOGUES_PER_MOLECULE: Final[int] = 24


@dataclass(slots=True, frozen=True)
class Transformation:
    """One masking chemistry, as a single-site reaction SMARTS."""

    key: str
    name: str
    smarts: str
    intent: str          # "permeability" or "solubility"
    promoiety: str
    cleaved_by: str

    def reaction(self) -> AllChem.ChemicalReaction:
        return _compiled()[self.key]


# Reaction SMARTS are written to fire on one site at a time. The guards
# (!$(N-C=O) and friends) stop an amide being mistaken for an amine and a
# carboxylic acid OH being mistaken for an alcohol, which would produce
# chemically meaningless analogues.
TRANSFORMATIONS: Final[tuple[Transformation, ...]] = (
    Transformation(
        key="methyl_ester",
        name="Carboxylic acid to methyl ester",
        smarts="[CX3:1](=[OX1:2])[OX2H1]>>[C:1](=[O:2])OC",
        intent="permeability",
        promoiety="methyl",
        cleaved_by="carboxylesterases",
    ),
    Transformation(
        key="ethyl_ester",
        name="Carboxylic acid to ethyl ester",
        smarts="[CX3:1](=[OX1:2])[OX2H1]>>[C:1](=[O:2])OCC",
        intent="permeability",
        promoiety="ethyl",
        cleaved_by="carboxylesterases",
    ),
    Transformation(
        key="pom_ester",
        name="Carboxylic acid to pivaloyloxymethyl (POM) ester",
        smarts="[CX3:1](=[OX1:2])[OX2H1]>>[C:1](=[O:2])OCOC(=O)C(C)(C)C",
        intent="permeability",
        promoiety="pivaloyloxymethyl",
        cleaved_by="esterases, then spontaneous collapse",
    ),
    Transformation(
        key="alcohol_acetate",
        name="Aliphatic alcohol to acetate ester",
        smarts="[OX2H1:1][CX4:2]>>CC(=O)[O:1][C:2]",
        intent="permeability",
        promoiety="acetyl",
        cleaved_by="carboxylesterases",
    ),
    Transformation(
        key="phenol_acetate",
        name="Phenol to acetate ester",
        smarts="[OX2H1:1][c:2]>>CC(=O)[O:1][c:2]",
        intent="permeability",
        promoiety="acetyl",
        cleaved_by="carboxylesterases",
    ),
    Transformation(
        key="amine_carbamate",
        name="Amine to ethyl carbamate",
        smarts=(
            "[NX3;H2,H1;!$([NX3][CX3]=[OX1,SX1]);!$([NX3]S(=O)=O);"
            "!$([NX3][#7]);!$([NX3]C#N);!$([NX3+]):1]>>[N:1]C(=O)OCC"
        ),
        intent="permeability",
        promoiety="ethoxycarbonyl",
        cleaved_by="hepatic amidases (slow - often too stable)",
    ),
    Transformation(
        key="amine_acetamide",
        name="Amine to acetamide",
        smarts=(
            "[NX3;H2,H1;!$([NX3][CX3]=[OX1,SX1]);!$([NX3]S(=O)=O);"
            "!$([NX3][#7]);!$([NX3]C#N);!$([NX3+]):1]>>[N:1]C(C)=O"
        ),
        intent="permeability",
        promoiety="acetyl",
        cleaved_by="amidases",
    ),
    Transformation(
        key="phosphate_ester",
        name="Hydroxyl to phosphate monoester",
        smarts="[OX2H1:1][#6:2]>>OP(=O)(O)[O:1][#6:2]",
        intent="solubility",
        promoiety="phosphate",
        cleaved_by="alkaline phosphatase",
    ),
)

_BY_KEY: Final[dict[str, Transformation]] = {t.key: t for t in TRANSFORMATIONS}


def _compiled() -> dict[str, AllChem.ChemicalReaction]:
    """Compile every reaction once; a bad SMARTS fails loudly at import time."""
    if not hasattr(_compiled, "_cache"):
        cache: dict[str, AllChem.ChemicalReaction] = {}
        for transformation in TRANSFORMATIONS:
            reaction = AllChem.ReactionFromSmarts(transformation.smarts)
            if reaction is None:
                raise ValueError(f"invalid reaction SMARTS for {transformation.key!r}")
            reaction.Initialize()
            cache[transformation.key] = reaction
        _compiled._cache = cache  # type: ignore[attr-defined]
    return _compiled._cache  # type: ignore[attr-defined]


@dataclass(slots=True)
class ProdrugCandidate:
    """A masked analogue together with its predicted permeability shift."""

    parent: MoleculeResult
    transformation: Transformation
    analogue: MoleculeResult
    site_index: int = 0
    equivalent_sites: int = 1

    @property
    def delta_tpsa(self) -> float:
        return round(self.analogue.tpsa - self.parent.tpsa, 2)

    @property
    def delta_wlogp(self) -> float:
        return round(self.analogue.wlogp - self.parent.wlogp, 2)

    @property
    def gains_gia(self) -> bool:
        return self.analogue.gia and not self.parent.gia

    @property
    def gains_bbb(self) -> bool:
        return self.analogue.bbb and not self.parent.bbb

    @property
    def loses_gia(self) -> bool:
        return self.parent.gia and not self.analogue.gia

    @property
    def loses_bbb(self) -> bool:
        return self.parent.bbb and not self.analogue.bbb

    @property
    def verdict(self) -> str:
        """Short label for the table, ordered most to least interesting."""
        if not self.analogue.in_domain:
            return "Analogue out of domain"
        if self.gains_gia and self.gains_bbb:
            return "Gains GI absorption and BBB"
        if self.gains_gia:
            return "Gains GI absorption"
        if self.gains_bbb:
            return "Gains BBB penetration"
        if self.loses_gia and self.loses_bbb:
            return "Loses GI absorption and BBB"
        if self.loses_gia:
            return "Loses GI absorption"
        if self.loses_bbb:
            return "Loses BBB penetration"
        return "No change in classification"

    @property
    def rank(self) -> int:
        """Sort key: lower is more interesting."""
        if self.gains_gia and self.gains_bbb:
            return 0
        if self.gains_gia:
            return 1
        if self.gains_bbb:
            return 2
        if self.loses_gia:
            return 5
        if self.loses_bbb:
            return 4
        return 3

    def as_row(self) -> dict:
        return {
            "parent": self.parent.name,
            "transformation": self.transformation.name,
            "intent": self.transformation.intent,
            "analogue_smiles": self.analogue.smiles,
            "analogue_mw": self.analogue.mw,
            "tpsa": self.analogue.tpsa,
            "wlogp": self.analogue.wlogp,
            "delta_tpsa": self.delta_tpsa,
            "delta_wlogp": self.delta_wlogp,
            "gia": self.analogue.gia_label,
            "bbb": self.analogue.bbb_label,
            "verdict": self.verdict,
            "equivalent_sites": self.equivalent_sites,
            "cleaved_by": self.transformation.cleaved_by,
        }


def _products(mol: Chem.Mol, transformation: Transformation) -> Iterable[Chem.Mol]:
    """Run one transformation, yielding sanitized, de-duplicated products."""
    try:
        product_sets = transformation.reaction().RunReactants((mol,))
    except Exception as exc:  # pragma: no cover - defensive
        _log.warning("reaction %s failed to run: %s", transformation.key, exc)
        return

    seen: set[str] = set()
    for product_set in product_sets:
        for product in product_set:
            try:
                Chem.SanitizeMol(product)
                smiles = Chem.MolToSmiles(product)
            except Exception:
                continue  # a malformed product is skipped, not reported as a hit
            if not smiles or smiles in seen:
                continue
            seen.add(smiles)
            # Round-trip through SMILES so the product carries clean ring and
            # aromaticity perception rather than the reaction's raw output.
            clean = Chem.MolFromSmiles(smiles)
            if clean is not None:
                yield clean


def enumerate_prodrugs(
    parent: MoleculeResult,
    mol: Chem.Mol,
    *,
    keys: Iterable[str] | None = None,
    max_analogues: int = MAX_ANALOGUES_PER_MOLECULE,
) -> list[ProdrugCandidate]:
    """Enumerate masked analogues of ``mol`` and score each one.

    Args:
        parent: the already-evaluated parent, used as the comparison baseline.
        mol: the standardized parent molecule to transform.
        keys: transformation keys to apply; ``None`` applies all of them.
        max_analogues: hard cap, so a polyol does not generate thousands of rows.

    Returns:
        Candidates sorted most-interesting first. Never raises for a single bad
        analogue; those are skipped.
    """
    selected = (
        TRANSFORMATIONS
        if keys is None
        else tuple(_BY_KEY[k] for k in keys if k in _BY_KEY)
    )

    candidates: list[ProdrugCandidate] = []
    seen_smiles: set[str] = {parent.smiles}
    # Acetylating any one of glucose's five hydroxyls gives five distinct but
    # descriptor-identical molecules. Reporting five near-duplicate rows buries
    # the useful signal, so equivalent sites collapse into one row with a count.
    by_descriptors: dict[tuple[str, float, float], ProdrugCandidate] = {}

    for transformation in selected:
        for site_index, product in enumerate(_products(mol, transformation), start=1):
            if len(candidates) >= max_analogues:
                _log.info("analogue cap (%d) reached for %s", max_analogues, parent.name)
                break
            try:
                analogue = evaluate_mol(
                    product,
                    name=f"{parent.name} [{transformation.promoiety}]",
                    source=f"prodrug:{transformation.key}",
                    # Already a clean single fragment; re-standardizing only
                    # risks the uncharger undoing the modification.
                    standardize_input=False,
                )
            except StandardizationError:
                continue
            if analogue.smiles in seen_smiles:
                continue
            seen_smiles.add(analogue.smiles)

            signature = (transformation.key, analogue.tpsa, analogue.wlogp)
            existing = by_descriptors.get(signature)
            if existing is not None:
                existing.equivalent_sites += 1
                continue

            candidate = ProdrugCandidate(
                parent=parent,
                transformation=transformation,
                analogue=analogue,
                site_index=site_index,
            )
            by_descriptors[signature] = candidate
            candidates.append(candidate)
        if len(candidates) >= max_analogues:
            break

    candidates.sort(key=lambda c: (c.rank, -c.delta_wlogp))
    return candidates
