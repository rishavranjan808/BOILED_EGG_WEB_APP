"""Parsing of the three supported inputs: SDF, SMILES text and CSV.

SDF files are parsed one record at a time, straight from memory. Two bugs in
the earlier version are fixed here:

* Each upload was written to a ``NamedTemporaryFile`` and then fought over with
  a retry loop against Windows file locks. Parsing from memory removes the temp
  file, the retry loop and the leak when deletion ultimately failed.
* ``SDMolSupplier`` stops iterating at a record it cannot parse, so a single
  malformed entry silently discarded every molecule after it. Records are split
  on the ``$$$$`` delimiter and parsed independently, so one bad record costs
  one molecule and is reported.
"""

from __future__ import annotations

import csv
import io
import logging
import re
from dataclasses import dataclass
from typing import Final, Iterator

from rdkit import Chem, RDLogger

__all__ = [
    "ParsedMolecule",
    "ParseProblem",
    "InputTooLargeError",
    "iter_sdf",
    "iter_smiles_text",
    "iter_csv",
    "MAX_FILE_BYTES",
    "MAX_MOLECULES",
    "SMILES_COLUMN_CANDIDATES",
]

_log = logging.getLogger(__name__)

# RDKit writes parse failures straight to stderr, which in Streamlit means the
# server log fills with noise the user never sees. Failures are collected as
# ParseProblem records and surfaced in the UI instead.
RDLogger.DisableLog("rdApp.*")

# Guard rails. Without them a large upload exhausts memory and takes the whole
# process down rather than failing one request.
MAX_FILE_BYTES: Final[int] = 20 * 1024 * 1024  # 20 MB per uploaded file
MAX_MOLECULES: Final[int] = 5_000  # per run, across all inputs

SMILES_COLUMN_CANDIDATES: Final[tuple[str, ...]] = (
    "smiles", "smile", "canonical_smiles", "structure", "mol", "molecule",
)
NAME_COLUMN_CANDIDATES: Final[tuple[str, ...]] = (
    "name", "title", "id", "cid", "compound", "compound_name", "molecule_name",
    "chembl_id", "drug", "drug_name",
)


class InputTooLargeError(ValueError):
    """Raised when an input exceeds the configured size limits."""


@dataclass(slots=True, frozen=True)
class ParsedMolecule:
    mol: Chem.Mol
    name: str
    source: str


@dataclass(slots=True, frozen=True)
class ParseProblem:
    """A record that failed to parse, kept so it can be reported, not dropped."""

    source: str
    position: str
    reason: str


def _check_size(data: bytes, filename: str) -> None:
    if len(data) > MAX_FILE_BYTES:
        raise InputTooLargeError(
            f"{filename} is {len(data) / 1e6:.1f} MB; the limit is "
            f"{MAX_FILE_BYTES / 1e6:.0f} MB per file."
        )


def _name_from_mol(mol: Chem.Mol, source: str, position: int) -> str:
    if mol.HasProp("_Name"):
        name = mol.GetProp("_Name").strip()
        if name:
            return name
    for prop in NAME_COLUMN_CANDIDATES:
        for candidate in (prop, prop.upper(), prop.capitalize()):
            if mol.HasProp(candidate):
                value = mol.GetProp(candidate).strip()
                if value:
                    return value
    return f"{source}#{position}"


# "> <TAG>" introduces an SD data field; the value is on the following lines.
_SD_TAG = re.compile(r"^>\s+<([^>]+)>", re.MULTILINE)


def _split_records(text: str) -> Iterator[str]:
    """Split SDF text into records on the $$$$ delimiter line."""
    current: list[str] = []
    for line in text.splitlines():
        if line.rstrip("\r") == "$$$$":
            if current:
                yield "\n".join(current)
            current = []
        else:
            current.append(line)
    if any(line.strip() for line in current):
        yield "\n".join(current)


def _apply_sd_properties(mol: Chem.Mol, record: str) -> None:
    """Copy SD data fields onto the molecule.

    ``MolFromMolBlock`` reads the connection table and the title line but
    ignores the data fields, so they are parsed here to keep name lookup
    working for files that carry the compound name in a tag.
    """
    lines = record.splitlines()
    for match in _SD_TAG.finditer(record):
        tag = match.group(1).strip()
        start = record[: match.start()].count("\n") + 1
        value_lines: list[str] = []
        for line in lines[start:]:
            if not line.strip() or line.startswith(">"):
                break
            value_lines.append(line.strip())
        if tag and value_lines:
            try:
                mol.SetProp(tag, "\n".join(value_lines))
            except Exception:  # pragma: no cover - rejected property name
                continue


def iter_sdf(
    data: bytes,
    filename: str,
    problems: list[ParseProblem] | None = None,
) -> Iterator[ParsedMolecule]:
    """Yield molecules from SDF bytes, recording unparseable records.

    Each record is parsed independently so one malformed entry does not stop
    the file being read.
    """
    _check_size(data, filename)
    problems = problems if problems is not None else []

    text = data.decode("utf-8", errors="replace")

    for position, record in enumerate(_split_records(text), start=1):
        try:
            mol = Chem.MolFromMolBlock(
                record, sanitize=True, removeHs=False, strictParsing=False
            )
        except Exception as exc:
            mol = None
            reason = f"RDKit could not parse this record: {exc}"
        else:
            reason = "RDKit could not parse this record"

        if mol is None:
            problems.append(ParseProblem(filename, f"record {position}", reason))
            continue

        _apply_sd_properties(mol, record)
        yield ParsedMolecule(mol=mol, name=_name_from_mol(mol, filename, position), source=filename)


def iter_smiles_text(
    text: str,
    source: str = "pasted SMILES",
    problems: list[ParseProblem] | None = None,
) -> Iterator[ParsedMolecule]:
    """Yield molecules from pasted SMILES, one per line.

    Accepts an optional whitespace-separated name after the SMILES, which is the
    usual .smi convention.
    """
    problems = problems if problems is not None else []

    for position, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue

        parts = line.split(None, 1)
        smiles = parts[0]
        name = parts[1].strip() if len(parts) > 1 else smiles

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            problems.append(ParseProblem(source, f"line {position}", f"invalid SMILES: {smiles!r}"))
            continue
        yield ParsedMolecule(mol=mol, name=name, source=source)


def _pick_column(fieldnames: list[str], candidates: tuple[str, ...]) -> str | None:
    lowered = {name.strip().lower(): name for name in fieldnames if name}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    return None


def iter_csv(
    data: bytes,
    filename: str,
    problems: list[ParseProblem] | None = None,
) -> Iterator[ParsedMolecule]:
    """Yield molecules from a CSV with a SMILES column.

    Raises:
        ValueError: no recognizable SMILES column is present.
    """
    _check_size(data, filename)
    problems = problems if problems is not None else []

    text = data.decode("utf-8-sig", errors="replace")
    reader = csv.DictReader(io.StringIO(text))
    if not reader.fieldnames:
        raise ValueError(f"{filename} has no header row.")

    smiles_col = _pick_column(list(reader.fieldnames), SMILES_COLUMN_CANDIDATES)
    if smiles_col is None:
        raise ValueError(
            f"{filename} has no SMILES column. Expected one of: "
            + ", ".join(SMILES_COLUMN_CANDIDATES)
        )
    name_col = _pick_column(list(reader.fieldnames), NAME_COLUMN_CANDIDATES)

    for position, row in enumerate(reader, start=2):  # row 1 is the header
        smiles = (row.get(smiles_col) or "").strip()
        if not smiles:
            continue

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            problems.append(ParseProblem(filename, f"row {position}", f"invalid SMILES: {smiles!r}"))
            continue

        name = (row.get(name_col) or "").strip() if name_col else ""
        yield ParsedMolecule(mol=mol, name=name or f"{filename}#{position}", source=filename)
