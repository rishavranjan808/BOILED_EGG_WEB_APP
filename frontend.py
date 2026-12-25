"""BOILED-Egg Web: permeability screening and prodrug design.

Run with:  streamlit run frontend.py
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import pandas as pd
import streamlit as st
from rdkit import Chem

from boiled_egg import __version__
from boiled_egg.descriptors import MoleculeResult, evaluate_mol
from boiled_egg.inputs import (
    MAX_FILE_BYTES,
    MAX_MOLECULES,
    InputTooLargeError,
    ParseProblem,
    iter_csv,
    iter_sdf,
    iter_smiles_text,
)
from boiled_egg.plotting import (
    DEFAULT_THEME,
    figure_bytes,
    interactive_figure,
    static_figure,
)
from boiled_egg.prodrugs import TRANSFORMATIONS, ProdrugCandidate, enumerate_prodrugs
from boiled_egg.standardize import StandardizationError, backend_name

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
_log = logging.getLogger("boiled_egg.app")

st.set_page_config(page_title="BOILED-Egg Web", page_icon=":egg:", layout="wide")


@dataclass
class RunOutcome:
    results: list[MoleculeResult] = field(default_factory=list)
    problems: list[ParseProblem] = field(default_factory=list)
    truncated: bool = False


def _parsed_molecules(payloads, smiles_text, problems):
    """Yield ParsedMolecule from every input, isolating per-file failures."""
    for filename, data in payloads:
        lowered = filename.lower()
        try:
            if lowered.endswith((".csv", ".tsv", ".txt")):
                yield from iter_csv(data, filename, problems)
            else:
                yield from iter_sdf(data, filename, problems)
        except (InputTooLargeError, ValueError) as exc:
            problems.append(ParseProblem(filename, "file", str(exc)))
        except Exception as exc:  # pragma: no cover - unexpected, must not kill the run
            _log.exception("unhandled error reading %s", filename)
            problems.append(ParseProblem(filename, "file", f"unreadable: {exc}"))

    if smiles_text and smiles_text.strip():
        yield from iter_smiles_text(smiles_text, "pasted SMILES", problems)


@st.cache_data(show_spinner=False, max_entries=8)
def run_pipeline(payloads: tuple[tuple[str, bytes], ...], smiles_text: str,
                 standardize_input: bool) -> RunOutcome:
    """Parse and evaluate every input. Cached on the inputs themselves.

    Streamlit reruns this script on every widget interaction, so without the
    cache a checkbox click would re-parse every uploaded file.
    """
    outcome = RunOutcome()
    seen: dict[str, MoleculeResult] = {}

    for parsed in _parsed_molecules(payloads, smiles_text, outcome.problems):
        if len(outcome.results) >= MAX_MOLECULES:
            outcome.truncated = True
            break
        try:
            result = evaluate_mol(
                parsed.mol,
                name=parsed.name,
                source=parsed.source,
                standardize_input=standardize_input,
            )
        except StandardizationError as exc:
            outcome.problems.append(ParseProblem(parsed.source, parsed.name, str(exc)))
            continue
        except Exception as exc:  # pragma: no cover - one bad molecule must not abort
            _log.exception("failed to evaluate %s", parsed.name)
            outcome.problems.append(
                ParseProblem(parsed.source, parsed.name, f"calculation failed: {exc}")
            )
            continue

        cached = seen.get(result.smiles)
        if cached is not None:
            # Same structure from two files: keep one row, note both sources.
            if parsed.source and parsed.source not in cached.source:
                cached.source = f"{cached.source}, {parsed.source}"
            continue
        seen[result.smiles] = result
        outcome.results.append(result)

    return outcome


@st.cache_data(show_spinner=False, max_entries=64)
def run_prodrugs(smiles: str, name: str, keys: tuple[str, ...]) -> list[ProdrugCandidate]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    parent = evaluate_mol(mol, name=name, source="parent", standardize_input=False)
    return enumerate_prodrugs(parent, mol, keys=keys)


def results_frame(results: list[MoleculeResult]) -> pd.DataFrame:
    frame = pd.DataFrame(
        [
            {
                "Name": r.name,
                "Source": r.source,
                "SMILES": r.smiles,
                "TPSA": r.tpsa,
                "WLogP": r.wlogp,
                "MW": r.mw,
                "GI absorption": r.gia_label,
                "BBB": r.bbb_label,
                "Standardized": "yes" if r.standardized else "no",
                "Applicability": r.domain_note or "in domain",
                "InChIKey": r.inchikey,
            }
            for r in results
        ]
    )
    return frame


# --------------------------------------------------------------------------
# Sidebar
# --------------------------------------------------------------------------
with st.sidebar:
    st.header("Options")
    standardize_input = st.checkbox(
        "Standardize structures", value=True,
        help=("Strip salts and solvates and neutralize charges before computing "
              "descriptors. Turning this off scores the input exactly as supplied, "
              "which for a salt form gives descriptors of the mixture."),
    )
    annotate = st.checkbox(
        "Label points on the downloaded plot", value=False,
        help="Labels are drawn only when the run has 30 molecules or fewer.",
    )
    light_export = st.checkbox(
        "White background for downloads", value=True,
        help=("The app runs dark, but a plot going into a document, a paper or "
              "a slide usually wants a white background."),
    )

    st.divider()
    st.subheader("Prodrug design")
    enable_prodrugs = st.checkbox("Enumerate prodrug analogues", value=False)
    selected_keys = tuple(
        t.key
        for t in TRANSFORMATIONS
        if st.checkbox(t.name, value=True, key=f"tx_{t.key}", disabled=not enable_prodrugs)
    ) if enable_prodrugs else ()

    st.divider()
    st.caption(f"Version {__version__}")
    st.caption(f"Standardization backend: `{backend_name()}`")
    st.caption(f"Limits: {MAX_FILE_BYTES // (1024 * 1024)} MB per file, "
               f"{MAX_MOLECULES:,} molecules per run.")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
st.title("BOILED-Egg Web")
st.markdown(
    "Predict **gastrointestinal absorption** and **blood-brain barrier penetration** "
    "from TPSA and WLogP, then explore prodrug modifications that shift a molecule "
    "across those boundaries."
)

upload_column, paste_column = st.columns(2)
with upload_column:
    uploaded = st.file_uploader(
        "SDF or CSV files", accept_multiple_files=True, type=["sdf", "csv", "tsv", "txt"],
        help="CSV needs a SMILES column; a name column is used when present.",
    )
with paste_column:
    smiles_text = st.text_area(
        "Or paste SMILES (one per line, optional name after a space)",
        height=150,
        placeholder="CN1C=NC2=C1C(=O)N(C)C(=O)N2C caffeine\nCC(=O)Oc1ccccc1C(=O)O aspirin",
    )

payloads: list[tuple[str, bytes]] = []
for upload in uploaded or []:
    try:
        payloads.append((upload.name, upload.getvalue()))
    except Exception as exc:  # pragma: no cover - defensive
        st.error(f"Could not read {upload.name}: {exc}")

if not payloads and not (smiles_text or "").strip():
    st.info("Upload a file or paste SMILES to begin.")
    st.stop()

with st.spinner("Calculating descriptors..."):
    outcome = run_pipeline(tuple(payloads), smiles_text or "", standardize_input)

if outcome.truncated:
    st.warning(
        f"Stopped at the {MAX_MOLECULES:,}-molecule limit for a single run. "
        "Split the input into smaller batches to screen everything."
    )

if not outcome.results:
    st.error("No valid molecules were found in the input.")
    if outcome.problems:
        st.dataframe(
            pd.DataFrame([{"Source": p.source, "Position": p.position, "Problem": p.reason}
                          for p in outcome.problems]),
            width="stretch", hide_index=True,
        )
    st.stop()

out_of_domain = [r for r in outcome.results if not r.in_domain]

metric_columns = st.columns(5)
metric_columns[0].metric("Molecules", len(outcome.results))
metric_columns[1].metric("GI absorbed", sum(1 for r in outcome.results if r.in_domain and r.gia))
metric_columns[2].metric("BBB permeant", sum(1 for r in outcome.results if r.in_domain and r.bbb))
metric_columns[3].metric("Out of domain", len(out_of_domain))
metric_columns[4].metric("Not parsed", len(outcome.problems))

# ---- Prodrug analogues (computed first so they can be drawn on the plot) ----
candidates: list[ProdrugCandidate] = []
if enable_prodrugs and selected_keys:
    names = [r.name for r in outcome.results]
    chosen = st.selectbox("Molecule to design prodrugs for", names, index=0)
    parent_result = next(r for r in outcome.results if r.name == chosen)
    with st.spinner("Enumerating analogues..."):
        candidates = run_prodrugs(parent_result.smiles, parent_result.name, selected_keys)
elif enable_prodrugs:
    st.info("Select at least one transformation in the sidebar.")

export_theme = "light" if light_export else DEFAULT_THEME

st.plotly_chart(
    interactive_figure(outcome.results, candidates, theme=DEFAULT_THEME),
    width="stretch",
    config={"displaylogo": False},
)

st.subheader("Results")
frame = results_frame(outcome.results)
st.dataframe(frame, width="stretch", hide_index=True)

download_columns = st.columns(3)
download_columns[0].download_button(
    "Download CSV", data=frame.to_csv(index=False).encode("utf-8"),
    file_name="boiled_egg_results.csv", mime="text/csv",
)
download_columns[1].download_button(
    "Download plot (PNG)",
    data=figure_bytes(
        static_figure(outcome.results, candidates, annotate=annotate, theme=export_theme),
        "png",
    ),
    file_name="boiled_egg_plot.png", mime="image/png",
)
download_columns[2].download_button(
    "Download plot (PDF)",
    data=figure_bytes(
        static_figure(outcome.results, candidates, annotate=annotate, theme=export_theme),
        "pdf",
    ),
    file_name="boiled_egg_plot.pdf", mime="application/pdf",
)

if candidates:
    st.subheader(f"Prodrug analogues of {candidates[0].parent.name}")
    st.caption(
        "Candidates for a chemist to evaluate. The descriptor shift is predicted; "
        "whether the promoiety is actually cleaved in vivo, and the stability, "
        "toxicity and synthesizability of the analogue, are not."
    )
    prodrug_frame = pd.DataFrame([c.as_row() for c in candidates]).rename(
        columns={
            "transformation": "Transformation", "intent": "Intent",
            "analogue_smiles": "Analogue SMILES", "analogue_mw": "MW",
            "tpsa": "TPSA", "wlogp": "WLogP", "delta_tpsa": "\u0394TPSA",
            "delta_wlogp": "\u0394WLogP", "gia": "GI absorption", "bbb": "BBB",
            "verdict": "Verdict", "equivalent_sites": "Equivalent sites",
            "cleaved_by": "Cleaved by",
        }
    ).drop(columns=["parent"])
    st.dataframe(prodrug_frame, width="stretch", hide_index=True)
    st.download_button(
        "Download analogues (CSV)",
        data=prodrug_frame.to_csv(index=False).encode("utf-8"),
        file_name="boiled_egg_prodrugs.csv", mime="text/csv",
    )
elif enable_prodrugs and selected_keys:
    st.info("No applicable masking sites were found on this molecule.")

if out_of_domain:
    with st.expander(f"Out of applicability domain ({len(out_of_domain)})"):
        st.dataframe(
            pd.DataFrame([{"Name": r.name, "SMILES": r.smiles, "Reason": r.domain_note}
                          for r in out_of_domain]),
            width="stretch", hide_index=True,
        )

if outcome.problems:
    with st.expander(f"Records that could not be read ({len(outcome.problems)})"):
        st.dataframe(
            pd.DataFrame([{"Source": p.source, "Position": p.position, "Problem": p.reason}
                          for p in outcome.problems]),
            width="stretch", hide_index=True,
        )

with st.expander("Model scope and limitations"):
    st.markdown(
        """
The BOILED-Egg model classifies a molecule from two descriptors, TPSA and WLogP.
It is a fast screening aid for early-stage work, not a substitute for experimental
ADME data or a mechanistic permeability model.

- Predictions are only as good as the input structures.
- Active transport, efflux and metabolism are not modelled at all.
- Molecules flagged *out of applicability domain* are reported as **Unreliable**
  rather than given a confident label.
- TPSA here is RDKit's implementation with sulfur and phosphorus included, which
  can differ by a few units from the value SwissADME reports for the same molecule.
  A molecule sitting very near a boundary may therefore be classified differently
  by the two tools.
"""
    )
