# BOILED-Egg Web

[![tests](https://github.com/rishavranjan808/BOILED_EGG_WEB_APP/actions/workflows/test.yml/badge.svg)](https://github.com/rishavranjan808/BOILED_EGG_WEB_APP/actions/workflows/test.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

A Streamlit web app that predicts gastrointestinal (GI) absorption and blood-brain
barrier (BBB) penetration of small molecules using the BOILED-Egg model, and
proposes **prodrug modifications** that move a molecule across those boundaries.

Upload `.sdf` or `.csv` files, or paste SMILES. The app standardizes each
structure, computes TPSA and WLogP, classifies the molecule against the GIA and
BBB regions, flags anything outside the model's applicability domain, and shows
the results as an interactive plot and a table.

**Scope.** This tool predicts absorption and brain penetration from two
descriptors. It is a screening aid for early-stage work — shortlisting
candidates in a drug repurposing workflow, or deciding which analogue to
synthesize first — not a substitute for experimental ADME data, and not a drug
repurposing engine by itself.

## Attribution

This project is a modified version of
[pyBOILEDegg](https://doi.org/10.5281/zenodo.4725530) by Bruce F. Milne
(Copyright 2021, GPL v3).

The BOILED-Egg model and the GIA/BBB ellipse coordinates come from
Daina & Zoete (2016).

### What is from the original

- The descriptor approach (TPSA with S and P included, WLogP via RDKit)
- The GIA and BBB ellipse coordinates and the point-in-polygon classification

### What I added

- A Streamlit interface taking multi-file `.sdf`, `.csv` and pasted SMILES input
- **Prodrug design**: reaction-SMARTS masking of polar groups, with each
  analogue re-scored and the permeability shift shown against its parent
- Structure standardization (salt stripping, neutralization) before descriptors
- An applicability-domain check that reports *Unreliable* instead of guessing
- An interactive Plotly figure with hover detail, a dark UI theme with matching
  plot palettes, plus PNG, PDF and CSV export
- Per-record SDF parsing, so one malformed record no longer discards the rest
  of the file
- A test suite with reference molecules, CI across Python 3.11-3.13, and a
  container image

## How it works

1. Every input structure is standardized: the largest fragment is kept and
   neutralized, so a hydrochloride salt is scored as its free base rather than
   as the mixture. `chembl_structure_pipeline` is used when installed, otherwise
   RDKit's own standardizer; the app shows which one is active.
2. TPSA is calculated with RDKit (`Descriptors.TPSA`, including sulfur and
   phosphorus contributions).
3. WLogP (Wildman-Crippen LogP) is calculated with RDKit (`Descriptors.MolLogP`).
4. Each molecule becomes a point (TPSA, WLogP). Shapely checks whether the point
   falls inside the GIA polygon (the "white") or the BBB polygon (the "yolk").
   Points on a boundary count as inside.
5. Molecules outside the model's applicability domain are labelled
   **Unreliable** rather than given a confident prediction.

### Prodrug design

For a molecule that falls outside the GIA region, the useful question is not
"is it absorbed?" but "what would make it absorbed?". Selecting a molecule and
enabling prodrug enumeration applies these masking chemistries:

| Transformation | Promoiety | Cleaved by | Intent |
| --- | --- | --- | --- |
| Carboxylic acid to methyl ester | methyl | carboxylesterases | permeability |
| Carboxylic acid to ethyl ester | ethyl | carboxylesterases | permeability |
| Carboxylic acid to POM ester | pivaloyloxymethyl | esterases, then spontaneous collapse | permeability |
| Aliphatic alcohol to acetate | acetyl | carboxylesterases | permeability |
| Phenol to acetate | acetyl | carboxylesterases | permeability |
| Amine to ethyl carbamate | ethoxycarbonyl | hepatic amidases | permeability |
| Amine to acetamide | acetyl | amidases | permeability |
| Hydroxyl to phosphate monoester | phosphate | alkaline phosphatase | solubility |

Each analogue is re-scored and plotted as a diamond joined to its parent, with
the classification change reported as a verdict (*Gains GI absorption*,
*Loses BBB penetration*, and so on). Modifications at chemically equivalent
sites collapse into a single row with a site count.

**These are candidates for a chemist to evaluate.** The tool predicts the
descriptor consequence of a modification. It does not predict whether the
promoiety is actually cleaved in vivo, nor the stability, toxicity or synthetic
accessibility of the analogue — and those are what decide whether a prodrug works.

## Installation

```bash
git clone https://github.com/rishavranjan808/BOILED_EGG_WEB_APP.git
cd BOILED_EGG_WEB_APP
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

RDKit installs from pip as `rdkit`. If that fails on your system, install it
with conda instead: `conda install -c conda-forge rdkit`.

### Docker

```bash
docker build -t boiled-egg-web .
docker run -p 8501:8501 boiled-egg-web
```

## Usage

```bash
streamlit run frontend.py
```

Open <http://localhost:8501>.

### Input

| Format | Notes |
| --- | --- |
| `.sdf` | One or more molecules. Names are read from the title line, then from common SD tags, then as `filename#position`. |
| `.csv` | Needs a SMILES column (`smiles`, `canonical_smiles`, `structure`, ...). A name column is used when present. |
| Pasted SMILES | One per line, with an optional name after a space. Blank lines and `#` comments are ignored. |

Limits: 20 MB per file and 5,000 molecules per run. Files that are not readable,
and records RDKit cannot parse, are listed on the results page rather than
dropped silently.

### Output

| Output | Where |
| --- | --- |
| Interactive plot with GIA/BBB regions and hover detail | Shown in the browser |
| Results table (Name, Source, SMILES, TPSA, WLogP, MW, GIA, BBB, applicability) | Shown in the browser |
| Prodrug analogue table with the permeability shift | Shown in the browser |
| Plot as PNG or PDF, on a white or dark background | Download buttons |
| Results and analogues as CSV | Download buttons |

## Screenshots

![BOILED-Egg plot](https://raw.githubusercontent.com/rishavranjan808/BOILED_EGG_WEB_APP/main/BOILED_Egg.jpeg)

## Development

```bash
pip install -e ".[dev]"
pytest
```

The test suite pins reference descriptor values for known molecules, so an
RDKit upgrade that changes a descriptor is caught by CI rather than silently
changing predictions.

## Limitations

- The model uses only TPSA and WLogP, so it is an approximation. It does not
  replace experimental data or more detailed ADME models.
- Active transport, efflux (P-gp) and metabolism are not modelled.
- Predictions are only as good as the input structures.
- RDKit's TPSA can differ by a few units from the value SwissADME reports for
  the same molecule, so a compound sitting very near a region boundary may be
  classified differently by the two tools.
- Intended for local or internal use. If you deploy it publicly, put
  authentication in front of it.

## License

This project is licensed under the GNU General Public License v3.0, the same
license as the original pyBOILEDegg. See [LICENSE](LICENSE).

## References

- Daina, A. & Zoete, V. A BOILED-Egg To Predict Gastrointestinal Absorption and
  Brain Penetration of Small Molecules. *ChemMedChem* **11**, 1117-1121 (2016).
- Milne, B. F. *bfmilne/pyBOILEDegg*, version 1.0.0. Zenodo (2021).
  <https://doi.org/10.5281/zenodo.4725530>
- Bento, A. P. *et al.* An open source chemical structure curation pipeline
  using RDKit. *J. Cheminform.* **12**, 51 (2020).
