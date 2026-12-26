# The Connecting Thread Theory (TBP)

**An Ab Initio 6D Unified Geometric Architecture for Quantum and Gravitational Metrics**

Cefiyana · Independent Interdisciplinary Researcher, Indonesia

[ORCID 0009-0008-4324-9515](https://orcid.org/0009-0008-4324-9515) · [Website](https://fiveleafclover.org/) · [Contact](mailto:cefiyana@fiveleafclover.org)

This repository is the manuscript-specific computational companion to the revised main theoretical paper, integrating research stages P1–P5. It provides the manuscript, figure assets, numerical results, technical records and verification code described in its Declarations.

**[Read the main manuscript (PDF, 38 pages)](TBP_Main_Manuscript/The_Connecting_Thread_Theory.pdf)** · [LaTeX source](TBP_Main_Manuscript/The_Connecting_Thread_Theory.tex) · [Original package guide (Indonesian)](TBP_Main_Manuscript/README.md)

## Scientific scope

TBP investigates whether a common relational geometry can connect quantities in particle physics, internal motion, energy transport and gravitational dilution. The revised manuscript develops the model's mathematical structure, evaluates its conditional numerical predictions and identifies tests and unresolved requirements.

The numerical reference values are drawn from the PDG, CODATA, Planck and experimental publications cited in the manuscript. No new primary experimental data are reported. The archived numerical calculations are results of the theoretical model, not independent experimental confirmation. In particular, the joint mass assignment has ratios outside the proposed ranges, an absolute clock remains an independent input, and a physical identification of the internal modes remains to be established. Consult the manuscript and stage-specific residual and decision registers for the scope of each result.

The seven companion phenomenological studies and their standalone empirical-audit pipelines are outside the scope of this edition.

## Repository contents

The author-supplied distribution is preserved under `TBP_Main_Manuscript/` with its original file names, relative paths and SHA-256 manifest.

| Path (within the distribution) | Contents |
| --- | --- |
| [The_Connecting_Thread_Theory.pdf](TBP_Main_Manuscript/The_Connecting_Thread_Theory.pdf) | Revised main theoretical manuscript |
| [The_Connecting_Thread_Theory.tex](TBP_Main_Manuscript/The_Connecting_Thread_Theory.tex) | Editable manuscript with embedded bibliography |
| [figures/](TBP_Main_Manuscript/figures) | Figures 1–6 in PDF and PNG (600 dpi) |
| [data/P1/](TBP_Main_Manuscript/data/P1) · [P2/](TBP_Main_Manuscript/data/P2) · [P3/](TBP_Main_Manuscript/data/P3) · [P4/](TBP_Main_Manuscript/data/P4) · [P5/](TBP_Main_Manuscript/data/P5) | Technical LaTeX sources, scientific registers and numerical results by research stage |
| [data/protected.csv](TBP_Main_Manuscript/data/protected.csv) | Historical integrity register of 15 external files; the underlying seven studies and B41 archive are not included |
| [notes/](TBP_Main_Manuscript/notes) | Integration notes, provenance, source map, equation and content indexes, typesetting and replay records |
| [verification/](TBP_Main_Manuscript/verification) | Offline integrity checks, P5 numerical replay, model modules, figure-generation scripts and pinned requirements |
| [SHA256SUMS.txt](TBP_Main_Manuscript/SHA256SUMS.txt) | SHA-256 manifest for the 184 supplied payload files |

Selected numerical records:

- [P5 comparison table](TBP_Main_Manuscript/data/P5/results/comparison111.csv): 111 historical entries, including 39 reference comparisons. Blank particle assignments must not be interpreted as established identities.
- [Phase and transfer data](TBP_Main_Manuscript/data/P5/results/link.csv) and [pole series](TBP_Main_Manuscript/data/P5/results/poles.csv): inputs for Figure 6.
- [Provenance](TBP_Main_Manuscript/notes/provenance.json): source distributions and historical checks; not all earlier source distributions are part of this repository.

## Verification and reproduction

Run the commands from the repository root. The first check uses only the Python standard library and should be run before editing or rebuilding the distribution:

```bash
cd TBP_Main_Manuscript
python -B verification/check.py
```

The check verifies file hashes, manuscript structure, equation labels, figures and selected mathematical and numerical relations. It checks the included protected-file register, not the unavailable external files themselves.

For computational reproduction, use Python 3.12 and the supplied dependency versions in an isolated environment:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r verification/requirements.txt
python -B verification/TBP_Legacy_Restored.py --check
python -B verification/replay.py
```

The replay regenerates the included P5 dynamic calculations in a temporary directory and compares the results with the supplied reference files byte for byte. The original distribution records reproduction of 16 output files. Exact floating-point bytes may differ across platforms and library builds. Full historical regeneration of all P1–P5 research stages requires the earlier distributions identified in the provenance record; this is not a claim that the entire historical workflow is executable from this package alone.

For figure regeneration, use a working copy of the distribution:

```bash
python -B verification/TBP_Legacy_Restored.py
python -B verification/figure_6.py figure6_new
```

The figure scripts write separate outputs rather than replacing the manuscript edition's supplied figures.

## Building the manuscript

Build in a separate working copy to preserve the distributed PDF and its checksums. From the directory containing the main LaTeX source, keep the `figures/` directory alongside it and run pdfLaTeX three times:

```bash
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode The_Connecting_Thread_Theory.tex
```

The supplied main source contains its bibliography and does not require BibTeX, Python or online data for compilation. See the [original package guide](TBP_Main_Manuscript/README.md) for TeX Live requirements and Overleaf instructions. The separate P1–P5 technical sources use XeLaTeX.

## Citation and version history

Cefiyana. (2026). *The Connecting Thread Theory: An Ab Initio 6D Unified Geometric Architecture for Quantum and Gravitational Metrics.* Revised P1–P5 theoretical manuscript and accompanying computational archive. Cite the manuscript and the exact Git commit used for computational reproduction.

The earlier project framework referenced in the manuscript's Code availability declaration is preserved in [the pre-migration Git snapshot](https://github.com/cefiyana-clover/TBP-Computational-Framework/tree/372bd060c4f90eeef917bfb50ebb9b19a119322f). The current default branch is dedicated to the main theory manuscript. The earlier README declared GPLv3 for its Python code; this migration does not assign a new license to the supplied manuscript distribution.
