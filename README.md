# The Connecting Thread Theory (TBP)

**An Ab Initio 6D Unified Geometric Architecture for Quantum and Gravitational Metrics**

Cefiyana · Independent Interdisciplinary Researcher, Indonesia

[ORCID 0009-0008-4324-9515](https://orcid.org/0009-0008-4324-9515) · [Website](https://fiveleafclover.org/) · [Contact](mailto:cefiyana@fiveleafclover.org)

This repository provides the computational reproducibility materials and evidence for independent verification of the main theoretical manuscript, integrating research stages P1–P5. It includes numerical results, technical derivations, figure assets and verification code described in the manuscript’s Declarations. The manuscript itself is published separately on SSRN.

**[Read the theoretical manuscript on SSRN](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6953858)** · [Computational materials guide (Indonesian)](TBP_Main_Manuscript/README.md)

## Scientific scope and falsifiability

TBP investigates whether a common relational geometry can connect quantities in particle physics, internal motion, energy transport and gravitational dilution. The revised manuscript develops the model's mathematical structure, evaluates its conditional numerical predictions and identifies tests and unresolved requirements.

The numerical reference values are drawn from the PDG, CODATA, Planck and experimental publications cited in the manuscript. No new primary experimental data are reported. The archived numerical calculations are results of the theoretical model, not independent experimental confirmation. In particular, the joint mass assignment has ratios outside the proposed ranges, an absolute clock remains an independent input, and a physical identification of the internal modes remains to be established. Consult the manuscript and stage-specific residual and decision registers for the scope of each result.

The seven companion phenomenological studies and their standalone empirical-audit pipelines are outside the scope of this repository. Reproducing a computation tests its numerical and mathematical consistency; independent observations and experiments are still required to test empirical predictions and potentially falsify the theory.

## Repository contents

The computational materials are organized under `TBP_Main_Manuscript/`. The original stage data, derivations, figure assets and model modules remain byte-identical to the supplied research distribution; the main manuscript PDF and editable LaTeX are not included in the current branch. The manifest covers the current computational package.

| Path (within the distribution) | Contents |
| --- | --- |
| [figures/](TBP_Main_Manuscript/figures) | Figures 1–6 in PDF and PNG (600 dpi) |
| [data/P1/](TBP_Main_Manuscript/data/P1) · [P2/](TBP_Main_Manuscript/data/P2) · [P3/](TBP_Main_Manuscript/data/P3) · [P4/](TBP_Main_Manuscript/data/P4) · [P5/](TBP_Main_Manuscript/data/P5) | Technical LaTeX sources, scientific registers and numerical results by research stage |
| [notes/](TBP_Main_Manuscript/notes) | Integration notes, provenance, source map, equation and content indexes, typesetting and replay records |
| [verification/](TBP_Main_Manuscript/verification) | Offline integrity checks, P5 numerical replay, model modules, figure-generation scripts and pinned requirements |
| [SHA256SUMS.txt](TBP_Main_Manuscript/SHA256SUMS.txt) | SHA-256 manifest for the current computational package |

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

The check verifies file hashes, the source-map hashes, equation-index and figure-pair consistency, and selected mathematical and numerical relations, including known out-of-range mass-ratio comparisons. It does not validate the external SSRN PDF or claim empirical confirmation. Historical typesetting metadata and equation indexes refer to the supplied P1–P5 edition; SSRN may serve a different revision or PDF representation.

For computational reproduction, use Python 3.12 and the supplied dependency versions in an isolated environment:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r verification/requirements.txt
python -B verification/TBP_Legacy_Restored.py --check
python -B verification/replay.py
```

The replay regenerates the included P5 dynamic calculations in a temporary directory and compares the results with the supplied reference files byte for byte. The replay requires the complete 16-file output set and compares it against the archived results. Exact floating-point bytes may differ across platforms and library builds. Full historical regeneration of all P1–P5 research stages requires the earlier distributions identified in the provenance record; this is not a claim that the entire historical workflow is executable from this package alone.

For figure regeneration, use a working copy of the distribution:

```bash
python -B verification/TBP_Legacy_Restored.py
python -B verification/figure_6.py figure6_new
```

The figure scripts write separate outputs rather than replacing the manuscript edition's supplied figures.

## Independent testing

Researchers may inspect the assumptions, derivations, recorded limitations, and numerical controls; reproduce the supplied tests; and implement independent calculations using the documented relations and boundary conditions. Agreement with the archived results is not evidence that the model is uniquely supported by nature. In particular, use the stage-specific decision and residual registers and the manuscript's proposed tests to assess the predictions and possible counterexamples. Report discrepancies with the exact commit, environment and relevant test case so that results can be examined independently.

## Citation and version history

Cefiyana. (2026). *The Connecting Thread Theory: An Ab Initio 6D Unified Geometric Architecture for Quantum and Gravitational Metrics.* [SSRN abstract 6953858](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6953858). Cite the manuscript revision accessed on SSRN and the exact Git commit used for computational reproduction. The [original edition metadata](TBP_Main_Manuscript/notes/typesetting.json) records the PDF hash of the author-supplied P1–P5 edition; no byte identity with the SSRN-hosted PDF is asserted.

The earlier project framework referenced in the manuscript's Code availability declaration is preserved in [the pre-migration Git snapshot](https://github.com/cefiyana-clover/TBP-Computational-Framework/tree/372bd060c4f90eeef917bfb50ebb9b19a119322f). The current default branch is dedicated to the main theory manuscript. The earlier README declared GPLv3 for its Python code; this repository reorganization does not assign new license terms to the supplied computational materials.
