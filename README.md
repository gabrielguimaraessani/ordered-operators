# Sharp Sampling Thresholds for Ordered Differential Operators

Gabriel Magalhães Nunes Guimarães ([ORCID 0000-0001-6289-2233](https://orcid.org/0000-0001-6289-2233))

Mathematics preprint, version **1.0.0**, 29 December 2026. Licensed under [Creative Commons Attribution 4.0 International (CC-BY-4.0)](LICENSE).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25763116.svg)](https://doi.org/10.5281/zenodo.25763116)

- **Version DOI (v1.0.0):** [10.5281/zenodo.25763116](https://doi.org/10.5281/zenodo.25763116)
- **Concept DOI (all versions):** [10.5281/zenodo.25763115](https://doi.org/10.5281/zenodo.25763115)
- **Zenodo record:** [https://zenodo.org/records/25763116](https://zenodo.org/records/25763116)

## Abstract

An ordered product of m first-order operators p_i(x)D − λ_i has 4m parameters when the fields p_i are positive monic quadratics, the shifts are real and the initial states are unknown. For every choice of 4m distinct real nodes, the sample map is locally invertible almost everywhere. Yet for m ≥ 2 an open set of data admits at least m! different interpolating functions, each with a unique shortest representation. One further generic observation identifies almost every target even when the first 4m nodes are prescribed. The proof perturbs a common response with coincident fields and proves regularity at every permutation of its shifts. Two computer-assisted examples exhibit ambiguity at eight and twelve nodes.

## Read first

- [main.pdf](main.pdf) contains the ten-page manuscript. [main.tex](main.tex) is the editable source. Its bibliography is embedded.
- [supplement/SAMPLING.md](supplement/SAMPLING.md) and [supplement/SIX.md](supplement/SIX.md) are detailed derivations of the analytical argument and of the two finite certificates. All paths mentioned inside these notes are relative to the supplement.
- [supplement/README.md](supplement/README.md) documents the original research record. The five-page PDF there predates the manuscript. Use **main.pdf** as the primary paper. The two PDFs describe one investigation.
- [supplement/INVERSION.md](supplement/INVERSION.md), [THEORY.md](supplement/THEORY.md), [JETS.md](supplement/JETS.md) and [WEAK.md](supplement/WEAK.md) give optional extensions. Several of these use different observation models.

## Why this is a separate paper

The discrete ordered differences of [One more term identifies an ordered chain of rational differences](https://doi.org/10.5281/zenodo.25688384) motivate the sampling question. Here a probe measures a scalar solution of a real triangular differential system at a point. An ordinary scalar sample, an entire Taylor expansion and a known differential operator provide different information. The theorem concerns the first of these models. The research supplement also contains rational-activation material. The main result needs no pretrained network.

**Lead claim.** For every prescribed set of 4m distinct real nodes, the sample map is regular at almost every parameter. For m at least two, some open sets of data at those nodes have at least m! distinct interpolating functions. At almost every target, one additional generic sample separates the competitors when the first 4m nodes have already been fixed. Section 6.10 of [Sontag (2002)](https://doi.org/10.1007/s00332-002-0506-0) already gives the general fixed-target r+1 argument. The model-specific results are the every-design lower bound, the regularity calculation at coincident fields and the prescribed-prefix refinement.

## Replay

Work from this directory in a fresh Python environment. The numerical replay was tested with CPython 3.12.16 on Linux, GNU coreutils, Python assertions enabled and the package versions listed here.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh VERIFY.sh
~~~

The verifier checks the SHA-256 manifests and uses a temporary copy. It recalculates the two interval certificates from rational candidate centers, then reruns exact operator, jet and frozen-profile tests. Finally it compares key recorded noisy-panel summaries. Expected final message is "Interval certificates, exact algebra and archived panel checks passed."

With Python and SymPy alone, run the two certificate checks with the following command.

~~~sh
sh VERIFY.sh --intervals
~~~

The optional search for centers is separate from their verification. The archived noisy fitting trials do not establish the sampling theorem. To repeat the searches and optimizer panels, install the full dependencies and work in a disposable copy. The historical script also writes the earlier five-page overview and its figures and expects Linux Open Sans and DejaVu fonts.

~~~sh
python3 -m pip install -r supplement/requirements.txt
scratch=$(mktemp -d)
cp -R supplement "$scratch/experiment"
(cd "$scratch/experiment" && sh replay.sh)
~~~

Rebuild the manuscript with pdfLaTeX and Latin Modern on a standard TeX Live installation. The included build wrapper runs two passes in a temporary directory and updates main.pdf. Run it after checking the archive hashes because PDF metadata can change.

~~~sh
sh BUILD.sh
~~~

## Claims and evidence

| Manuscript section | Check or source | Scope |
|---|---|---|
| Theorem 1 and Sections 2–5 | Analytical proof in the paper and SAMPLING.md | Positive monic quadratic fields, real shifts, unknown initial states, exact nonadaptive samples and a known order bound |
| Section 6, Figure 1 | collision.py, data/collision_center.json and results/collision.json | The plot uses the center. The certified parameter lies in a small box around it. |
| Section 7 | collision.py, certify_six.py and the tail derivations in SAMPLING.md and SIX.md | The proof combines rational interval checks and human-verifiable growth and derivative estimates. |
| Section 8 | results/six_nodes.csv, results/six.csv, certify_six.py and results/certified_six.json | Six isolated solutions exist for one exact table. The selected extra node was screened numerically. |
| Section 9 | check.py and the recovery, single and joint CSV files under results | Archived simulations. Success counts depend on the loss, training protocol and available channels. |

These paths are relative to supplement. The mathematical content of the supplementary notes is preserved. The supplementary neural arrays are frozen rational-student coefficients inherited from an earlier study. The supplement also describes the origin of frozen arrays from an earlier project. Only their stored coefficients are needed for the profile checks. Training history was not independently reconstructed.

## Scope and limitations

The factorial lower bound holds on some open sets of data; it need not hold at every target. A permutation of identical fields alone would give only multiple descriptions of the same response, whereas the interpolating functions in the lower bound are distinct. Local invertibility, recovery of a generic target and simultaneous recovery are different properties.

The simultaneous bound of 8m samples is sufficient; its optimality remains open. The optimizer only supplies trial centers for the interval certificates. The archived noisy fitting trials do not establish the sampling theorem. This preprint has not undergone independent peer review, and no exhaustive assessment of priority is claimed.

## Citation and license

See [CITATION.cff](CITATION.cff) and [CITATION.bib](CITATION.bib). The manuscript, code, figures and data are released under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). Verify the complete repository with `sha256sum -c SHA256SUMS`.

## Background

- Gabriel Magalhães Nunes Guimarães. *One more term identifies an ordered chain of rational differences* (2026). [10.5281/zenodo.25688384](https://doi.org/10.5281/zenodo.25688384). This DOI identifies the earlier work.
