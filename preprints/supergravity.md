[Bodi Shaibat](../README.md) / Supergravity / 30 December 2026

# Eleven-dimensional supergravity with more than 24 Killing spinors

**[Read the paper](../papers/zenodo-25785906/v1/paper.pdf)** · [Hexagon](https://hexagonmath.org/2612.12146v1) · [Zenodo](https://doi.org/10.5281/zenodo.25785906) · [LaTeX](../papers/zenodo-25785906/v1/main.tex) · [Checks](../papers/zenodo-25785906/v1/checks) · [Reproduction instructions](../papers/zenodo-25785906/v1/README.txt)

Preprint · Version 1.0 · 36 pages

Eleven-dimensional supergravity allows at most 32 independent real Killing spinors. Michelson found a plane wave with 26. Can a solution have 27, 28 or 29? And is there a second way to have exactly 26?

## The proposed classification

Theorem 1 concerns smooth local bosonic solutions of classical eleven-dimensional supergravity without sources. Above 24 Killing spinors the proposed list has just two counts. At 26 the metric and flux agree locally with Michelson’s wave. At 32 the solution is maximally supersymmetric. The statement concerns local spinors. Global identifications can change the count.

## Where to start

- **Pages 1 and 2** give the statements, prior work and proof strategy. The two questions about Michelson’s solution appear on [page 17 of Gran, Gutowski and Papadopoulos](https://arxiv.org/pdf/1001.1103#page=17).
- **Section 3** treats the strict gap above 26. It considers every null direction because a single Penrose limit can gain supersymmetry.
- **Section 4** deals with equality. A quaternionic four-form in equation (47) survives the pointwise tests. Section 4.8 uses the flux equation to exclude it.
- **Section 5** treats 25 separately using triality.
- **Section 6** gives a short way into the calculations. In equation (55), four extra spinors pass the test at one instant. Only two survive transport, giving 18 in total. The [Python calculation](../papers/zenodo-25785906/v1/checks/supersymmetry_gap.py) reproduces that distinction.

## Contributions and scope of the checks

I directed the project. OpenAI Codex developed the arguments, wrote the programs and drafted the manuscript. A separate Codex session identified a sign error in an earlier example. ChatGPT assisted with the literature comparison and editing. The text is primarily AI generated, with partial human review. The [Lean file](../papers/zenodo-25785906/v1/checks/SupersymmetryGap.lean) proves selected algebraic steps. The classification itself is a proposed proof.

[Catalogue](../CATALOGUE.md) · [Verification](../VERIFICATION.md) · [Cite this edition](../references.bib)
