# Bodi Shaibat · Research

[Hexagon](https://hexagonmath.org/users/user_ee09f4e4-8e48-41d5-a96d-3b2ea597d6bc) · [ORCID](https://orcid.org/0009-0007-8783-7960) · [BibTeX](references.bib) · [Version catalogue](versions.json) · [Checksums](SHA256SUMS)

**17 preprints · 20 public versions** · Mathematics and theoretical physics

Each title opens the paper's Hexagon record, including its abstract, author statements, AI disclosures and revision history. The PDF and LaTeX links open the corresponding files in this repository. An earlier version is listed where one exists.

[Conformal field theory](#conformal-field-theory) · [Matrix models and gravity](#matrix-models-and-gravity) · [Analysis and number theory](#analysis-and-number-theory) · [Computational checks](#computational-checks)

## Conformal field theory

Paper | Hexagon | Files | Earlier
:--- | :--- | :--- | :---
[A gap above one in the central charges of compact conformal field theories](https://hexagonmath.org/2612.05572v1) | 2612.05572v1 | [PDF](papers/2612.05572/v1/paper.pdf) · [TeX](papers/2612.05572/v1/main.tex) | —
[Virasoro representations on the punctured circle](https://hexagonmath.org/2612.04018v1) | 2612.04018v1 | [PDF](papers/2612.04018/v1/paper.pdf) · [TeX](papers/2612.04018/v1/main.tex) | —
[Strong locality of simple unitary vertex operator algebras](https://hexagonmath.org/2612.03818v1) | 2612.03818v1 | [PDF](papers/2612.03818/v1/paper.pdf) · [TeX](papers/2612.03818/v1/main.tex) | —
[Positive modular measures at the Virasoro threshold](https://hexagonmath.org/2612.03056v1) | 2612.03056v1 | [PDF](papers/2612.03056/v1/paper.pdf) · [TeX](papers/2612.03056/v1/main.tex) | —
[Counting states in conformal nets by measurements on separated caps](https://hexagonmath.org/2612.03024v2) | 2612.03024v2 | [PDF](papers/2612.03024/v2/paper.pdf) · [TeX](papers/2612.03024/v2/main.tex) | [v1 PDF](papers/2612.03024/v1/paper.pdf) · [TeX](papers/2612.03024/v1/main.tex)
[Point fields from conformal nets in three or more dimensions](https://hexagonmath.org/2612.03016v1) | 2612.03016v1 | [PDF](papers/2612.03016/v1/paper.pdf) · [TeX](papers/2612.03016/v1/main.tex) | —

## Matrix models and gravity

Paper | Hexagon | Files | Earlier
:--- | :--- | :--- | :---
[What five gravitons see that four miss](https://hexagonmath.org/2612.09089v1) | 2612.09089v1 | [PDF](papers/2612.09089/v1/paper.pdf) · [TeX](papers/2612.09089/v1/main.tex) · [Python](papers/2612.09089/v1/anc) | —
[From matrices to membranes with integer multiplicity](https://hexagonmath.org/2612.09060v1) | 2612.09060v1 | [PDF](papers/2612.09060/v1/paper.pdf) · [TeX](papers/2612.09060/v1/main.tex) · [Python](papers/2612.09060/v1/anc) | —
[A positive matrix regulator for JT gravity](https://hexagonmath.org/2612.04052v1) | 2612.04052v1 | [PDF](papers/2612.04052/v1/paper.pdf) · [TeX](papers/2612.04052/v1/main.tex) | —
[Eleven-dimensional supervertices below sixteen derivatives](https://hexagonmath.org/2612.03281v1) | 2612.03281v1 | [PDF](papers/2612.03281/v1/paper.pdf) · [TeX](papers/2612.03281/v1/main.tex) · [Python](papers/2612.03281/v1/anc) | —
[The bottom of the continuous spectrum of supersymmetric matrix mechanics](https://hexagonmath.org/2612.03032v2) | 2612.03032v2 | [PDF](papers/2612.03032/v2/paper.pdf) · [TeX](papers/2612.03032/v2/main.tex) | [v1 PDF](papers/2612.03032/v1/paper.pdf) · [TeX](papers/2612.03032/v1/main.tex)
[Five-graviton scattering from the rank-three BFSS Hamiltonian](https://hexagonmath.org/2612.02982v2) | 2612.02982v2 | [PDF](papers/2612.02982/v2/paper.pdf) · [TeX](papers/2612.02982/v2/main.tex) | [v1 PDF](papers/2612.02982/v1/paper.pdf) · [TeX](papers/2612.02982/v1/main.tex)

## Analysis and number theory

Paper | Hexagon | Files | Earlier
:--- | :--- | :--- | :---
[Global real solutions of the Painlevé II hierarchy](https://hexagonmath.org/2612.04038v1) | 2612.04038v1 | [PDF](papers/2612.04038/v1/paper.pdf) · [TeX](papers/2612.04038/v1/main.tex) | —
[Real degrees in the Selberg class](https://hexagonmath.org/2612.03803v1) | 2612.03803v1 | [PDF](papers/2612.03803/v1/paper.pdf) · [TeX](papers/2612.03803/v1/main.tex) | —
[A converse theorem in degree two from one or two prime moduli](https://hexagonmath.org/2612.03062v1) | 2612.03062v1 | [PDF](papers/2612.03062/v1/paper.pdf) · [TeX](papers/2612.03062/v1/main.tex) | —
[Selmer groups at one auxiliary prime and growth in cyclic fields](https://hexagonmath.org/2612.03059v1) | 2612.03059v1 | [PDF](papers/2612.03059/v1/paper.pdf) · [TeX](papers/2612.03059/v1/main.tex) | —
[First-prime uniqueness in the Selberg class](https://hexagonmath.org/2612.03047v1) | 2612.03047v1 | [PDF](papers/2612.03047/v1/paper.pdf) · [TeX](papers/2612.03047/v1/main.tex) | —

## Computational checks

[What five gravitons see that four miss](https://hexagonmath.org/2612.09089v1) includes [two Python scripts](papers/2612.09089/v1/anc). Run both with Python 3.12 and assertions enabled from the repository root.

~~~sh
python3 papers/2612.09089/v1/anc/critical_checks.py
python3 papers/2612.09089/v1/anc/gegenbauer_checks.py
~~~

The first script reproduces the first massive pole calculation and the stripped overlap of 4/9. The second checks the finite Gegenbauer coefficient calculations.

[From matrices to membranes with integer multiplicity](https://hexagonmath.org/2612.09060v1) includes a [sphere calculation](papers/2612.09060/v1/anc/sphere_check.py) from Section 6. With Python 3.10 or later and NumPy installed, run the following from the repository root.

~~~sh
python3 papers/2612.09060/v1/anc/sphere_check.py
~~~

The script tests the energy, orientation and probe index of finite matrix spheres, including pairs whose currents cancel.

[Eleven-dimensional supervertices below sixteen derivatives](https://hexagonmath.org/2612.03281v1) includes [four Python scripts](papers/2612.03281/v1/anc). Run them from the version directory with Python 3.12 and assertions enabled. The geometry script reads the accompanying manuscript.

~~~sh
cd papers/2612.03281/v1
python3 anc/certificates.py
python3 anc/characters.py
python3 anc/geometry.py
python3 anc/weights.py
~~~

The scripts check specific finite calculations. See the paper for their role in the argument.

## Versions and citation

Cite the version you read. The [BibTeX file](references.bib) includes an entry for each release. The directory names follow Hexagon version numbers, which can differ from revision numbers printed in a manuscript.

All PDFs and source files are copied directly from the public Hexagon releases. The [catalogue](versions.json) lists the original PDF and source download for each version. [SHA256SUMS](SHA256SUMS) covers the individual files under `papers/`. To compare a checkout with this snapshot, run `sha256sum -c SHA256SUMS` from the repository root.

The Hexagon records identify their deposit terms individually. This repository adds no blanket licence.
