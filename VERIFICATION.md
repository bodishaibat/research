[Bodi Shaibat](README.md) / Research archive

# Verification

This page covers Lean proofs and selected finite calculations. The full analytical arguments remain subject to mathematical review. See the individual [records](CATALOGUE.md) for authorship, AI use and the extent of human checking.

## File integrity

The [version catalogue](versions.json) records the PDF and source URLs for each edition. [SHA256SUMS](SHA256SUMS) covers all 83 files in the paper directories. From the root of a checkout with the original line endings, run

```sh
sha256sum -c SHA256SUMS
```

A match confirms that the local files agree with the archived bytes.

## Supergravity above half supersymmetry

The [reading guide](preprints/above-half.md) covers the [full manuscript](papers/zenodo-25860130/v1/paper.pdf) and the [short account](papers/zenodo-25860130/v1/short.pdf). The [reproduction instructions](papers/zenodo-25860130/v1/README.txt) list the commands for six Python programs and three Lean files. The [Zenodo record](https://doi.org/10.5281/zenodo.25860130) includes both PDFs and the source archive.

In Section 4.2 of the short account the metric stays fixed as the flux changes. Run [transport.py](papers/zenodo-25860130/v1/full/anc/transport.py) alongside [killing_clifford.py](papers/zenodo-25860130/v1/full/anc/killing_clifford.py) to check which of the four extra spinors survive. The counts including the sixteen standard spinors are 20 at zero parameter and 16 otherwise. The calculations test particular examples and algebraic steps. They do not establish that the list covers every background.

## Eleven-dimensional supergravity

The [reading guide](preprints/supergravity.md) maps the arguments to the examples. The [archived source](papers/zenodo-25785906/v1) reproduces the [Zenodo deposit](https://doi.org/10.5281/zenodo.25785906) with the source ZIP unpacked and the PDF named `paper.pdf`. See the [README](papers/zenodo-25785906/v1/README.txt) for build instructions and expected results.

Run the checks from the repository root with Python 3.12 and Lean 4.33.1 through elan. Keep Python assertions enabled.

```sh
cd papers/zenodo-25785906/v1/checks
python3 killing_clifford.py
python3 supersymmetry_gap.py
python3 screen_algebra.py
python3 nw8_sign.py
lean +leanprover/lean4:v4.33.1 SupersymmetryGap.lean
```

Compare the output with the text files in the same directory. For equation (55) the successive kernel dimensions are 4, 2 and 2. The second sign test shows why matching dimensions alone can miss a change in the spinor space. Lean covers selected algebraic implications. The geometric classification requires the arguments in the manuscript.

## Finite-field Kakeya

[A uniform Kakeya maximal inequality for planes over finite fields](preprints/finite-field-kakeya.md) includes a Lean 4 formalisation of the plane estimates and the sharp line-chart moment bound. The archived PDF is the [Zenodo edition](https://doi.org/10.5281/zenodo.25712158), which also supplies the original Lean project. The [dedicated repository](https://github.com/bodishaibat/finite-field-kakeya) gives build instructions for the separate GitHub port. See the [four formal statements](https://github.com/bodishaibat/finite-field-kakeya/blob/32e38ac60baee882b04c189103e373fc077ea873/Challenge.lean) and the [mechanical verification run](https://github.com/PalomarRegistry/PalomarSubmission/actions/runs/52279654516).

## Kac-Smilga

[Which bound states survive the massless limit?](preprints/kac-smilga.md) includes three programs. Run them from the repository root with Python 3.12, NumPy and assertions enabled.

```sh
python3 papers/2612.09109/v1/anc/angular.py
python3 papers/2612.09109/v1/anc/exceptional.py
python3 papers/2612.09109/v1/anc/triality.py
```

All three completed with Python 3.12.14 and NumPy 2.3.5. The following values help compare runs.

| Program | Check | Selected output |
| --- | --- | --- |
| [angular.py](papers/2612.09109/v1/anc/angular.py) | Spin decomposition and rotation identities | Dimensions 44, 84 and 128 |
| [exceptional.py](papers/2612.09109/v1/anc/exceptional.py) | Distinguished triples for G₂, F₄, E₆, E₇ and E₈ | Counts 2, 4, 3, 6 and 11 |
| [triality.py](papers/2612.09109/v1/anc/triality.py) | Residual character at the identity, a transposition and a three-cycle | Traces 2, 2 and 2 |

These calculations leave the spectral limit and the control of escaping states to the proof.

## Free group algebras

[One relation in free group algebras and their tensor products](preprints/free-group-algebras.md) has a [companion deposit](https://doi.org/10.5281/zenodo.25679348) with a proof outline, an integer certificate and verification scripts. The certificate tests the identity in the seven-term construction. It does not settle the minimum support size or the division-ring theorem.

## Five gravitons

[What five gravitons see that four miss](preprints/five-gravitons.md) includes [two Python scripts](papers/2612.09089/v1/anc). Run both with Python 3.12 and assertions enabled from the repository root.

~~~sh
python3 papers/2612.09089/v1/anc/critical_checks.py
python3 papers/2612.09089/v1/anc/gegenbauer_checks.py
~~~

The first script reproduces the first massive pole calculation and the stripped overlap of 4/9. The second checks the finite Gegenbauer coefficient calculations.

## Matrices and membranes

[From matrices to membranes with integer multiplicity](preprints/matrices-to-membranes.md) includes a [sphere calculation](papers/2612.09060/v1/anc/sphere_check.py) from Section 6. With Python 3.10 or later and NumPy installed, run the following from the repository root.

~~~sh
python3 papers/2612.09060/v1/anc/sphere_check.py
~~~

The script tests the energy, orientation and probe index of finite matrix spheres, including pairs whose currents cancel.

## Eleven-dimensional supervertices

[Eleven-dimensional supervertices below sixteen derivatives](https://hexagonmath.org/2612.03281v1) includes [four Python scripts](papers/2612.03281/v1/anc). Run them from the version directory with Python 3.12 and assertions enabled. The geometry script reads the accompanying manuscript.

~~~sh
cd papers/2612.03281/v1
python3 anc/certificates.py
python3 anc/characters.py
python3 anc/geometry.py
python3 anc/weights.py
~~~

The scripts check specific finite calculations. See the paper for their role in the argument.
