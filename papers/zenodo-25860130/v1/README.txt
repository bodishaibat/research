Highly supersymmetric backgrounds of eleven-dimensional supergravity
Bodi Shaibat
1 January 2027 · Zenodo 1.0
https://doi.org/10.5281/zenodo.25860130

Reading
=======
paper.pdf is the 91-page manuscript. Theorem 1 states the proposed
classification. Section 17 assembles the argument.
short.pdf is the 21-page companion, Eleven-dimensional supergravity above half supersymmetry.
Section 4.2 gives an example with one metric and two spinor counts.

Source
======
Both PDFs are the deposited files, renamed for the archive. The full/
and short/ directories preserve the layout and contents of the unpacked
Zenodo source ZIP. Each main.tex is self-contained. From this directory:

    tectonic full/main.tex
    tectonic short/main.tex

The output files are full/main.pdf and short/main.pdf. The first run
may need the standard TeX bundle. Pagination can vary with the engine.

Calculations
============
The Python checks used CPython 3.12.14 and NumPy 2.3.5. Keep the scripts
together and run with assertions enabled. From this directory:

    cd full/anc
    python killing_clifford.py
    python transport.py
    python half_curvature.py
    python godel.py
    python real_godel.py
    python godel_boundary.py

The first two scripts test examples in Section 3. For transport.py the
initial dimension is four. All four extra solutions survive for h = 0
and none survive for h nonzero. The curvature check concerns Section 14.
The last three scripts test the magnetic solutions and the threshold on
a fixed metric in Sections 15 and 19. In godel.py the three model counts
are 20, 20 and 18.

Run these commands in the same full/anc directory with elan and Lean
4.33.1. The files import Init and do not require mathlib.

    lean +leanprover/lean4:v4.33.1 Half.lean
    lean +leanprover/lean4:v4.33.1 HalfBase.lean
    lean +leanprover/lean4:v4.33.1 HalfGraph.lean

The Lean files establish selected algebraic implications. The geometric
reductions and the exhaustiveness of the classification require separate
mathematical assessment. For the scope of the claim see the first two
pages of the full manuscript.
