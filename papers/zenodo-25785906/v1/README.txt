Eleven-dimensional supergravity with more than 24 Killing spinors
Bodi Shaibat
Version 1.0, 30 December 2026

Article
=======

main.tex is self contained. The bibliography is included. From this directory run

    tectonic main.tex

The tested engine is Tectonic 0.17.0. Its first run needs access to the
usual TeX bundle unless the packages are already cached. The output is main.pdf.
The article requires no figures, shell escapes or generated mathematical data.
The programs below are independent of typesetting.

Reproduce the finite calculations
=================================

Change directory to checks. Use an unoptimised Python 3.10 or later with
assertions enabled. The reference runs used CPython 3.12.14. All Python
dependencies are in the standard library or in this directory. Keep the four
programs together. Run the following commands with your Python interpreter.

    python killing_clifford.py
    python supersymmetry_gap.py
    python screen_algebra.py
    python nw8_sign.py

Each program should exit successfully. The matching .txt files contain the
reference output. Dictionary or set ordering can vary between interpreters.

killing_clifford.py constructs the real Clifford calculation in section 2.8.
It checks the rank one projector, moments and sensitivity to rotation.
Here 'parallel spinor' means a solution of the Killing spinor equation.

supersymmetry_gap.py checks the wave examples, selected spinor identities
and enumerations in sections 3 to 6. For (33) the mean agrees on all 84
basis triples. Dropping the half term fails on 42 of them. In (55) the
successive kernel dimensions are 4, 2 and 2, so the count is 18. For the
Michelson wave the extra kernel has dimension 10 and the count is 26.

screen_algebra.py checks the screen restriction and mixed term in (40)
and (50), quaternionic data, the current identity (41) and a simple blade
commutator. Its coordinate signatures and index conventions are local.

nw8_sign.py reconstructs the spin matrices by left octonion multiplication.
For the example (20) use phi = W minus T and retain the minus in d_i.
The correct and reversed ranks are 15 and 16. For (55) the same nullities
can mask different subspaces. See the intersection test. The final two
tests check (56) and (57) by interpolation and the static wave (42).

Lean
====

From checks, with the Lean 4.33.1 toolchain installed, run

    lean +leanprover/lean4:v4.33.1 SupersymmetryGap.lean

The explicit toolchain syntax assumes elan. With that compiler already
selected, use lean SupersymmetryGap.lean. Only Init is imported. The file
lean.txt records the output of the axiom queries. The proof terms cover
selected algebraic implications including counterchecks on two tempting
simplifications.

Notation in program comments
============================

NW1 to NW8 correspond to sections 2.1 to 2.8, SG1 to SG12 to 3.1 to 3.12,
MB1 to MB9 to 4.1 to 4.9, NE1 to NE3 to 5.1 to 5.3 and QC1 to QC2 to
6.1 and 6.2. Parenthesised equation numbers follow main.tex.

Scope
=====

The geometric, analytic and representation theoretic arguments appear
in the article. No program establishes the full classification. Read
the contribution statement following section 7 for the roles of the
author, OpenAI Codex and ChatGPT.
