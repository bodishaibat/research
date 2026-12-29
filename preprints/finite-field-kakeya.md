[Bodi Shaibat](../README.md)  /  Harmonic analysis  /  28 December 2026

# A uniform Kakeya maximal inequality for planes over finite fields

**[Read the paper](../papers/2612.10216/v1/paper.pdf)** · [LaTeX](../papers/2612.10216/v1/main.tex) · [Zenodo DOI](https://doi.org/10.5281/zenodo.25712158) · [2612.10216v1](https://hexagonmath.org/2612.10216v1) · [Lean 4](https://github.com/bodishaibat/finite-field-kakeya)

Preprint v1 · 8 pages

Fix a function on a finite vector space. In each direction, slide a $k$-plane until the sum of the absolute values of the function on that plane is as large as possible. How large can these maxima be on average?

The paper proves Conjecture 4.13 of Ellenberg, Oberlin and Tao throughout the conjectured exponent range. The norm bound uses the same constant $5e$ for every finite field, ambient dimension and plane dimension.

For lines in dimension $d+1$ with directions $(1,y)$ over a field of order $q$, the optimal multiplier in the $(d+1)$st moment inequality is $(2-1/q)^d$. This sharp constant applies to that chart of directions.

## Where to start

Section 2 explains how to weight the slices of a plane so that a line estimate can control all the translates at once. Section 3 proves the slice bound. Section 4 gives the sharp line estimate and an equality example. Section 5 passes to all directions and exponents.

Section 6 maps the paper to the original [Lean development on Zenodo](https://doi.org/10.5281/zenodo.25712158). The [GitHub version](https://github.com/bodishaibat/finite-field-kakeya) separates the [statements](https://github.com/bodishaibat/finite-field-kakeya/blob/main/Challenge.lean) from the [proofs](https://github.com/bodishaibat/finite-field-kakeya/blob/main/Solution.lean).

---

**Authorship and review**  
Bodi Shaibat directed the research. OpenAI Codex developed the mathematical arguments, wrote the Lean formalisation and drafted the paper. ChatGPT assisted with mathematical review and editing. The text is primarily AI-generated. Human verification is partial.

[All preprints](../CATALOGUE.md) · [BibTeX](../references.bib) · [Citation and reuse](../CITATION.md) · [Corrections](../CORRECTIONS.md) · [Release history](../HISTORY.md)
