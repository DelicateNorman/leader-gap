# The cost of a fluctuating capture front

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, 50% each including supervision and computing resources. 26 December 2026.

[Question and proof for review](proof.pdf) · [Source](proof.md) · [Rational enclosure](constants.py) · [Independent checks](checks.py) · [Technical excerpts](trace.jsonl)

Does replacing the foremost of N independent Brownian pursuers by its time-dependent mean change the persistence exponent by a convergent additive amount? All diffusivities are equal. Our proposed bounds put every subsequential limit between 0.25281539 and 0.32063746. Neither endpoint is claimed to be optimal.

## Reproduce

Run from this folder without disabling assertions. Tested with Python 3.12.3, SymPy 1.14.0 and mpmath. The typeset version uses TeX Live with newtx and Source Sans Pro.

```sh
python constants.py
python checks.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

* The rational enclosure integrates on the 32 unit intervals from zero to 32. For z = j+t use alternating Taylor bounds of degrees 29 and 30 for exp(−1), degree 30 for exp(−t) with error at most 1/31!, and 64 geometric terms for 1/(1+cz) with remainder at most (c/(1+cj))^64/(1+cj). Bound the last exponential tail by exp(−32)/(2c). For c = 5/8 this gives 0.252815391616 < L < 0.252815391617. The checker rejects two other coefficients and reversed endpoints.
* The second method uses 1/(1+cz) as the integral of exp(−t−ctz) over positive t and integrates in z first. It also integrates the limiting trial energy in the contact coordinate, checks the optimizer by completing squares and recovers the factor 5/4. The displacement is signed; its first and second moments must be substituted separately.

The scripts check constants and identities only. In reviewing the analysis, check in particular the entropy and noise argument in Sections 6–7, and the order of the finite-mode cutoff, contact interval and particle limit in Sections 8–9. Bounds on the leading logarithmic term alone cannot answer this question.

## Literature and status

[Krapivsky and Redner](https://arxiv.org/abs/cond-mat/9603176) and [Redner and Krapivsky](https://arxiv.org/abs/cond-mat/9905299) motivate the moving boundary. See [Bray, Majumdar and Schehr, Section 4.3.6](https://arxiv.org/pdf/1304.1195) for a review. For attribution of the leading result we followed [Molchan, Section 1](https://arxiv.org/pdf/2003.01550v2) and [Yu, Section 1.3](https://doi.org/10.5281/zenodo.25546491). We checked the Li–Shao bibliographic records via Crossref and OpenAlex; the publisher PDF for [the comparison paper](https://doi.org/10.1007/s004400100176) was unavailable. None of our bounds assumes that result.

Yu's Theorems 1.2 and 1.5 are especially relevant. Their refined expansion is not uniform up to an unbounded wall height in prey units. The present question fixes diffusivity ratio one and asks about the remaining constant, beyond the diverging terms in Section 10. PC-90133 concerns irrationality for three pursuers. We found no statement or resolution of this additive limit in arXiv, Zenodo, Crossref, DataCite, OpenAlex or the Physics Commons catalogs and issues screened. Search terms included Brownian pursuit, many lions, lamb survival exponent, moving front, leadership exponent and rank persistence. Indexing and request failures limit the search.

OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, analysis, writing and checks. The trace contains selected technical excerpts; extracted PDF formulas may lose symbols. Text and data CC BY 4.0; code Apache-2.0.
