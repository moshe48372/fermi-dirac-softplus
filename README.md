# Certified near-minimax shifted softplus–polynomial approximations to the Fermi–Dirac integral F₁/₂, with other orders

**Moshe Barak** — independent researcher · 22 December 2026 · Version 2 (corrected) · Licence: CC BY 4.0

**Paper (Zenodo, open access):** https://doi.org/10.5281/zenodo.25526857
(record: https://zenodo.org/records/25526857)

This repository is the public code-and-paper mirror for that preprint:
the paper PDF, the manuscript source, and the full reproducibility
archive (fitting + Arb certification scripts, JSON certificates,
benchmark, figure data) are in this repo.

## The headline formula

For the Fermi–Dirac integral in the unnormalized convention
`F₁/₂(η) = −Li₃/₂(−e^η)`, valid for **all real η**, one smooth,
branch-free expression:

```
s = log(1 + e^(η + b)),        b = −0.2547653
F̂(η) = s · ( Σ_{j=0..8} a_j s^j )^(1/16)
```

| j | a_j |
|---|---|
| 0 | 58.923783280714126 |
| 1 | 41.350342026135536 |
| 2 | 42.62757235905364 |
| 3 | 11.234654467090888 |
| 4 | 8.252605282738926 |
| 5 | 1.2427428473043065 |
| 6 | 0.4041034158638993 |
| 7 | 0.06429427760083474 |
| 8 | 0.010515279095575867 |

All `a_j > 0`. Four coefficients are locked exactly by the two
asymptotic ends; five coefficients and the shift are fitted — six
fitted parameters, ten stored constants as printed. Use the
coefficients at full precision (or the certified rounded form in the
paper, §5.3/§5.4); rounding `b` without recomputing the locked
coefficients breaks the lock cancellation.

## Certified accuracy (all of ℝ)

By ball-arithmetic (Arb) certification over a core interval plus
proved tail bounds:

- Value: maximal relative error **≤ 9.46043000×10⁻⁶**, and the bound
  is tight — the supremum lies in
  [9.46042623×10⁻⁶, 9.46043000×10⁻⁶].
- Derivative (approximating `F₋₁/₂(η) = −Li₁/₂(−e^η)`): maximal
  relative error **≤ 4.788926×10⁻⁵**.
- Near-minimax in its class: over all shifts and nonnegative
  coefficients satisfying the two-end locks, the minimax value E₈*
  satisfies 9.460424×10⁻⁶ ≤ E₈* ≤ 9.460430×10⁻⁶ (lower bound by a
  divided-difference dual certificate). No optimality outside this
  class is claimed.
- Companions: m=7 certified 7.84242785×10⁻⁵ / 2.937628×10⁻⁴;
  m=9 certified 7.35192943×10⁻⁶ / 3.902557×10⁻⁵; a simpler unshifted
  member at 1.01862118×10⁻⁴ / 3.38739577×10⁻⁴; the same family at
  other orders, certified |e| ≤ 1.63360071×10⁻⁵ (p=5/2) and
  ≤ 1.79866643×10⁻⁵ (p=7/2), p=1/2 via the headline derivative.
- A five-significant-figure rounded form is certified at
  |e_F| ≤ 9.57×10⁻⁶, |e_D| ≤ 4.78×10⁻⁵.
- Scalar double-precision C: ~38 ns (value) / ~44 ns (value and
  derivative), machine-specific.

## Honest scope

Piecewise rational schemes (Antia; Fukushima) are far more accurate
and faster and are the right choice when accuracy or speed is the
goal. The value claimed here is one smooth, branch-free, single
expression for all η with certified uniform value and derivative
bounds and near-optimality in its family. Among single global
branch-free formulas, Orly (Axioms 14(8):566, 2025) gives 4.04×10⁻⁵
(computed from his printed coefficients) with 14 coefficients and no
derivative bound. The softplus variable, the shift, and
root-of-polynomial forms are not new; the contribution is the
specific few-parameter form with both-ends locking, its certified
bounds including the derivative, and near-minimax optimality inside
the stated class. One limitation is disclosed in the paper: the
original Unger (1988) paper could not be obtained; its form is
discussed as reproduced in Boni et al. (2020).

## Contents

| File | What it is |
|---|---|
| `fermi-dirac-softplus-approximations.pdf` | The paper (same work as the Zenodo record). |
| `manuscript.md` | Manuscript source. |
| `fermi-dirac-reproducibility-archive.zip` | Fitting + certification scripts, JSON certificates, C benchmark, figure data, and its own README with reproduction commands and expected bounds. |
| `CITATION.cff` | Citation metadata (points at the Zenodo DOI). |

To verify: unzip the archive and follow its README, e.g.
`python3 certify_headline.py` (needs `python-flint`, NumPy, SciPy)
reproduces the headline bounds above.

## Citation

> Moshe Barak, *Certified near-minimax shifted softplus–polynomial
> approximations to the Fermi–Dirac integral F₁/₂, with other
> orders*, Zenodo, 22 December 2026.
> DOI: [10.5281/zenodo.25526857](https://doi.org/10.5281/zenodo.25526857)

## AI-use disclosure

Generative AI systems assisted in proposing candidate formula forms,
fitting, literature search, and drafting. All numerical claims were
checked by the author with ball-arithmetic (Arb/python-flint)
certification as described in the paper (§7); the author takes full
responsibility for the content, including references. No AI system
is an author.

No funding was received for this work, and the author declares no
conflicts of interest.
