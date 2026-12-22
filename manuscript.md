# Certified near-minimax shifted softplus–polynomial approximations to the Fermi–Dirac integral F₁/₂, with other orders

**Moshe Barak**

Independent researcher

22 December 2026 · Version 1.0 · Licence: CC BY 4.0

## Abstract

We give single elementary formulas, valid for all real η,
approximating the Fermi–Dirac integral F₁/₂(η) = −Li₃/₂(−e^η)
(unnormalized convention). The headline approximant uses a shifted
softplus variable s_b = log(1+e^{η+b}), b = −0.2547653, in the form
F̂ = s_b(Σ_{j=0}^{8} a_j s_b^j)^{1/16} with all a_j > 0. Four
coefficients are locked exactly by the two asymptotic ends; five
coefficients and the shift are fitted — six fitted parameters,
ten stored constants as printed (nine in normalized form). By
ball-arithmetic (Arb) certification over a core interval plus
proved tail bounds, its maximal relative error on all of ℝ is at
most 9.46043000×10⁻⁶, and its derivative, approximating
F₋₁/₂(η) = −Li₁/₂(−e^η), has maximal relative error at most
4.788926×10⁻⁵; the value bound is tight, the supremum lying in
[9.46042623×10⁻⁶, 9.46043000×10⁻⁶]. The formula is near-minimax in
its class: over all shifts and nonnegative coefficients satisfying
the two-end locks, the minimax value E₈* satisfies
9.460424×10⁻⁶ ≤ E₈* ≤ 9.460430×10⁻⁶ (lower bound by a
divided-difference dual certificate, Arb-certified over the shift
range b ∈ [−½log 2, 0] forced by nonnegativity of the locked
coefficients); no optimality outside this class is claimed.
Companions with m=7 (five fitted parameters, certified
7.84242785×10⁻⁵ / 2.937628×10⁻⁴) and m=9 (seven fitted,
7.35192943×10⁻⁶ / 3.902557×10⁻⁵), a simpler unshifted member
certified at 1.01862118×10⁻⁴ / 3.38739577×10⁻⁴, and the same
family at other orders — certified |e| ≤ 1.63360071×10⁻⁵
(p=5/2) and ≤ 1.79866643×10⁻⁵ (p=7/2) at six fitted parameters
each, p=1/2 covered by the headline derivative — are also given.
A five-significant-figure rounded form is certified at
|e_F| ≤ 9.57×10⁻⁶, |e_D| ≤ 4.78×10⁻⁵. In scalar double-precision
C the headline evaluates in ~38 ns (value) / ~44 ns (value and
derivative), about 1.4× the cost of Bednarczyk's classical formula
at 400× smaller value error and 268× smaller derivative error
(timings machine-specific). Piecewise rational schemes (Antia;
Fukushima) are far more accurate and faster and are the right
choice when accuracy or speed is the goal; the value claimed here
is one smooth, branch-free, single expression for all η with
certified uniform value and derivative bounds and near-optimality
in its family. Among single global branch-free formulas, Orly
(Axioms 14(8):566, 2025) gives 4.04×10⁻⁵ (computed here from his
printed coefficients) with 14 coefficients and no derivative
bound. The softplus variable, the shift, and root-of-polynomial
forms are not new; the contribution is the specific
few-parameter form with both-ends locking, its certified bounds
including the derivative, and near-minimax optimality inside the
stated class.

**Keywords:** Fermi–Dirac integral; polylogarithm; elementary
approximation; minimax fit; softplus; certified error bound;
compact model.

## 1. Introduction

The Fermi–Dirac integral of order one-half appears, for example,
in the carrier density n = N_c F₁/₂(η) of semiconductor compact
modelling, where a formula that is smooth in η, has an analytic
derivative for Jacobians, and inverts easily is valued alongside
raw accuracy.

Two classes of approximation should be separated honestly.

(a) *Piecewise, high-accuracy schemes.* Van Halen–Pulfrey (1985),
Antia (1993), and Fukushima (2015) give piecewise rational
approximations reaching near machine precision. Antia's are
minimax rationals at 4-, 8-, and 12-digit accuracy tiers for the
orders −1/2, 1/2, 3/2, 5/2, with a stated maximal relative error
of 10⁻¹² for the top tier (as reported by Miralles & Van Riper);
the 8-digit tier is roughly three orders of magnitude more
accurate than the headline bound 9.46×10⁻⁶ of this paper.
Fukushima's forward procedure for F₁/₂ is a double-precision
piecewise minimax rational approximation described, in the
introduction of the companion inverse paper, as 15-digit accurate
and 6× faster than Macleod's FDP0P5. Fukushima also states the
design rationale plainly: piecewise rational forms are preferred
for speed, and compact formulas using division, roots,
non-integer powers, and exp/log are not advisable for CPU time.
That point is conceded here in full. When accuracy or speed is
the goal, the piecewise schemes are the right choice, and no
performance claim against Antia or Fukushima is made anywhere in
this paper. No comparison with GSL's piecewise implementation is
made; it belongs to the machine-precision class conceded above.

(b) *One-line, few-constant, branch-free formulas.* Bednarczyk &
Bednarczyk (1978), Aymerich-Humet et al., Unger (1988), Catapano
et al. (2022), Koroleva et al. (2017), and Orly (2025) are of this
kind; §3 gives the details and the concessions. They are valued
for smoothness (C^∞ on ℝ, no branch joins), an analytic
derivative, easy inversion, and drop-in use in compact models
and GPU kernels.

This paper is in class (b). The claim is the
simplicity/accuracy frontier at fixed parameter count, with
derivative accuracy and certification — not a computation-speed
or maximal-accuracy claim.

Contributions:

1. A shifted-softplus root form with six fitted parameters
   including the shift (nine to ten stored constants, counted in
   §5), Arb-certified all-ℝ bounds 9.46043000×10⁻⁶ (value) and
   4.788926×10⁻⁵ (derivative), with a tight value bound (§§5–7);
   m=7 and m=9 companions, likewise certified.
2. The unshifted both-ends-locked family s·P(s)^{1/(2m)},
   derivation of the locks (including the shifted lock that
   cancels the 1/η term), an m-scan, a c=0 ablation, and the
   finding that locking the Sommerfeld η⁻² coefficient is a bad
   trade (§§4–5).
3. A certification architecture: Arb core plus proved tails,
   with assumptions stated exactly (§7).
4. Derivative errors and bounds, equioscillation, certified
   rounded-coefficient variants, a cost/accuracy benchmark
   against the classical formula, stable branch-free evaluation,
   and Newton inversion (§§5, 8).
5. Near-minimax optimality of the m=8 headline inside its
   locked, nonnegative-coefficient class:
   E₈* ∈ [9.460424, 9.460430]×10⁻⁶ by a divided-difference dual
   certificate, Arb-certified over the whole shift range
   b ∈ [−½log 2, 0] (§6, Theorem 4; §7).
6. The same family at other orders: certified m=8 formulas for
   p=5/2 and p=7/2 (six fitted parameters each), p=1/2 via the
   headline derivative, and an honest failure statement for
   direct p=−1/2 (§9).

Non-claims, stated plainly: this is not the most accurate
method; the softplus variable is not new; the shift is not new;
root-of-polynomial and fractional-power forms are not new; the
fitting method (asymptotic locking plus minimax optimization) is
not new. Optimality is claimed only inside the exact class of
Theorem 4 (locked, nonnegative coefficients, b ∈ [−½log 2, 0]) —
not outside it, and not for m=7, m=9, or the other orders of §9,
where equioscillation is evidence only.

## 2. Conventions and asymptotics

Throughout, F₁/₂(η) := −Li₃/₂(−e^η), the **unnormalized**
convention (not divided by Γ(3/2) = √π/2). Its derivative is
F′₁/₂(η) = F₋₁/₂(η) := −Li₁/₂(−e^η); see DLMF §25.12 for the
Fermi–Dirac integral conventions. More generally
G_p(η) := −Li_p(−e^η), so the headline is p=3/2 and
G_p′ = G_{p−1}.

Write s(η) := log(1+e^η) (the softplus function; note s is itself
the order-zero Fermi–Dirac integral) and σ(η) := s′(η) =
1/(1+e^{−η}). Two equivalent shifted conventions are used, one
per formula, never mixed: s_b := log(1+e^{η+b}) with
b = −0.2547653 for the headline coefficients of §5.2, and the
normalized form t := log(1+e^{η−c}), c = −b, with prefactor e^c
(§5.1). The shift b is an exact decimal as printed; certification
is for the printed decimals, and rounding b without recomputing
the locked coefficients breaks the lock cancellation of §5.1 —
coefficients must be printed and used at full precision, or the
certified rounded form of §5.4 used instead.

Asymptotics. As η→−∞,
F₁/₂(η) = e^η − 2^{−3/2}e^{2η} + O(e^{3η}).
As η→+∞ (Sommerfeld expansion),
F₁/₂(η) = (4/(3√π)) η^{3/2} [1 + π²/(8η²) + O(η^{−4})];
there is no η^{1/2} (relative 1/η) term, and this absence is
what the a_{m−1} lock encodes (§§4–5).

All errors are relative: e_F = F̂/F − 1 and e_D = F̂′/F′ − 1,
maximal over η ∈ ℝ unless a grid or range is stated. Grid maxima
are never called bounds; certified bounds are labelled with
their assumptions (§7) and are quoted rounded up.

## 3. Prior art and honest concessions

| Formula | Fitted / stored | Global? | Maximal relative error | Note |
|---|---|---|---|---|
| Unger 1988 | 1 / 1 | No, finite range | — (see text) | Softplus quadratic as reproduced in Boni et al. (2020); original not obtained, limitation below |
| Catapano et al. 2022 | — | Yes | — | Scaled softplus power with a tanh switch; cited as a prior softplus use |
| Bednarczyk & Bednarczyk 1978 | 4 / 4 | Yes | 3.787911×10⁻³ (computed here); derivative 1.283850×10⁻² | Classical few-constant frontier; root-of-polynomial form already present |
| Aymerich-Humet et al. | 3 / 3 (j=1/2) | Yes | ~7×10⁻³ | General-order reciprocal-root form |
| Koroleva et al. 2017 | 8 coefficients (F₁/₂) | No, η∈[−10,10] | ≤3% reported on [−10,10] | exp(P₇(η)), polynomial in η itself; no softplus variable |
| Orly 2025 | 14 / 14 | Yes | 4.04×10⁻⁵ (computed here from printed coefficients) | Previous best single global branch-free formula found; no derivative bound given |
| Gluzman–Yukalov 2015 | — | — | 5% on F₀ | Root approximants interpolating both asymptotics, applied to F₀ |
| Karasiev–Chakraborty–Trickey 2015 | many | Yes | inverse mean error 0.0009% | Padé/log-Padé, asymptotic-constrained; inverse frontier |
| Van Halen–Pulfrey 1985; Antia 1993; Fukushima 2015 | many | Yes | near machine precision | Piecewise class; conceded on accuracy and speed |

**Unger (1988), with a stated limitation.** K. Unger,
"Reversible formulae to approximate Fermi integrals",
*physica status solidi (b)* 149(2), K141–K144 (1988). The
original paper could not be obtained by the author. The form
attributed to Unger here is as reproduced in Boni et al., WIAS
Preprint 2735 (2020), eq. (9) (published version: *Semicond.
Sci. Technol.* 35, 085032 (2020)): in normalized convention,
F_U = s + 0.1535 s² with s = log(1+e^η) — an unshifted quadratic
in the softplus variable, with one constant, a closed-form
inverse, the correct Boltzmann end, and the wrong degenerate end
(s² in place of η^{3/2}), hence finite-range only. No claim is
made about other formulae in Unger's paper, if any, and the
novelty statement below does not cover them. What the reproduced
form does establish, and is conceded, is that the softplus
variable itself is Unger's.

**Catapano et al. (2022)** use a scaled softplus power with a
tanh switch (*Solid-State Electronics* 194, 108319, with a 2023
correction). It is cited here solely as a prior use of a scaled
softplus; no formula or error figure for it is reproduced.

**Bednarczyk & Bednarczyk (1978)** is the classical
few-constant formula, already of root-of-polynomial type. On a
dense grid its maximal relative errors, computed here, are
3.787911×10⁻³ (value) and 1.283850×10⁻² (derivative); the
derivative figure, from the analytic derivative, is to the
author's knowledge first computed here. The headline formula of
§5 is 400× smaller in value error and 268× smaller in derivative
error (§8).

**Aymerich-Humet, Serra-Mestres & Millan** give a general-order
reciprocal-root form with three constants, at about 0.7% for
j=1/2.

**Koroleva, Mazhukin, Mazhukin & Breslavskiy (2017)**
(*Math. Models Comput. Simul.* 9(3), 383–389, DOI
10.1134/S2070048217030073) approximate the Fermi–Dirac integrals
by exp(P(η)), the exponential of an ordinary polynomial in η
itself, fitted by least squares to log F. For F₁/₂ the polynomial
has degree 7 (eight coefficients), and the reported maximal
relative error is at most 3% on η∈[−10,10] only (their claim,
not independently recomputed here); outside that interval the
error grows sharply, as the authors state. There is no softplus
variable and no root in the construction, so it does not
anticipate the form of §5; it is cited for completeness.

**Orly (2025)** (*Axioms* 14(8):566, arXiv:2406.11947, DOI
10.3390/axioms14080566) gives a single global branch-free
composite formula with 14 coefficients. Evaluated here from his
printed coefficients against −Li₃/₂(−e^η), its maximal relative
error is 4.04×10⁻⁵, consistent with his claimed 4.0×10⁻⁵. This
rules out any unqualified "best single formula" claim for the
present work. No derivative bound is given in Orly, and Orly is
compared on accuracy only. The headline formula here is about
4.3× more accurate in value with six fitted parameters (nine to
ten stored) against his fourteen, and adds a certified
derivative bound and certification.

**Gluzman–Yukalov (2015)** develop root approximants
interpolating both asymptotics in general, applied to
F₀ = log(1+e^η) at 5%; the generic concept is theirs.
**Karasiev, Chakraborty & Trickey (2015)** give
asymptotic-constrained Padé/log-Padé approximations, including
for the inverse problem, at mean relative error 0.0009% for the
inverse; asymptotic-constrained fitting as a method is not new,
and the inverse frontier is theirs.

**Piecewise schemes.** Antia (1993) (*Astrophys. J. Suppl. Ser.*
84, 101–108, DOI 10.1086/191748) developed minimax rational
approximations at 4-, 8-, and 12-digit accuracy tiers for orders
−1/2, 1/2, 3/2, 5/2; the stated maximal relative error of the
top tier is 10⁻¹² (Miralles & Van Riper, arXiv:astro-ph/9509124).
These are digit tiers, not exact per-tier relative-error bounds,
and are quoted as such. Fukushima (2015) (*Appl. Math. Comput.*
259, 708–729, forward; 698–707, inverse) gives double-precision
piecewise minimax rational approximations over a wide range of
orders; the forward F₁/₂ procedure is described in the companion
inverse paper's introduction as 15-digit accurate and 6× faster
than Macleod's FDP0P5. Measured here via the open-source fdint
implementation of Fukushima's fd1h procedure (8 intervals, 126
numeric literals in total; github.com/scott-maddox/fdint): its
maximal relative error against a 50-digit mpmath reference on a
dense grid η∈[−30,50] is 5.24×10⁻¹⁶, at the double-precision
rounding floor and about 1.8×10¹⁰ times smaller than the headline
bound of this paper. fdint is a third-party transcription based on
Fukushima; coefficient-by-coefficient identity with the paper's
printed tables could not be verified without the paper, so this
measures the fdint implementation, consistent with the published
15-digit accuracy claim, rather than the printed tables directly.
Fukushima's stated rationale — that
compact transcendental formulas are not advisable for CPU time —
is conceded: on speed and accuracy the piecewise class wins, and
the value claimed here is only one smooth, branch-free, single
expression for all η with certified uniform value and derivative
bounds and near-optimality in its family. §8.3 gives a
cost-shape comparison: piecewise-rational shapes of documented
degrees (for scale, Antia's 8-digit rational for F₅/₂ on η>2 has
numerator degree 6 and denominator degree 5, per Fukushima
2015), with arbitrary coefficients, evaluate in 18.4–24.2 ns per
evaluation on the machine of §8.3 against ~38 ns for the
headline formula. That is a comparison of shapes, not a
benchmark of Antia's own coefficients.

**Novelty statement, no stronger than the evidence.** Among the
single global branch-free formulas above, none found in the
literature search behind this paper has the form
s_b·P(s_b)^{1/(2m)} — a polynomial in a shifted softplus variable
under a root, with both asymptotic ends locked — at few fitted
parameters with certified value and derivative bounds. The
softplus variable (Unger), a scaled softplus (Catapano et al.),
root-of-polynomial forms (Bednarczyk & Bednarczyk;
Aymerich-Humet et al.), root approximants interpolating both
asymptotics (Gluzman–Yukalov), and asymptotic-constrained fitting
(Karasiev et al.; Orly) are all prior art and are conceded. The
shift by itself is generic machinery. The contribution claimed
is the specific few-parameter form with both-ends locking, its
certified bounds including the derivative, and near-minimax
optimality inside the class of Theorem 4. The limitation
concerning Unger's original paper, stated above, is part of
this statement: other formulae in that paper, if any, are not
covered by it.

## 4. The unshifted family and both-ends locking

Consider F̂(η) = s·P(s)^{1/(2m)}, s = log(1+e^η),
P(s) = 1 + Σ_{i=1}^{m} a_i s^i.

*Locks.* As η→−∞, s = e^η − e^{2η}/2 + O(e^{3η}) and
F̂ = s(1 + a₁s/(2m) + O(s²)); matching the e^{2η} coefficient
−2^{−3/2} of F₁/₂ gives a₁ = 2m(1/2 − 2^{−3/2}). As η→+∞,
s = η + O(e^{−η}) and
F̂ ∼ a_m^{1/(2m)} η^{3/2} (1 + a_{m−1}/(2m a_m η) +
a_{m−2}/(2m a_m η²) + …); matching the Sommerfeld expansion
gives a_m = (4/(3√π))^{2m} (exact leading coefficient) and
a_{m−1} = 0 (no relative 1/η term).

*Counting.* Of the m+1 coefficients (a₀=1 fixed), three are
locked and m−2 are fitted; choosing m is itself a discrete
degree of freedom. For m=7: seven stored constants a₁…a₇ (with
a₆=0), four of them fitted.

*The η⁻² coefficient is not locked.* The relative 1/η²
coefficient c₁ = a_{m−2}/(2m a_m) comes out at 1.1306 for m=7
against the exact π²/8 = 1.2337, so the tail relative error
decays like −0.1031/η². Locking it exactly as well costs about
4× at m=7 and loses at every equal fitted count in an m-scan;
it is left free and stated honestly. Grid maximal relative
errors of the both-ends fits include m=7 (4 fitted)
1.0186×10⁻⁴ in value and 3.3874×10⁻⁴ in derivative, and m=8
(5 fitted) 7.2835×10⁻⁵ / 2.9105×10⁻⁴. Each fit
equioscillates at fitted+1 points (m=7: five extrema of equal
magnitude 1.0186×10⁻⁴) — the Chebyshev-alternation signature,
strong evidence of minimax-in-family for a nonlinear family, not
a formal optimality proof, and hedged exactly that way.

*Fitting procedure.* Differential evolution followed by a
Nelder–Mead polish, minimizing the maximal relative error on a
step-0.01 grid, with the result evaluated on a step-0.001 grid
over η∈[−30,100]. The accompanying archive (§11) contains the
fitting and certification scripts.

*Unshifted m=7 coefficients* (all a_i ≥ 0):

```
a1 = 14(1/2 - 2^(-3/2)) = 2.050252531694167   [locked]
a2 = 1.9613222551318854                        [fitted]
a3 = 1.4550930938752429                        [fitted]
a4 = 0.3971630818195321                        [fitted]
a5 = 0.29413045234806434                       [fitted]
a6 = 0                                         [locked]
a7 = (4/(3√π))^14 = 0.01858203200087296        [locked]
```

Its certified bounds are Theorem 1 (§6). A joint value-and-
derivative fit trades value error for derivative error along a
Pareto front; the value-only fit is the one presented.

## 5. Headline: shifted family m=7, 8, 9

### 5.1 Parametrization and locks

Normalized form: t = log(1+e^{η−c}),
F̂ = e^c · t · P(t)^{1/(2m)}, P(t) = 1 + Σ_{i=1}^{m} a_i t^i.
The prefactor e^c is forced: t ∼ e^{−c}e^η as η→−∞, so without
it the leading term would be e^{−c}e^η instead of e^η.
Equivalently, with s_b = log(1+e^{η+b}), b = −c,
F̂ = s_b·(Σ_{j=0}^{m} A_j s_b^j)^{1/(2m)} where
A_j = e^{2mc}a_j; the two forms are the same family rescaled.

Both-ends locks, exact through the first correction at each end:

- a₁ = 2m(1/2 − e^c·2^{−3/2})  [as η→−∞,
  F̂ = e^η − 2^{−3/2}e^{2η} + O(e^{3η}), matching F₁/₂;
  a₁>0 iff c < log√2]
- a_m = (L e^{−c})^{2m}, L = 4/(3√π)  [as η→+∞, F̂ ∼ Lη^{3/2}]
- a_{m−1} = 3mc·a_m  [kills the relative 1/η term at +∞: the
  −3c/2 contribution from t^{3/2} = (η−c)^{3/2} is cancelled by
  a_{m−1}/(2m a_m) = 3c/2. In the s_b notation,
  A_{m−1} = −3mb·A_m, A_m = L^{2m},
  A₁ = 2mA₀(1/2 − e^{−b}/2^{3/2}), A₀ = e^{−2mb}.]

Free parameters: c (equivalently b) and a₂…a_{m−2}, total m−2
(m=7: five; m=8: six; m=9: seven). The derivative is
F̂′ = σ(η−c)·e^c·P^{1/(2m)}·[1 + tP′/(2mP)]. All coefficients at
the optima below are positive, so P, P′ > 0 for t>0 and F̂, F̂′
are strictly increasing (Proposition 5). The naive transplant
a_{m−1}=0 in place of a_{m−1}=3mc·a_m destroys the shifted
basin. The shifted lock is essential.

**Parameter counting, fitted versus stored.** Headline m=8: six
fitted degrees of freedom (the shift and a₂…a₆); four
coefficients locked by exact formulas (A₀, A₁, A₇, A₈ in the s_b
notation, determined by b and L, not free); ten stored constants
as printed in the s_b form (b and A₀…A₈, all nonzero), nine in
the normalized form (c and a₁…a₈, with a₀=1 and e^c computed).
Choosing m is a further discrete degree of freedom. The
comparison with Orly is six fitted / nine-to-ten stored against
his fourteen.

### 5.2 Headline coefficients

m=8, b = −0.2547653, s_b = log(1+e^{η+b}),
F̂ = s_b(Σ_{j=0}^{8} A_j s_b^j)^{1/16}:

```
A0 = 58.923783280714126    [locked: e^(-16b)]
A1 = 41.350342026135536    [locked: 16*A0*(1/2 - e^(-b)/2^(3/2))]
A2 = 42.62757235905364     [fitted]
A3 = 11.234654467090888    [fitted]
A4 =  8.252605282738926    [fitted]
A5 =  1.2427428473043065   [fitted]
A6 =  0.4041034158638993   [fitted]
A7 =  0.06429427760083474  [locked: -24*b*A8]
A8 =  0.010515279095575867 [locked: L^16, L = 4/(3√π)]
```

The locks hold for these decimals to within float rounding.
Grid maximal relative errors: value 9.460426×10⁻⁶, derivative
4.788762×10⁻⁵. Certified (§§6–7): |e_F| ≤ 9.46043000×10⁻⁶ and
|e_D| ≤ 4.788926×10⁻⁵ on all of ℝ, with
sup|e_F| ∈ [9.46042623×10⁻⁶, 9.46043000×10⁻⁶]. The relative
tail error is +0.04856439/η² from above after the last extremum;
the Sommerfeld η⁻² coefficient is not locked, as stated in §4.

m=7 (five fitted), b = −0.19172996, free coefficients
A₂ = 10.78875846023924, A₃ = 5.122779915199491,
A₄ = 1.5808710907423216, A₅ = 0.4426181729956705, with A₀, A₁,
A₆, A₇ from the lock formulas of §5.1 (A₆ = −21b·A₇,
A₇ = L¹⁴). Certified: |e_F| ≤ 7.84242785×10⁻⁵,
|e_D| ≤ 2.937628×10⁻⁴.

m=9 (seven fitted), b = −0.24111686, free coefficients
A₂ = 67.88783004229546, A₃ = 29.33640697254681,
A₄ = 13.200343607816714, A₅ = 5.162946766609045,
A₆ = 0.9143917832463013, A₇ = 0.2575303132084134, with A₀, A₁,
A₈, A₉ from the locks (A₈ = −27b·A₉, A₉ = L¹⁸). Certified:
|e_F| ≤ 7.35192943×10⁻⁶, |e_D| ≤ 3.902557×10⁻⁵.

m=9 buys only about 1.29× over m=8 for one more parameter (the
7→8 step is 8.29×, the 8→9 step 1.287×; stated as an
observation, without explanation), and the 18th root is less
convenient than four square roots: m=8 is the headline.

An independent re-optimisation in the normalized form
(profile scan over c with differential evolution and Nelder–Mead
polish in log a₂…a_{m−2}) reproduced the headline: at
c = 0.2547653 exactly, the re-optimised coefficients agree with
the headline errors to 0.01%. The re-optimised coefficient
arrays are in Appendix A.

### 5.3 Equioscillation, ablation, rounded form

*Equioscillation.* The m=8 headline error has seven
sign-alternating extrema (= fitted+1), equal in magnitude to
about seven digits; this alternation signature motivates, but
does not by itself prove, Theorem 4, whose proof is the dual
certificate of §§6–7. Freeing individual locks at m=8 barely
helps, consistent with near-optimality of the locked family;
that is evidence only.

*Ablation c=0 (shift removed).* Unshifted m=8, five fitted:
grid value error 7.2835×10⁻⁵, derivative 2.9105×10⁻⁴, against
shifted m=8, six fitted, 9.4604×10⁻⁶ / 4.7885×10⁻⁵ on the grid.
The shift buys about 7.7× in value (about 6.1× in derivative)
for one parameter, at fixed m. At equal fitted count five,
shifted m=7 (certified 7.84243×10⁻⁵ / 2.93763×10⁻⁴) is
comparable to unshifted m=8 on the grid — the shift's gain shows
at fixed m, and m=8 is where it pays off. Against unshifted m=7
(four fitted, certified 1.01862118×10⁻⁴ / 3.38739577×10⁻⁴),
shifted m=8 is about 10.8× better in value and 7.1× in
derivative.

*Sommerfeld lock.* Additionally forcing the relative 1/η²
coefficient to π²/8, at one fewer parameter, is a bad trade at
equal count, as in §4; the coefficient is left free and its
value stated (Proposition 6).

*Joint value-and-derivative fits* trade value error for
derivative error. The value-only fit is presented.

*Rounded constants.* Rounding c and a₂…a₆, recomputing the
locks from the rounded c, and searching ±2 ulp in each rounded
coordinate gives certified short forms (§7 assumptions; bounds
rounded up). Writing x = [c, a₂, …, a₆] in the normalized form:

- 5 significant figures,
  x = [0.25477, 0.72342, 0.19065, 0.14005, 0.021090, 0.0068576]:
  certified |e_F| ≤ 9.57×10⁻⁶, |e_D| ≤ 4.78×10⁻⁵. Rounding to
  five figures costs about 1.1% in value against Theorem 2 and
  slightly helps the derivative; the bound remains below 10⁻⁵.
  This is the recommended short form.
- 4 significant figures,
  x = [0.2548, 0.7235, 0.1905, 0.1400, 0.02107, 0.006859]:
  certified |e_F| ≤ 1.28×10⁻⁵, |e_D| ≤ 5.24×10⁻⁵.
- 6 significant figures,
  x = [0.254768, 0.723427, 0.190658, 0.140052, 0.0210901,
  0.00685784]: certified |e_F| ≤ 9.48×10⁻⁶,
  |e_D| ≤ 4.79×10⁻⁵.

Full precision (§5.2) remains the headline form; sensitivity to
the shift's digits is real, through the lock cancellation.

*Frontier summary* (value error; derivative where known):
shifted m=9, seven fitted, certified 7.35193×10⁻⁶ /
3.90256×10⁻⁵; shifted m=8, six fitted (nine to ten stored),
certified 9.46043×10⁻⁶ / 4.78893×10⁻⁵; Orly, fourteen
coefficients, 4.04×10⁻⁵ computed here, no derivative bound
given; unshifted m=8, five fitted, grid 7.2835×10⁻⁵ /
2.9105×10⁻⁴; shifted m=7, five fitted, certified 7.84243×10⁻⁵ /
2.93763×10⁻⁴; unshifted m=7, four fitted, certified
1.01862118×10⁻⁴ / 3.38739577×10⁻⁴; Bednarczyk & Bednarczyk,
four constants, 3.787911×10⁻³ / 1.283850×10⁻² computed here;
Koroleva et al., eight coefficients, reported ≤3% on [−10,10]
only; piecewise schemes (Antia; Fukushima), near machine
precision, a different class.

## 6. Theorems

Certified bounds below are modulo exactly the assumptions
stated in §7, summarized once there. Grid maxima are stated
separately and are not bounds.

**Theorem 1 (unshifted m=7, certified).** With
a₁ = 14(1/2−2^{−3/2}), a₆ = 0, a₇ = (4/(3√π))¹⁴ by their exact
formulas and a₂ = 1.9613222551318854, a₃ = 1.4550930938752429,
a₄ = 0.3971630818195321, a₅ = 0.29413045234806434 as exact
decimals, F̂ = s·P(s)^{1/14}, s = log(1+e^η), satisfies
|e_F(η)| ≤ 1.01862118×10⁻⁴ and |e_D(η)| ≤ 3.38739577×10⁻⁴ for
all real η.

**Theorem 2 (shifted m=8 headline, certified).** For
b = −0.2547653 (exact decimal) and A₀…A₈ the exact decimals of
§5.2, F̂ = s_b(Σ_{j=0}^{8} A_j s_b^j)^{1/16},
s_b = log(1+e^{η+b}), satisfies |e_F(η)| ≤ 9.46043000×10⁻⁶ and
|e_D(η)| ≤ 4.788926×10⁻⁵ for all real η, with
sup|e_F| ∈ [9.46042623×10⁻⁶, 9.46043000×10⁻⁶]. In particular
|e_F| < 10⁻⁵ on all of ℝ. The grid maxima are
9.460426×10⁻⁶ (value) and 4.788762×10⁻⁵ (derivative).

**Theorem 3 (shifted m=7 and m=9, certified).** With the
coefficients of §5.2: m=7 (b = −0.19172996) satisfies
|e_F| ≤ 7.84242785×10⁻⁵ and |e_D| ≤ 2.937628×10⁻⁴ for all real
η; m=9 (b = −0.24111686) satisfies |e_F| ≤ 7.35192943×10⁻⁶ and
|e_D| ≤ 3.902557×10⁻⁵ for all real η.

**Theorem 4 (near-minimax in class, m=8; certified lower
bound).** Consider the class of approximants
F̂(η) = s_b(η)·(Σ_{j=0}^{8} a_j s_b(η)^j)^{1/16},
s_b(η) = log(1+e^{η+b}), with a real shift b and coefficients
a₀,…,a₈ ≥ 0 satisfying the locks a₀ = e^{−16b},
a₁ = 16a₀(1/2 − e^{−b}/2^{3/2}), a₇ = −24b·a₈, a₈ = C¹⁶ with
C = 4/(3√π), and a₂,…,a₆ free (≥0). (The polynomial is then
≥ a₀ > 0 for s_b > 0, so F̂ is defined and positive on ℝ.)
Every member of this class satisfies
sup_{η∈ℝ} |F̂(η)/F₁/₂(η) − 1| > 9.460424×10⁻⁶. Combined with
Theorem 2, the minimax value E₈* = inf sup_η |F̂/F₁/₂ − 1| over
this class satisfies
9.460424×10⁻⁶ ≤ E₈* ≤ 9.460430×10⁻⁶, a bracket of width
6×10⁻¹²: no choice of shift or free coefficients in this class
improves the uniform relative error by more than 6×10⁻¹².

Caveats, which are part of the theorem. (i) Nonnegativity of the
*locked* coefficients forces the shift range: a₇ ≥ 0 with
a₈ > 0 gives b ≤ 0, and a₁ ≥ 0 gives e^{−b} ≤ √2, i.e.
b ≥ −½log 2. So "any shift b" in this class means
b ∈ [−½log 2, 0]. If nonnegativity were imposed only on
a₂,…,a₆ with b unrestricted, the theorem is not proved here.
(ii) The proof never uses a₂,…,a₆ ≥ 0: it holds for real
a₂,…,a₆ as long as F̂ is defined at the seven dual nodes below
and the locks hold with b ∈ [−½log 2, 0]; nonnegativity is used
only to pin down the b-range. (iii) No tail asymptotics are
needed: only seven values of F₁/₂ at the dual nodes enter, and
there is no Sommerfeld-remainder assumption (contrast
Theorem 2). (iv) No optimality outside the locked, nonnegative
class is claimed, and no m=7 or m=9 analogue is claimed.

*Proof sketch* (certificate in §7 and the accompanying
archive). This is a de la Vallée Poussin / Chebyshev alternation
dual, made exact in the free coefficients by divided-difference
weights at seven nodes (the candidate's error extrema, with
alternating signs) that annihilate s^j for j=2,…,6, and made
rigorous in the shift by Arb Taylor jets over 16 subintervals
covering [−½log 2, 0], with a per-interval dual parameter
t ≤ 0. The resulting identity is exact, with no linearization in
the free coefficients; its certified positivity on every
subinterval contradicts sup|e_F| ≤ 9.460424×10⁻⁶. ∎

**Proposition 5 (monotonicity).** For F̂ = s·P(s)^{1/(2m)} with
all a_i ≥ 0, the functions F₁/₂, F′₁/₂, F̂, F̂′ are strictly
increasing on ℝ. The same holds for the shifted forms of §5,
whose coefficients are all positive.

*Proof.* F′₁/₂ and F″₁/₂ are positive by differentiating the
integral representation of F′₁/₂ under the integral sign. For
F̂, write F̂′ = σ·G(s) with G = P^{−(2m−1)/(2m)}Q/(2m),
Q = 2mP + sP′ > 0. The sign of G′ is the sign of
2m·PQ′ − (2m−1)P′Q, whose s^k coefficient is a sum of pair
terms a_i a_j[2m(i+j) + 2m(i−j)² + 2ij] ≥ 0, strictly positive
since a₀=1. Hence G′ > 0. The shifted case is the same proof in
the variable t (resp. s_b). ∎

**Proposition 6 (asymptotics).** Unshifted m=7:
F̂ = e^η − 2^{−3/2}e^{2η} + O(e^{3η}) as η→−∞, and
F̂ = (4/(3√π))η^{3/2}(1 + c₁/η² + O(η^{−3})) as η→+∞ with
c₁ = a₅/(14a₇) = 1.13063 against the exact π²/8 = 1.23370…;
the tail relative error is ~−0.1031/η². Shifted m=7, 8, 9: the
same left expansion F̂ = e^η − 2^{−3/2}e^{2η} + O(e^{3η}) by the
a₁ lock, and F̂ = Lη^{3/2}(1 + L₂/η² + O(η^{−3})) at +∞ with no
1/η term by the a_{m−1} lock, where L₂ = 1.15000050 (m=7),
1.28226494 (m=8), 1.27072589 (m=9) against π²/8; the relative
tail errors are ~(L₂−π²/8)/η², i.e. −0.0837/η², +0.0486/η²,
+0.0370/η² respectively, decaying and inside the certified
bounds.

**Proposition 7 (inversion).** Each approximant above is
strictly increasing (Proposition 5), so its inverse is unique
and is computed by Newton iteration on the logarithm: for the
headline, solve c + log t + (1/16)log P(t) = log y for t, then
η = c + log(e^t−1), with bisection bracketing for safety. There
is no closed-form inverse. Inverting the exact F₁/₂ through F̂
incurs |η̂−η| ≈ |e_F|·F₁/₂/F′₁/₂, with the condition number
F₁/₂/F′₁/₂ growing like 2η/3 at large η; measured performance
is in §8.3.

*Status summary.* Proved unconditionally: Propositions 5–6.
Certified modulo the §7 assumptions: Theorems 1–3, the rounded
forms of §5.3, and the other-orders rows of §9. Certified
modulo Arb and jet-code assumptions only, with no Sommerfeld
input: Theorem 4. Grid values only: the ablation and scan
figures of §§4–5. Measured, machine-specific: the timings of
§8.3.

## 7. Certification architecture

Coefficients are certified as printed: the shift and the fitted
coefficients are the exact decimals given, and the locked
coefficients are given by the lock formulas (for the headline,
the lock deviations of the printed decimals are included).
Ball arithmetic is Arb via python-flint 0.9.0, at 100-bit
precision or higher, including Arb polylog balls for the exact
side.

*Upper bounds (Theorems 1–3, §5.3, §9).* The real line is split
into a core interval, a left tail, and a right tail. On the
core, adaptive Taylor intervals bound |e(η)| by
|e(μ)| + |e′(μ)|h/2 + sup|e″|(h/2)²/2 (and likewise for e_D),
with point values and second-derivative enclosures as Arb
balls: the exact side from Arb polylog balls and monotonicity
hulls, the candidate side from elementary Arb balls. On the
left tail, alternating-series bounds with explicit constants
apply. On the right tail, the candidate ratio is expanded in
x=1/η with a majorant-series remainder bound, and the exact
ratio is controlled by a Sommerfeld remainder bound of the form
F/(Lη^{3/2}) = 1 + π²/(8η²) + O(η^{−4}) plus an exponentially
small term, with explicit constants; for general order p the
remainder constant is C₄(p) = 2^{5−p}|p(p−1)(p−2)(p−3)| with
the corresponding exp-tail term, as derived in the accompanying
archive. In every row the core bound is the binding one and the
tail bounds are not binding. Implementation points that matter:
the a_{m−1} lock must hold exactly, else an O(1/η) tail error
appears, so the shift is declared an exact decimal and locks
are recomputed or their deviations included; the η⁻² tail
coefficient is as stated in Proposition 6; all coefficients are
positive, so P>0 needs no root-isolation argument; evaluation
uses the log1p form of §8.3.

*Lower bound (Theorem 4).* Seven nodes η_i (the candidate's
error extrema, alternating signs σ = +,−,+,−,+,−,+), and weight
systems w_i(t), affine in a dual parameter t ≤ 0, each
annihilating s^j for j=2,…,6 exactly by the
Lagrange/divided-difference argument, so the five free
coefficients drop out for every shift b with no linearization.
With E₀ = 9.460424×10⁻⁶, the exact identity of §6 shows that
sup|e_F| ≤ E₀ would force a certain quantity Φ(b,t) ≤ 0 for
all t ≤ 0. The certificate establishes Φ(b,t) > 0 for a suitable
t ≤ 0, chosen per subinterval, on each of 16 subintervals
covering [−½log 2, 0], by Arb Taylor jets (160-bit balls, order
6 with an interval bound on the next coefficient). The exact
values F₁/₂(η_i) enter as Arb polylog balls; E₀, the nodes, and
the t values are exact decimals.

*Assumptions, stated exactly.* (1) Arb/python-flint ball
arithmetic, including polylog balls, is correct — the standard
trust assumption for a ball-arithmetic certificate; there is no
formal proof-assistant development and no binary64 rounding
certificate. (2) For the upper bounds, the Sommerfeld remainder
bounds stated above, with the constants as derived in the
accompanying archive, are the only non-Arb analytic input on the
exact side. (3) The majorant-series and left-tail inequalities
as implemented in the archive scripts (elementary, with
constants enclosed in Arb balls). Theorem 4 needs only (1) and
the correctness of the jet recurrences as implementing the
stated formulas. Grid maxima are float evaluations, not bounds;
the certified bounds are the quotable numbers.

## 8. Numerical behaviour and cost

Grid maxima in this section reproduce the certificates of
§§5–7; they do not replace them.

### 8.1 Figures

Figure 1 plots the signed value error e_F against η for the
headline shifted m=8 formula and the unshifted m=7 formula,
with the seven sign-alternating headline extrema marked.
Figure 2 plots the signed derivative error e_D for the same two
formulas; the derivative error does not equioscillate, as the
fit was value-only. Figure 3 plots the headline tail error on
η∈[40,200] against the +0.04856439/η² asymptote: the error is
approaching the asymptote (ratio 0.30 at η=40, 0.82 at η=200),
not yet following it, since the next term is large. Figure data
are in the accompanying archive (§11).

### 8.2 Accuracy on a dense grid

Against Arb reference values of −Li₃/₂(−e^η) and −Li₁/₂(−e^η)
on η∈[−30,60] at step 0.001, the grid maximal relative errors
are: headline m=8, 9.460426×10⁻⁶ (value) and 4.788762×10⁻⁵
(derivative); Bednarczyk & Bednarczyk, 3.787911×10⁻³ and
1.283850×10⁻². The headline is thus 400× smaller in value error
and 268× smaller in derivative error on the grid, consistent
with the certified bounds. There is no weak region: the
equioscillation of §5.3 is visible across the range. Orly is
compared on accuracy only (§3): 4.04×10⁻⁵ from his printed
coefficients, with no derivative bound given there.

### 8.3 Cost in C, stable evaluation, inversion

Scalar double-precision C, −O3 −march=native, nanoseconds per
evaluation, η uniform on [−10,10] in random order. Machine: AMD
EPYC 9D25 shared vCPU, gcc 13.3.0. Absolute times are
machine-specific; ratios are the portable part. The headline
m=8 formula evaluates in ~38 ns (value) and ~44 ns (value and
derivative together, sharing one exponential), against ~27 ns
and ~31 ns for Bednarczyk's formula with the same root-trick
optimization — about 1.4× the cost, the same cost class, at
400× smaller value error and 268× smaller derivative error. The
1/16 power is four square roots, which is part of why m=8 is
the headline: m=7 and m=9 cannot use that trick. The formula is
branch-free. Piecewise-rational shapes of documented degrees,
with arbitrary coefficients, evaluate in 18.4–24.2 ns per
evaluation on the same machine (§3): piecewise schemes are
faster as well as far more accurate, and no performance claim
against them is made. The Bednarczyk comparison is a
few-constant one-line comparison only.

Stable branch-free evaluation (the naive log1p(exp(η+b))
overflows for large η):

```c
double z = eta + (-0.2547653);
double e = exp(-fabs(z));
double s = fmax(z, 0.0) + log1p(e);           /* softplus */
double P = /* Horner evaluation of A0..A8 in s */;
double r = sqrt(sqrt(sqrt(sqrt(P))));         /* P^(1/16) */
double F = s * r;
double sigma = z >= 0 ? 1.0/(1.0+e) : e/(1.0+e);
double dF = sigma * r * (1.0 + s*dP/(16.0*P)); /* dP: same Horner pass */
```

As coded in double precision this is finite for η up to about
10³⁸; beyond that P ∼ A₈s⁸ overflows, although F₁/₂ itself is
finite. For larger η the algebraically equivalent form
F̂ = s^{3/2}(Σ_{j=0}^{8} A_{8−j}s^{−j})^{1/16} avoids the
overflow. The certified bounds are statements about the
real-valued formula (§§6–7), not about any particular floating-
point evaluation.

Newton inversion (Proposition 7): inverting y = F₁/₂(η) with
the analytic derivative takes a comparable number of iterations
for the headline formula and for Bednarczyk's, with the
converged η far more accurate for the headline, the floor being
set by formula error as expected.

## 9. Other orders

Write G_p(η) = −Li_p(−e^η); the Fermi–Dirac order is j = p−1,
and the headline is p=3/2 (j=1/2). This section covers p=5/2
(j=3/2), p=7/2 (j=5/2), p=1/2 (j=−1/2, the headline's
derivative), and p=−1/2 (j=−3/2).

### 9.1 One family, every half-integer order

With t = log(1+e^{η−c}), the form Ĝ = e^c·t·P(t)^β with
β = (p−1)/m and P(t) = 1 + Σ_{i=1}^{m} a_i t^i has
1 + mβ = p identically and reduces to §5 at p=3/2. Both-ends
locks, exact through the first correction at each end
(L_p = 1/Γ(p+1); G_p = e^η − 2^{−p}e^{2η} + O(e^{3η}) at −∞;
G_p ∼ L_p η^p[1 + (π²/6)p(p−1)/η² + …] at +∞):

- a₁ = (1/2 − e^c·2^{−p})/β
- a_m = (L_p e^{−c})^{1/β}
- a_{m−1} = (pc/β)·a_m  [kills the relative 1/η term at +∞]

Counting is the same at every order: m−2 fitted parameters (c
and a₂,…,a_{m−2}); the remaining coefficients are lock formulas
in c. At m=8: six fitted parameters, nine printed polynomial
coefficients plus c. The derivative is
Ĝ′ = σ(η−c)e^c P^β[1 + βtP′/P], approximating G_{p−1}. All
coefficients at the m=8 optima below are positive.

### 9.2 Certified m=8 results (six fitted parameters each)

| p (j) | c | certified \|e\| ≤ | certified \|e_D\| ≤ |
|---|---|---|---|
| 5/2 (3/2) | 0.52216 | 1.63360071×10⁻⁵ | 5.79794919×10⁻⁵ |
| 7/2 (5/2) | 0.59960 | 1.79866643×10⁻⁵ | 5.43045345×10⁻⁵ |
| 1/2 (−1/2), via headline derivative | headline b = −0.2547653 | 4.788926×10⁻⁵ | — |

Coefficients, as x = [c, a₂, …, a₆] with a₀=1 and a₁, a₇, a₈
recomputed from the locks of §9.1:

- p=5/2: x = [0.52216, 0.74578066, 0.29486313, 0.11738032,
  0.02280432, 0.00569283].
- p=7/2: x = [0.59960, 0.65183894, 0.25446386, 0.08534027,
  0.01617375, 0.00381892].

Each error equioscillates at seven sign-alternating extrema
(= fitted+1), evidence of near-minimax in family; no
near-minimax lower bound is proved at these orders, and none is
claimed. Certification is by the architecture of §7 (Arb core,
explicit left tail, right-tail subdivision with the generalized
Sommerfeld remainder C₄(p)); the core bound binds in both rows.

For scale: the general-order reciprocal-root form of
Aymerich-Humet et al. gives about 0.7% with three constants;
the p=5/2 formula above is roughly 430× more accurate at six
fitted parameters. No per-order comparison with Orly is made.
The limitation concerning Unger's original paper (§3) applies
to this section as well: no claim is made about other-order
formulae in that paper, if any. Piecewise schemes (Antia;
Fukushima) remain near machine precision and faster at these
orders too, a different class, conceded on speed and accuracy.

### 9.3 p=1/2: the headline derivative

A direct fit of the family at p=1/2 is weak — with β<0 the root
is too weak a shape lever at p≤1/2 — and is not presented.
Differentiating the headline m=8 formula instead approximates
G_{1/2} = F₋₁/₂ with certified maximal relative error
4.788926×10⁻⁵ (Theorem 2), at the same six fitted parameters.
That derivative is the formula presented for j=−1/2, and no
claim is made that a direct fit is optimal in its family.

### 9.4 p=−1/2: direct family fails

Stated honestly, with no formula claimed: direct fits of the
family at p=−1/2 have grid maximal relative error of about 9%,
with degenerate coefficients. G_{−1/2} peaks and then decays
like 1/√(πη); the form e^c·t·P(t)^β with β = −3/(2m) cannot
bend that way at few parameters. No p=−1/2 formula, bound, or
optimality claim is made.

In summary: one family, three direct orders (p=3/2, 5/2, 7/2)
plus derivative coverage of p=1/2; p=−1/2 is a stated boundary
of the family.

## 10. Limitations and extensions

- Not for machine-precision needs: use the piecewise schemes of
  §3. Not a new method: the softplus variable, the shift, and
  root-of-polynomial forms are conceded prior art (§3).
- The Sommerfeld η⁻² coefficient is not reproduced; its value
  is stated (Proposition 6) and locking it is a bad trade (§§4–5).
- The fit is value-only: the derivative error is about five
  times the value error and does not equioscillate. Joint fits
  trade value for derivative.
- Full-precision coefficients are required, or the certified
  rounded form of §5.3: rounding the shift without recomputing
  the locks breaks the lock cancellation.
- Double-precision evaluation as coded in §8.3 overflows for
  η ≳ 10³⁸ unless the large-s form stated there is used; the
  certified bounds concern the real-valued formula.
- No comparison with GSL's piecewise implementation is made,
  Orly is compared on accuracy only, and no performance claim
  against Antia or Fukushima is made: they are far more accurate
  and, by the cost-shape comparison of §8.3, faster.
- The certificates trust Arb ball arithmetic and, for the upper
  bounds, the Sommerfeld remainder bounds of §7; there is no
  formal proof-assistant development and no binary64 rounding
  certificate.
- Optimality is claimed only inside the Theorem 4 class
  (locked, nonnegative coefficients, b ∈ [−½log 2, 0], m=8,
  p=3/2): not outside that class, not for m=7 or m=9, and not at
  the orders of §9, where equioscillation is evidence only.
- The original of Unger (1988) could not be obtained; the form
  attributed to him is as reproduced in Boni et al. (2020), and
  no claim is made about other formulae in that paper, if any
  (§3). The novelty statement is limited accordingly.
- Other orders: p=5/2 and p=7/2 certified at m=8; p=1/2 via the
  headline derivative, with no direct-fit optimality claim;
  p=−1/2 direct family fails (about 9% on the grid) and no
  formula is claimed there. Inversion is by Newton iteration
  only (Proposition 7); Karasiev et al. hold the inverse
  frontier.
- Open questions: why the m=7→8 improvement (8.29×) so far
  exceeds m=8→9 (1.287×); joint value-and-derivative optimality
  in the shifted family; the pattern of the optimal shift in m
  (b = −0.19172996, −0.2547653, −0.24111686 for m=7, 8, 9 —
  non-monotone, no pattern claimed); and whether an exact-
  rational shift can retain the certified bounds.

## 11. Reproducibility and disclosure

The accompanying archive contains, under descriptive filenames:
the fitting scripts; the certification scripts for the headline
and companion bounds, the near-minimax dual certificate, the
other-orders bounds, and the rounded forms, with their JSON
certificates; the benchmark code; and the figure data. Each
script states what it certifies. Environment: python-flint
0.9.0 (Arb ball arithmetic), mpmath for independent spot checks,
gcc 13.3.0 for the benchmark of §8.3.

**AI-use disclosure.** Generative AI systems assisted in
proposing candidate formula forms, fitting, literature search,
and drafting. All numerical claims were checked by the author
with ball-arithmetic (Arb/python-flint) certification as
described in §7; the author takes full responsibility for the
content, including references. No AI system is an author.

**Funding and conflicts.** No funding was received for this
work, and the author declares no conflicts of interest.

## References

- Aymerich-Humet, X., Serra-Mestres, F. & Millán, J.
  "A generalized approximation of the Fermi–Dirac integrals."
  *Journal of Applied Physics* 54, 2850–2851 (1983).
- Antia, H. M. "Rational Function Approximations for
  Fermi-Dirac Integrals." *Astrophysical Journal Supplement
  Series* 84, 101–108 (1993). DOI 10.1086/191748.
- Bednarczyk, D. & Bednarczyk, J. "The approximation of the
  Fermi-Dirac integral F₁/₂(η)." *Physics Letters A* 64(4),
  409–410 (1978).
- Boni, A., Wünsche, H. J., Wenzel, H. & Crump, P. "Impact of
  the capture time on the series resistance of quantum-well
  diode lasers." WIAS Preprint 2735 (2020), eq. (9); published
  version *Semiconductor Science and Technology* 35, 085032
  (2020). DOI 10.1088/1361-6641/ab9723.
- Catapano, E. et al. "TCAD simulations of FDSOI devices down
  to deep cryogenic temperature." *Solid-State Electronics* 194,
  108319 (2022), with correction (2023).
  DOI 10.1016/j.sse.2022.108319.
- DLMF, NIST Digital Library of Mathematical Functions, §25.12.
- Fukushima, T. "Precise and fast computation of Fermi–Dirac
  integral of integer and half integer order by piecewise
  minimax rational approximation." *Applied Mathematics and
  Computation* 259, 708–729 (2015).
- Fukushima, T. "Precise and fast computation of inverse
  Fermi–Dirac integral of order 1/2 by minimax rational
  function approximation." *Applied Mathematics and Computation*
  259, 698–707 (2015).
- fdint, open-source implementation of Fukushima's Fermi–Dirac
  integral procedures (including fd1h for F₁/₂), BSD-3-Clause
  (software). github.com/scott-maddox/fdint; PyPI: fdint.
  Third-party transcription; see §3 for the measured error and
  the transcription caveat.
- Gluzman, S. & Yukalov, V. I. "Effective Summation and
  Interpolation of Series by Self-Similar Root Approximants."
  *Mathematics* 3(2), 510–526 (2015).
  DOI 10.3390/math3020510.
- Karasiev, V. V., Chakraborty, D. & Trickey, S. B. "Improved
  analytical representation of combinations of Fermi–Dirac
  integrals for finite-temperature density functional
  calculations." *Computer Physics Communications* 192, 114–123
  (2015). arXiv:1411.5846. DOI 10.1016/j.cpc.2015.03.002.
- Koroleva, O. N., Mazhukin, A. V., Mazhukin, V. I. &
  Breslavskiy, P. V. "Analytical Approximation of the
  Fermi-Dirac Integrals of Half-Integer and Integer Orders."
  *Mathematical Models and Computer Simulations* 9(3), 383–389
  (2017). DOI 10.1134/S2070048217030073.
- Miralles, J. A. & Van Riper, K. A. "Accurate Evaluation of
  Fermi-Dirac Integrals and Their Derivatives for Arbitrary
  Degeneracy and Relativity." arXiv:astro-ph/9509124 (1995).
- Orly, A. "Analytical Approximations as Close as Desired to
  Special Functions." *Axioms* 14(8):566 (2025).
  arXiv:2406.11947. DOI 10.3390/axioms14080566.
- Unger, K. "Reversible formulae to approximate Fermi
  integrals." *physica status solidi (b)* 149(2), K141–K144
  (1988). Original not obtained by the author; form as
  reproduced in Boni et al. (2020), eq. (9).
- Van Halen, P. & Pulfrey, D. L. "Accurate, short series
  approximations to Fermi–Dirac integrals of order −1/2, 1/2, 1,
  3/2, 2, 5/2, 3, and 7/2." *Journal of Applied Physics* 57,
  5271–5274 (1985). DOI 10.1063/1.335269.
- Arb ball arithmetic, via python-flint 0.9.0 (software).

## Appendix A. Coefficient tables

Unshifted m=7: §4 (complete). Shifted m=8: §5.2 (complete,
A₀…A₈). Shifted m=7 (b = −0.19172996) and m=9
(b = −0.24111686): free coefficients in §5.2, remaining
coefficients from the lock formulas of §5.1. Rounded headline
forms: §5.3. Other orders m=8: x = [c, a₂, …, a₆] in §9.2,
remaining coefficients from the locks of §9.1.

Independent re-optimisation in the normalized form
(F̂ = e^c·t·P(t)^{1/(2m)}, P(t) = Σ a_i t^i, a₀=1, locks from
§5.1 at the stated c; §5.2):

```
m=8, c=0.254768:
  a = [1, 0.7017400888837066, 0.7234274787224063, 0.19065820005508308,
       0.14005179257428121, 0.021090088998390606, 0.006857843836135561,
       0.0010911074939366399, 0.00017844789081580096]
m=7, c=0.191512:
  a = [1, 1.00546297419839, 0.7374006673544304, 0.35042211664946493,
       0.1081341671315099, 0.030289691801012392, 0.005117902672982853,
       0.001272555511374857]
m=9, c=0.24:
  a = [1, 0.9098199470708811, 0.889276268184697, 0.3885365132839974,
       0.1730999523798484, 0.06843628652690367, 0.012059508104443086,
       0.0034103577706007734, 0.0005128274325643419, 7.914003588955891e-05]
```

## Appendix B. Certification data

The accompanying archive (§11) contains: `certify_headline.py`
and its JSON certificate (Theorems 2–3); `tighten_bounds.py`
and its JSON certificate (Theorem 1 and the tightened §9
bounds); `minimax_dual.py` and
its JSON certificate (Theorem 4: the 16 shift subintervals, dual
parameter values, and Arb margin balls); `orders.py` and its
JSON certificate (§9); `certify_rounded.py` and its JSON
certificate (§5.3); `benchmark.c` (§8.3); and figure data files
`figures/fig1.csv`, `figures/fig2.csv`, `figures/fig3.csv`
(§8.1). Environment versions are stated in §11.
