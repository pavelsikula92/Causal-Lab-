# Q.3 — the quantum measure of a three-opening screen: I₂ and I₃ of the chain propagator (card, draft 0, 2 Dec 2026)

**Status: draft 0, for the author's decisions. Not frozen; no code yet.** Depends on Q.2 (the screen construction and
its instruments). Sorkin's hierarchy: gr-qc/9401003.

## Question

Sorkin's quantum measure μ on sets of histories. With openings A, B, C of a screen and μ(X) the detected weight when
the openings in X are open:
- I₂(A, B) = μ(AB) − μ(A) − μ(B): the interference term, non-zero in quantum mechanics;
- I₃(A, B, C) = μ(ABC) − μ(AB) − μ(BC) − μ(AC) + μ(A) + μ(B) + μ(C): zero for the Born rule.

> On a sprinkled order with the chain propagator, is I₂ non-zero and I₃ zero, and if I₃ is not zero, what is its
> size relative to I₂ (the Sorkin parameter κ = I₃ / I₂ at the central detector)?

## 1. Why the construction decides whether this is a test (read first)

**With the crossing classes of Q.2 the test is empty.** Every chain crosses the screen line exactly once, so the
classes A, B, C are disjoint and μ(X) = |Σ_{c ∈ X} K_c|². Then I₃ = 0 is an algebraic identity for any amplitudes, on
every realisation, to rounding. It would check the code, not the substrate.

**A non-trivial I₃ needs histories that can pass more than one opening.** In laboratory quantum mechanics the same
holds: paths that loop through two slits ("non-classical paths") make κ ≠ 0 within standard quantum mechanics at a
small level (Sawant et al., PRL 113, 120406 (2014); to be checked before the card is frozen). On a causal order this
happens naturally with a **thick screen**: a slab t ∈ [t_s, t_s + h] with openings as spacetime strips. A chain can have
elements in several strips.

**Proposal:** the thick screen.
- A chain is transmitted for an open set X if every element it has inside the slab lies in the strips of X, and every
  relation that crosses the slab boundary crosses inside a strip of X (the crossing rule of Q.2 at both faces).
- μ(X) = K_X², with K_X the chain sum over the transmitted chains (one forward recursion per X: 7 recursions).
- Chains through two or three strips belong to μ(AB) etc. but to none of μ(A), μ(B): this is where I₃ can differ
  from zero.

## 2. Geometry (proposal)

As Q.2: source (0, 0), slab from t_s = 1 with thickness h ∈ {0.05, 0.2}; three strips of width w = 0.08 at x = −0.3, 0,
+0.3; detectors on t_d = 2.2, x = −0.6 … 0.6 (25 positions); m ∈ {5, 10}; N_exp ∈ {2000, 8000, 32000}; R = 1000.

## 3. Measured quantities

Per realisation and detector: the seven K_X, then I₂ for the three pairs and I₃. Reported per (h, m, N_exp):
- I₂ and I₃ as functions of y (ensemble mean and one order);
- κ(y) = I₃ / max |I₂|;
- the fraction of the transmitted weight carried by multi-strip chains.

**Exact means.** E K_X is a Mecke integral, as in Q.2, but now over chains with several slab elements: a short series
in the number of slab elements (the slab is thin). E I₃ is not exact (products); its finite-ρ part is reported.

## 4. Null models

- **Algebraic null:** the thin screen (h → 0, the crossing classes of Q.2): I₃ = 0 to rounding (an instrument, below).
- **Classical null:** non-negative weights (as Q.2). μ is then a classical (additive) measure only for disjoint
  classes; with multi-strip chains it is not additive either. Its I₂ and I₃ are reported beside the quantum ones.

## 5. Instruments (INSTRUMENT_FAILED if any fails)

- **I1 the thin-screen identity.** With h = 0: |I₃| ≤ 1e-12 × max μ on every realisation.
- **I2 Q.2 reproduced.** Two openings, h = 0: the Q.2 metrics at the matching density.
- **I3 completeness.** For X = ABC the transmitted chains plus the absorbed ones give K(x, y) to rounding.
- **I4 symmetry.** Mirror x → −x maps A ↔ C and leaves B: the seven K_X permute exactly.

## 6. Reading and criterion (proposal)

This is a **measurement with a declared reading**, not a pass/fail of the Born rule:
- **I₂:** non-zero beyond 5 SE at the central detector at every density (otherwise FAILED: no interference).
- **I₃:** κ at the central detector, as a function of h and ρ:
  - if κ falls with ρ towards 0 (exponent ≥ 0.35) at fixed h: the substrate gives the Born rule in the continuum
    limit, with the multi-strip chains a finite-density effect (PASSED);
  - if κ tends to a non-zero value proportional to the multi-strip fraction: the order carries the analogue of the
    non-classical paths of continuum quantum mechanics (reported, compared with the continuum estimate; UNDECIDED
    until that estimate exists);
  - if |κ| grows with ρ: a departure from the Born rule at finite thickness (FAILED, to be read before any claim).

## 7. How μ(X) is computed

- One forward recursion per open set X (7 sets), on the same realisation, in the order of t:
  k_j = a(C_xj M_xj + b Σ_{i<j} k_i C_ij M_ij), with the mask M_ij = 1 unless the relation i → j enters or leaves the
  slab outside the strips of X, and k_j = 0 for an element j inside the slab but outside the strips of X.
- μ(X) = k_y², at every detector y at once (the recursion gives k for every element).
- The split by the number of strips a chain visits (0, 1, 2, 3) is obtained from the same recursions by
  inclusion–exclusion (reported: the multi-strip fraction).
- Cost per realisation: 7 recursions of the Q.2 type (Q.2 needs 2–3).

## 8a. Development D1, first numbers (4 Dec, diag/q3_dev.py; not results)

Setup:
- three strips of width 0.08 at x = −0.3, 0, +0.3 (gap 0.22); slab from t_s = 1, thickness h;
- detectors at t 2.2, central detector x = 0; m = 5; 60 realisations per row.

| h | ρ | I₂ (centre) | I₃ (centre) | μ(ABC) | multi-strip amplitude |
|---|---|---|---|---|---|
| 0, 0.05, 0.2 | 500, 2000 | ~1e-3 ± 1e-3 | 0 to rounding (≤ 8e-16) | 0.07–0.09 | 0 |
| 0.3 | 2000 | −7.7e-4 ± 2.2e-4 | −7.9e-7 ± 8.9e-7 | 0.080 | +3.8e-5 |
| 0.5 | 2000 | −7.4e-4 ± 1.7e-4 | −6.4e-6 ± 3.1e-6 | 0.065 | −6.6e-3 |
| 0.8 | 500 | −2.1e-3 ± 4.6e-4 | −9.8e-4 ± 1.1e-4 | 0.031 | −1.6e-2 |
| 0.8 | 2000 | −1.7e-3 ± 2.3e-4 | −9.3e-4 ± 4.3e-5 | 0.032 | −1.3e-2 |

Reading (development):
- A chain can visit two strips only through a relation inside the slab, which needs Δt ≥ the gap. For h below the gap
  (0.22) I₃ is zero by construction, like the thin screen.
- Above it, I₃ is non-zero. It is the same at ρ 500 and 2000 (h 0.8), so it is a property of the screen geometry (the
  analogue of the non-classical paths), not a finite-density effect.
- So the test cannot ask whether I₃ = 0. It must ask whether the order adds third-order interference beyond the
  continuum path sum of the same screen: E[I₃] against I₃ built from the exact mean amplitudes E K_X (Mecke, as Q.2).
  The difference is the finite-ρ covariance part, which should fall with ρ. Proposed for draft 1; decision 2 of the
  card changes accordingly.

## 8. Development needed before the freeze

- **D1, the size of the effect.** At small N (N_exp ~ 2000–8000, ~100 realisations, h = 0.05 and 0.2): the
  multi-strip fraction of the transmitted weight and κ at the central detector. If κ is below the per-order noise at
  every density the test can afford, the card has no readable question; this decides whether it goes on.
- **D2, a continuum estimate of κ** for the same geometry (decision 3): the multi-strip chains have an exact mean by
  the method of Q.2 extended to several slab elements; the products in μ do not, so the estimate is of the mean
  amplitudes, and their finite-ρ covariance is measured in D1.
- **D3, the Sawant et al. reference** (non-classical paths) read and its κ scale noted, before any comparison is
  written on the card.

## 9. What this test cannot say

- The amplitudes are the retarded chain propagator with fixed real a, b (Q.1). The Born rule here is an assumption of
  the measure μ = K², not a result: the test asks whether the **structure of histories** on an order keeps I₃ = 0, not
  why probabilities are squares.
- The screen uses the embedding (as Q.2).

## Decisions for the author

1. The thick screen (proposal); the thin screen only as instrument I1, since there the test is empty.
2. The reading of section 6 (a measurement with three declared outcomes), or a sharper pass/fail.
3. Whether a continuum estimate of κ for the same geometry (the analogue of the non-classical paths) is a
   prerequisite, before the card is frozen.
