# Q.3 — the quantum measure of a three-opening screen: I₂ and I₃ of the chain propagator (card, draft 1, 4 Dec 2026)

**Status: draft 1, for the author's decisions. Not frozen; development code diag/q3_dev.py, no test file yet.** Depends on Q.2 (the screen construction and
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

As Q.2: source (0, 0), slab from t_s = 1 with thickness h ∈ {0.2, 0.5, 0.8} (draft 1, decision 4; the strip gap is 0.22); three strips of width w = 0.08 at x = −0.3, 0,
+0.3; detectors on t_d = 2.2, x = −0.6 … 0.6 (25 positions); m = 5; ρ ∈ {500, 1000, 2000, 4000, 8000}; R = 4000.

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
- **I5 density independence of the mean.** I₃(E K) agrees across the densities within 3 SE (it must: E K_X does not
  depend on ρ). A failure means a bias in the estimator or the recursion.

## 6. Reading and criterion (proposal, draft 1)

D1 (section 8a) showed that on a thick screen I₃ ≠ 0 already for the mean amplitudes: it is the analogue of the
non-classical paths, a property of the screen geometry. So the test does not ask whether I₃ = 0. It splits I₃ exactly:

    E[I₃] = I₃(E K) + Σ_X w_X Var(K_X),      w = (+1 for A, B, C; −1 for AB, BC, AC; +1 for ABC),

since E[K_X²] = (E K_X)² + Var K_X.
- **I₃(E K)** is the continuum path sum of the same screen. E K_X is independent of ρ (ρb = −m² is fixed), so this
  part is the same at every density. Estimated without bias by K̄_X² − s_X²/R.
- **The covariance part Σ w_X Var(K_X)** is what the discreteness of the order adds to third-order interference. It is
  estimated without bias from the sample variances.

**Criterion (proposal):** at the central detector, for each h above the strip gap:
- **PASSED** if the covariance part, divided by |I₂| at the same density, falls with ρ with a fitted exponent ≥ 0.7 over
  the densities of the test (1/ρ expected), and I₃(E K) agrees across densities within 3 SE (instrument I5 below);
- **FAILED** if the covariance part is non-zero beyond 5 SE at the largest density and its exponent is < 0.35 (a
  departure from the Born rule that does not go away with density);
- **UNDECIDED** otherwise.
- **I₂** must be non-zero beyond 5 SE at the central detector at every density (otherwise FAILED: no interference).
- I₃(E K) and κ_geom = I₃(E K)/|I₂| are reported (the size of the non-classical-path term of this screen), not judged.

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

**D1b, the split (4 Dec; scratchpad q3_split.py on diag/q3_dev.py; R = 2000, centre detector, m = 5; not results):**

| h | ρ | E[I₃] | I₃(E K) | covariance part | E K_ABC |
|---|---|---|---|---|---|
| 0.8 | 250 | −9.51e-4 ± 3.2e-5 | −9.43e-4 ± 3.1e-5 | −8.0e-6 ± 1.3e-5 | 0.177 |
| 0.8 | 500 | −9.58e-4 ± 1.9e-5 | −9.53e-4 ± 1.9e-5 | −5.4e-6 ± 5.1e-6 | 0.179 |
| 0.8 | 1000 | −9.40e-4 ± 1.2e-5 | −9.36e-4 ± 1.2e-5 | −3.9e-6 ± 2.6e-6 | 0.178 |
| 0.8 | 2000 | −9.37e-4 ± 8.3e-6 | −9.35e-4 ± 7.6e-6 | −1.3e-6 ± 1.1e-6 | 0.178 |
| 0.5 | 500 | −6.5e-6 ± 1.6e-6 | −1.20e-5 ± 1.0e-6 | +5.5e-6 ± 1.2e-6 | 0.254 |
| 0.5 | 2000 | −9.2e-6 ± 5.1e-7 | −1.04e-5 ± 4.9e-7 | +1.17e-6 ± 2.1e-7 | 0.253 |

Reading (development):
- I₃(E K) is the same at every density within its errors, as it must be.
- The covariance part falls with ρ: at h 0.5 by 4.7 ± 1.3 for a factor 4 in ρ (about 1/ρ); at h 0.8 it is within
  1–2 SE of zero at every density, with errors that fall about as 1/ρ.
- Cost: 2000 realisations at ρ 2000 take about 2 min on this container. A test at ρ up to 8000 is affordable.

## 8. Development needed before the freeze

- **D1, the size of the effect (done: section 8a).** At small N (N_exp ~ 2000–8000, ~100 realisations, h = 0.05 and 0.2): the
  multi-strip fraction of the transmitted weight and κ at the central detector. If κ is below the per-order noise at
  every density the test can afford, the card has no readable question; this decides whether it goes on.
- **D2 (no longer a prerequisite in draft 1, decision 3), a continuum estimate of κ** for the same geometry: the multi-strip chains have an exact mean by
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
2. **Changed in draft 1:** the reading of section 6 splits E[I₃] into the continuum part I₃(E K) (reported) and the
   covariance part (judged: must fall with ρ). Or a different split.
3. The continuum estimate of κ (old decision 3) is no longer a prerequisite: I₃(E K) is measured directly and is
   density-independent. An exact Mecke value of E K_X for the thick screen would be a further instrument, not a
   prerequisite. Proposal: not required.
4. Grid for the test (proposal): h ∈ {0.5, 0.8} (above the gap 0.22) and h = 0.2 (below it, I₃ ≡ 0, a control);
   ρ ∈ {500, 1000, 2000, 4000, 8000}; R = 4000; m = 5; the central detector judged, 25 detectors reported.
5. Whether the Sawant et al. scale (D3) must be read before the freeze. Proposal: yes, but only for the wording of the
   reported κ_geom; it does not enter the criterion.
