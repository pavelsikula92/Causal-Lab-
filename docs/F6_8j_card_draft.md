# Card F6.8j (draft 0, NOT frozen): the cusp term of the optical age term, π² < ε < 4π²

**Status: draft 0, 30 Nov 2026, for the author's decisions.** The ID F6.8j is a proposal. There is no test file yet.
The card cannot be frozen until the test file exists and every judged point has been exercised at full resolution
(smoke run on the critical rows, as for D2d revisions 3 and 4).

Origin:
- decision of 26 Nov, 13:47 (docs/derivations/f68i_dev.md §7): F6.8i keeps measuring the smooth part Φ; a new card
  with two parts, frozen only after the direct check;
- the author, 27 Nov: the freeze of the two-part card is agreed "for now";
- decision 52 (29 Nov): the card follows the ε = 20 patch.

Development (not results of F6.8j): f68i_dev §6.5 (cusp constants), §7.1 (ε-weight), §7.2–§7.4 (direct check at
ε = 12 and 20).

## Why

The optical age term of an old field is the response of the expected BD action to a field of age T. Its small-γ form
decides how the static field of a source scales (F8.1 needs it), where γ = k²/(2l₂).

Before 26 Nov it was assumed to be the smooth term Φ(ε)γ³ (F6.8f, F6.8i). Beyond the first caustic (ε > π²), the
first-arrival ray jumps along a cut locus that ends in a cusp. The cusp gives a non-analytic term:

    Q(γ, ε) = C Ψ(ε) γ^{11/7} / (2π)   per cusp in p ≥ 0,   C = −8.8324e-3 (universal, from the normal form),
    Ψ(ε) = 1 / (σ′ τ′ N′₀^{9/7})       (the cusp constants at ε).

For small γ this term dominates γ³ by γ^{−10/7}. Through γ ∝ k², it changes the k-dependence of the age term at fixed
ε from k⁵ to k^{15/7} (f68i_dev §7.1).

The development check (§7.2–§7.4) was done at the two ε used to build it, 12 and 20. It gave:
- exponent 1.5707 and 1.5714 at the last γ step;
- coefficient within 0.06 % and 0.04 % at γ = 6.25e-5 (0.01 % and 0.05 % in the limit).

**F6.8j asks whether the same law, with constants fixed in advance, holds at values of ε not used in development.**

## Question

On π² < ε < 4π² (one cusp pair), is the leading small-γ part of the optical age term, computed from the exact needle
around the cusp, equal to C Ψ(ε) γ^{11/7}/(2π)? Specifically:
- the exponent is 11/7;
- the coefficient is C Ψ(ε), with C not fitted and Ψ from the cusp constants computed before the run.

## Two parts (decision of 26 Nov)

E(γ, ε) = C Ψ(ε)(2π)⁻¹ γ^{11/7} + Φ(ε) γ³ + …

- **Part A, the cusp term: judged.** Below.
- **Part B, the smooth part Φ(ε): not judged here.** Φ is the question of F6.8i (deferred by decision 52; its D3
  machinery is not finished). F6.8j reports Ψ(ε). The sum and the ratio (C/(32π))γ^{−10/7}Ψ/Φ are reported only once
  F6.8i gives Φ.
- Further terms are allowed. If the direct computation finds a term that is neither γ^{11/7} nor γ³, it is reported.

**Order of limits:** γ → 0 first, then ε. Every judged point has ε − π² ≫ γ^{4/7} (§7.1).

## What is computed

**The exact needle on the (σ, τ) patch around the cusp.** This is the method of diag/f68i_d2d.py revision 4 (md5
32ccc4d4):
- 30 rows of the f68i_d2b_nf layout (ns 3, nt 6, τ ≥ 0 doubled);
- per-decade ψ windows;
- s-panel breaks at the action gaps of later rays;
- N_GL 60, MAX_WIDEN 12.

The normal form is used only to place the nodes and to state the prediction.

**Judged ε (not used in development): 11, 16, 30.**
- ε 11 lies near the birth (ε − π² = 1.13), ε 16 in the middle, ε 30 near the end of the first cusp pair (4π² ≈ 39.5).
- ε 35 and 39 are avoided because the envelope needs guide rays at the true p_c there (§6.5, revision 2.2).

**γ = 0.004, 0.001, 0.00025, 6.25e-5** (the development grid).

**Cusp constants, fixed before the run and written into the test file:**
- p_c* and N′₀ by diag/f68i_d2d_pc.py: N′(q) regular down to q = 6.9e-4, N′₀ the limit q → 0 (§7.4);
- σ′ and τ′ by diag/f68i_d2c.py revision 2.2 at p_c* (§6.5);
- Ψ = 1/(σ′ τ′ N′₀^{9/7}).

The constants are computed by Claude in its workspace and listed in a table on the card before the freeze. They are
not changed after the run.

## Metrics

Per ε and γ:
- **Q**: the τ- and σ-integral of J over the patch, tails included;
- **R = Q / Q_nf**: Q against the normal form with the card's constants on the same nodes. This removes the coarse
  quadrature of the patch, which is the same for both: Q_nf is 0.9935 of the prediction at every γ in development;
- **x**: the local exponent between γ = 0.00025 and 6.25e-5.

## Criterion (proposed)

Per ε, at γ = 6.25e-5:
- **holds** if |R − 1| ≤ 0.005 and |x − 11/7| ≤ 0.005;
- **fails** if |R − 1| > 0.02 or |x − 11/7| > 0.02;
- **unclear** otherwise.

The verdict:
- **INSTRUMENT_FAILED** if an instrument fails. No statement is made then.
- **FAILED** if any ε fails.
- **PASSED** if all three hold.
- **UNDECIDED** otherwise, with the sub-label "inconclusive". The bands are not widened after the run.

Basis of the bands (development, corrected constants):

| ε | R at 6.25e-5 | limit | x at the last step |
|---|---|---|---|
| 12 | 0.99945 | ≈ 1.0001 | 1.5707 |
| 20 | 1.00044 | ≈ 1.0005 | 1.5714 |

0.5 % is about ten times the larger development deviation. It covers:
- the unattributed 0.05 % at ε 20;
- a slower γ-convergence near the birth. At ε 12, R was 0.988 at γ = 0.004.

2 % excludes any confusion with γ³ (x = 3) and any error in C of the size of the old N′ bias (0.5 %).

## Instruments (INSTRUMENT_FAILED if any fails)

- **I1, the needle.** With one window, the per-decade needle reproduces f68f_1b_exact.phase_A at three phases of
  each judged ε, within 1e-7 relative (development: ≤ 1.9e-8).
- **I2, the control without a cusp.** ε = 8, p = θ = 0, one ray. The local exponent between γ = 0.008 and 0.004 lies
  in [2.9, 3.1] (development: 3.05).
- **I3, symmetry.** J(θ_c + t) = J(θ_c − t) at three phases per ε, within 1e-6 relative (development: ≤ 4e-8).
- **I4, the cusp count.** At each judged ε, the scan of f68i_d2d (720 phases, p/p_c ∈ {0.25 … 2.5}) finds:
  - exactly one tie per θ-circle for p < p_c, at θ = −p/2;
  - no tie for p > p_c;
  - mirror symmetry within 1e-10.
- **I5, the node layout.** Q_nf / prediction is the same at the four γ within 1e-3 (development: 0.9935 at every γ).
- **Failed rows.** A row that fails to compute (reported, not cached; revision 3 behaviour) is an instrument failure
  of its ε.

## Reported, not judged

- Q, Q/prediction, R and the σ-tails per ε and γ; all local exponents.
- The cusp constants of the card's ε. Also those of the §6.5 grid (ε 9.9 … 39), recomputed with p_c* and N′₀, with
  Ψ(ε) and Ψ√(ε − π²).
- ∫ ε^{−1/2} Ψ(ε) dε over (π², 4π²) from that grid. It is finite by construction, with an integrable singularity at
  the birth. This is the cusp half of the §7.1 response. It says nothing about ε ≥ 4π².
- The development values at ε 12 and 20 (§7.4), for comparison.

## Reading declared now

- **PASSED:**
  - On π² < ε < 4π², the leading small-γ optical age term of an old field is the cusp term. Its exponent is 11/7 and
    its coefficient is C Ψ(ε)/(2π) per cusp, with C universal and not fitted.
  - The smooth γ³ part (Φ, F6.8i) is subleading by γ^{10/7}.
  - At fixed ε, the age term scales as k^{15/7}, not k⁵. F8.1 and Q.4 use this form.
  - Nothing about ε ≥ 4π² or about whether the static response of an old field converges. Those need the next
    caustics (F6.8i, deferred).
- **FAILED:** the cusp term does not hold as derived at some ε. The normal form, Ψ or the count has to be re-derived
  before F8.1 or Q.4 uses the age term.

## Test file (proposed)

phases/F6_order_dynamics/F6_08j_cusp_term.py:
- imports the needle, patch and scan of diag/f68i_d2d.py revision 4 (md5 recorded; that file then becomes frozen
  together with the card);
- has its own constants table for ε 11, 16, 30 and the instruments;
- caches each row, as D2d does.

Cost: one ε is about one development run (5.4–5.9 h on the author's PC with 6 workers, measured), so three ε are about
three such runs. Each ε is a separate run that resumes from its cache.

## Decisions for the author

1. Part A judged now, Part B (Φ) left to F6.8i; or wait for Φ.
2. The judged ε: 11, 16, 30 (or others; not 12 or 20).
3. The bands: holds 0.5 % / 0.005, fails 2 % / 0.02.
4. The test file imports diag/f68i_d2d.py revision 4 and freezes it with the card (or copies it into phases/).
5. The ID F6.8j.
