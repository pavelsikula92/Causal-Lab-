# Card F6.8j (draft 2, FROZEN 2 Dec 2026): the cusp term of the optical age term, π² < ε < 4π²

**Status: FROZEN by the author, 2 Dec 2026, 08:31 (decision 58: "zmrž a pokud byl passed tak ať je passed").** The
text of draft 2 is frozen unchanged. The test file is unchanged (sha256 952f4107…, LF md5 a7b4593f), so the three part
runs on it are the verdict (as stated below): eps11 results/F6_order_dynamics/F6.8j/20261201T134502Z_eps11_seed0_952f4107,
eps16 20261201T202810Z_eps16_seed0_952f4107, eps30 20261202T015023Z_eps30_seed0_952f4107. **Verdict: PASSED** (all three
ε hold; instruments I1–I5 OK in every part).

**Status before the freeze: draft 2, 1 Dec 2026.**
- The choices follow decision 54. The test file is phases/F6_order_dynamics/F6_08j_cusp_term.py, revision of 1 Dec
  (hash in the delivery note). It replaces md5 fd921176 / sha256 c766b222.
- Smoke run:
  - the copied code gives J and the patch nodes bitwise equal to diag/f68i_d2d.py;
  - quick runs of eps11 and eps30 with the redesigned I4: I2–I5 OK at both;
  - critical rows at γ = 6.25e-5 (ns 3, nt 6), row integral / normal form, no guide rays:

    | ε | row 14 (σ̂ −0.113) | row 15 (σ̂ +0.113) | row 10 (σ̂ −1.75) |
    |---|---|---|---|
    | 16 | 0.99924 | 0.99905 | 0.99847 |
    | 30 | 0.99992 | 0.99998 | 0.99972 |

  - I1 failed at ε 30 in the quick run, and on the old file it also fails at ε 16. The cause is the reference grid,
    not the needle (see I1). It is revised in draft 2.
- The part eps11 under the old file (record 20261201T001132Z_eps11_seed0_c766b222) gave PASSED: R 0.99782,
  x 1.5694. It is development for this card, because the file changed. All three parts run again with the revised
  file.
- The card is frozen only by the author. Unless the file changes, a part run now becomes the verdict at the freeze,
  because the cache is keyed by the file hash.

**Draft 1 → 2:**
- I1 (b) is compared with the refined reference (author, 1 Dec);
- the I2 text now matches the test file (ε 9, band [2.7, 3.3]; draft 1 still had the draft-0 wording ε 8, [2.9, 3.1]).

**Draft 0 → 1:**
- the constants table;
- I4 redesigned after the first quick run (below);
- the quick run's coarse layout noted.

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

The constants were computed by Claude in its workspace. They are written into the test file and are not changed after
the run:

| ε | p_c* | σ′ | τ′ | N′₀ | Ψ |
|---|---|---|---|---|---|
| 11 | 1.841531345 | 0.726640 | 6.943238 | 1.173173 | 0.161413 |
| 16 | 3.725267499 | 1.499278 | 6.394224 | 1.259985 | 0.077498 |
| 30 | 5.202346198 | 2.202061 | 5.295576 | 1.472556 | 0.052139 |

Sources:
- p_c* and N′₀: records diag/out/f68i_d2d_pc_20261130T142358Z (ε 11), 142637Z (ε 16), 142359Z (ε 30).
  - p_c* lies above the d2c p_c by +1.0e-6, +0.8e-6 and +1.9e-6.
  - The fit of N′₀ is stable within 6e-6 between the q ranges.
- σ′ and τ′: d2c records 20261126T085437Z (ε 11) and 111759Z (ε 16, 30).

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

- **I1, the needle.** Three phases per part: the two development phases (ε 8, p 2, θ 0.7; ε 12, p 2.4, θ 5.08) and
  one phase of the part's ε (p = p_c/2, θ = −p/2 + 1).
  - Identity: the needle with one window on the reference's grid (N_V 4001, N_PSI 4001) equals
    f68f_1b_exact.phase_A within 1e-10 relative.
  - Accuracy: the per-decade needle agrees with phase_A on the refined grid N_V 8001, N_PSI 16001 within 1e-7
    relative. The deviation from the 4001 grid is reported only.
  - Revision of 1 Dec (the author chose it): the first version compared the per-decade needle with the 4001 grid.
    That grid's own trapezoid error at small q exceeds the tolerance at ε 16 (1.0075e-7) and ε 30 (7.0e-6). The
    per-decade needle is stable under NPSI ×2 and ×4 (about 1e-10), and the refined reference moves towards it.
    Deviation of the per-decade needle from the reference at grids 4001 / 16001 / 64001:

    | phase | 4001 | 16001 | 64001 |
    |---|---|---|---|
    | ε 8 | 1.9e-8 | 2.9e-9 | 4.3e-10 |
    | ε 12 | 4.3e-9 | 6.7e-10 | 1.3e-10 |
    | ε 11 | 6.3e-8 | 1.4e-9 | 2.7e-10 |
    | ε 16 | 1.0e-7 | 2.4e-9 | 3.6e-10 |
    | ε 30 | 7.0e-6 | 3.7e-8 | 4.4e-8 |

    At ε 30 a remainder of about 4e-8 stays at 64001; its source is not established.
- **I2, the control without a cusp.** ε = 9, p = θ = 0, one ray. The local exponent between γ = 0.008 and 0.004 lies
  in [2.7, 3.3] (γ³, not 11/7; the test file's band; quick runs: 2.876).
- **I3, symmetry.** J(θ_c + t) = J(θ_c − t) at three phases per ε, within 1e-6 relative (development: ≤ 4e-8).
- **I4, the cusp count.** At each judged ε, at p/p_c ∈ {0.25, 0.5, 0.9, 0.98, 1.02, 1.1, 1.5, 2.5}:
  - on the line θ = −p/2, the two lowest rays tie (gap ≤ 1e-8, ray search with B.N_V 6400) for p < p_c, and do not
    tie for p > p_c;
  - a θ scan of 720 phases finds no tie off the line (|θ + p/2| > 1e-6). A tie is a jump of the first-arrival ray
    whose refined point has a gap ≤ 1e-8. Steep but continuous changes of one ray are not ties;
  - mirror symmetry within 1e-10.

  Why the redesign: the first quick run (scan only, 90 phases, B.N_V 800) failed at ε 11, p/p_c 0.98. Just below p_c
  the three rays fall into one cell of 800 slopes, and the refined point had one ray, 8.6e-4 from the line. Checked
  after the redesign:

  | ε | p/p_c | line gap | extra jumps |
  |---|---|---|---|
  | 11 | 0.9 | 2e-13 | one single-ray jump, not a tie |
  | 11 | 0.98 | 1e-13 | one single-ray jump, not a tie |
  | 11 | 1.02 | one ray | three single-ray jumps, no tie |
  | 16 | 0.9 | 9e-13 | none |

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

## Test file

phases/F6_order_dynamics/F6_08j_cusp_term.py (decision 54):
- The needle, patch and symmetry code is copied from diag/f68i_d2d.py revision 4. Its numerics are unchanged,
  checked bitwise.
- The shared frozen modules f68f_1b, f68f_1b_exact, f68f_1c, f68f_common and f68i_d2b_nf are imported from diag.
- It has its own constants table and the instruments.
- One part per ε: `python run.py F6.8j --part eps11` (eps16, eps30).
- Rows and instruments are cached in results/F6_order_dynamics/F6.8j/cache under the hashes of the file and its
  modules.
- **The quick run** (ns 1, nt 2, γ 0.004 and 0.001) checks only that the code runs. Its layout is far too coarse for
  the numbers: Q_nf/prediction ≈ 61 against 0.9935 at ns 3, nt 6.

Cost: one ε is about one development run (5.4–5.9 h on the author's PC with 6 workers, measured), so three ε are about
three such runs. Each ε is a separate run that resumes from its cache.

## Decisions

Taken (decision 54):
- Part A judged now; Φ stays with F6.8i.
- Judged ε 11, 16, 30.
- The bands above.
- The code copied into phases.
- The ID F6.8j.

Open: the freeze of this draft with the test file's md5, by the author.
