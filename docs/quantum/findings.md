# Findings of the quantum section

The verdicts of the quantum tests (IDs Q.n) and their reading, kept apart from the classical findings
(`docs/findings.md`). The notes and the rules of the section are in `docs/quantum/README.md`, the planned tests in
`docs/quantum/planned_tests.csv`.

State of 7 Dec 2026: the section is open (decision 49); four tests judged (Q.1, Q.2, Q.3 PASSED; Q.1c FAILED with seed 0 and PASSED with seed 1, not replicated); Q.4 in the
form R2 closed without a verdict (decision 57).

## Holds

- **Q.1: one sprinkled 1+1 order carries Johnston's sum-over-chains propagator; its error falls as ρ^{−1/2} at fixed
  mτ, both at a fixed pair and over the order's own elements (PASSED, calibration, replicated)**
  - **Setup:** card docs/quantum/Q1_card_draft.md draft 1, frozen (decision 50). Light-cone square, τ_xy = 1, m = 2, 5,
    10, N_exp = 1000, 4000, 16000, 2000 realisations per point. Run by the author 28 Nov on the frozen file (sha256
    d58fd228, core 6eac15c4), 870 s. Record results/Q_quantum/Q.1/20261128T102351Z_main_seed0_d58fd228.json.
  - **Instruments (all OK):**
    - I1: the recursion against the dense solve, 1.0e-15;
    - I2: the exact mean ½J₀(m) at all nine points, max |z| 2.40 (tol 3.5);
    - I3: the non-negative null (b = +m²/ρ) has mean 13.6208 against ½I₀(5) = 13.6199 (+0.07 SE). It is positive,
      without the zeros of J₀.
  - **Criterion:** all six slopes in band [−0.65, −0.40] (bootstrap 95 %).

    | m | M1 (spread at the pair) | M2 (error of one order over its elements) |
    |---|---|---|
    | 2 | −0.501 [−0.517, −0.484] | −0.490 [−0.506, −0.478] |
    | 5 | −0.502 [−0.518, −0.487] | −0.494 [−0.503, −0.485] |
    | 10 | −0.510 [−0.526, −0.493] | −0.504 [−0.510, −0.498] |

  - **Reported:**
    - The slopes of median |e| and q90 |e| are −0.494 … −0.512. The tails narrow at the same rate as the bulk; there
      are no rare large errors that stay.
    - The relative error of one order at N_exp = 16000 is 2.1 % / 6.1 % / 7.3 % of |½J₀| at m = 2 / 5 / 10, and 8.3 %
      / 24 % / 30 % at N_exp = 1000. The precision is set by m²/ρ: at a given density, heavier fields are carried less
      precisely by one order.
  - **Reading (declared on the card):**
    - The first instrument of the quantum section is calibrated. The propagator does not appear only in the average
      over orders: it is carried by the single realised order, with Poisson self-averaging.
    - This is a calibration; it has no physical conclusion of its own.
    - It says nothing about 3+1 (Q.1b), interference against the non-negative flow (Q.2), the Born rule (Q.3), or
      m²/ρ → 1.
  - **Replication (seed 1, PASSED):** results/Q_quantum/Q.1/20261128T104119Z_main_seed1_d58fd228.json (same file
    and core, 900 s).
    - Slopes: M1 −0.477 [−0.494, −0.461] / −0.494 [−0.511, −0.478] / −0.513 [−0.530, −0.497]; M2 −0.501 / −0.501 /
      −0.503, all in band.
    - I1 8.9e-16, I2 max |z| 1.64, I3 −1.04 SE.
    - Relative error at N_exp 16000: 2.1 % / 6.4 % / 7.6 %.
    - The verdict is replicated.

- **Q.2: two-slit interference is carried by one sprinkled order: the class amplitudes have the exact continuum means,
  the error of one order falls as ρ^(−1/2), and one order shows the sign of the continuum interference (PASSED,
  mechanism)**
  - **Setup:** card docs/quantum/Q2_card_draft.md draft 1, frozen (decision 62). 1+1, source (0, 0), screen line t 1
    with openings [−0.25, −0.15] and [0.15, 0.25], detectors t 2 (25 positions, x −0.6 … 0.6); crossing classes (each
    chain crosses the screen line once); retarded chain propagator of Q.1; m = 5, 10; ρ = 2000, 8000, 32000 (about
    6 000, 24 000, 97 000 elements); R = 1000. Run by the author 6-7 Dec on the frozen file (sha256 7579d51d), 13 533 s.
    Record results/Q_quantum/Q.2/20261206T234018Z_all_seed0_7579d51d.json.
  - **Criterion:** PASSED if every |z| of M1 ≤ 4.15 (family-wise 1 % over 300), the M2 exponent in [0.35, 0.65] at
    both masses, and the sign fraction ≥ 0.9 where ≥ 3 strong positions; FAILED if |z| > 5 or exponent < 0.2.
  - **Measured:**
    - M1 (class means against the exact Mecke means): max |z| 2.75 over all 300 values; χ²/n 0.45-1.89 per class.
    - M2 (the error of one order): exponent 0.503 (m 5) and 0.527 (m 10).
    - Sign of the interference at ρ 32000: 1.00 on 21 positions (m 5) and on 6 (m 10); at ρ 8000 1.00 on 5 (m 5).
  - **Instruments (all OK):** I1 K_full against ½J₀(mτ), max |z| 2.11 (≤ 3.99); I2 completeness 2.1e-14; I3 exact means
    with doubled nodes 8.5e-15; I4 mirror 0.
  - **Reported:** the non-negative null (b > 0, m 5, ρ 2000): the mean cross term is positive at every detector
    (min +6135), no negative cross terms: without the sign of b there is no destructive interference.
  - **What it says:** the interference of two routes is not an ensemble effect: one order carries it, with the exact
    continuum mean and an error that falls as ρ^(−1/2). With Q.3, the chain propagator on an order has the
    interference structure of quantum mechanics at second order and adds none at third order in the continuum limit.
  - **What it does not say:** the amplitudes are the retarded chain propagator with real a, b (Q.1), not a unitary
    evolution; the measure μ = K² is assumed; the screen uses the embedding; 1+1.

- **Q.3: on a thick three-strip screen the order adds no third-order interference beyond the path sum of the same
  screen in the continuum limit; what it adds falls as 1/ρ (PASSED, mechanism)**
  - **Setup:** card docs/quantum/Q3_card_draft.md draft 2, frozen (decisions 62, 63). 1+1, source (0, 0), slab
    t ∈ [1, 1 + h], strips A, B, C of width 0.08 at x = −0.3, 0, 0.3 (gap 0.22), detectors t 2.2 (25, the centre
    judged), retarded chain propagator of Q.1 (a = ½, b = −m²/ρ), m = 5, h = 0.2, 0.5, 0.8, ρ = 500 … 8000,
    4000 realisations per point. Run by the author 4 Dec on the frozen file (sha256 77b93997), 13 836 s. Record
    results/Q_quantum/Q.3/20261204T182508Z_all_seed0_77b93997.json.
  - **Split:** E[I₃] = I₃(E K) + Σ_X w_X Var K_X. The first part is the path sum of the screen (E K_X does not depend
    on ρ); the second is what the discreteness of the order adds.
  - **Instruments (all OK):** I1 thin screen |I₃|/max μ 8.2e-15; I2 the classes equal those of Q.2, 0; I3 one covering
    strip gives the full K, 0; I4 mirror, 0 (tol 1e-12); I5 I₃(E K) the same at every density, max 1.90 / 0.75 / 0.80 SE
    (h 0.2 / 0.5 / 0.8; tol 3).
  - **Criterion:** fit cov = c0 + c1/ρ at the centre; PASSED if |c0| ≤ 3 SE and SE ≤ 1 % |I₂|.

    | h | c0 | SE/|I₂| | c1 | exponent of |cov| | I₃(E K) | κ_geom = I₃(E K)/|I₂| |
    |---|---|---|---|---|---|---|
    | 0.5 | +7.1e-8 ± 5.3e-8 (1.3 SE) | 1.2e-4 | +1.75e-3 | 1.01 (5 densities resolved) | −9.90e-6 | −0.022 |
    | 0.8 | −2.1e-7 ± 3.1e-7 (0.7 SE) | 1.9e-4 | −5.3e-4 | not resolved | −9.47e-4 | −0.59 |

  - **Reported:**
    - The control below the gap (h 0.2): |I₃| ≤ 1.2e-15 on every realisation; a chain cannot visit two strips.
    - E[I₂(A, B)] at the centre is non-zero beyond 5 SE at every density: −4.4e-4 (h 0.5), −1.6e-3 (h 0.8) at ρ 8000.
    - At h 0.5 the covariance part falls exactly as 1/ρ (exponent 1.01): +5.3e-6 at ρ 500 to +3.0e-7 at ρ 8000.
    - The non-negative null (b > 0, h 0.8, ρ 2000): E[I₃] = +470, I₃(E K) = +465; the classical weights are not additive
      on a thick screen either.
  - **What it says:** the sum over chains of one order obeys the Born-rule structure of its own continuum path sum: the
    third-order interference it adds vanishes as the density grows, at the rate 1/ρ. The third-order term that remains
    (κ_geom up to −0.59 at h 0.8) belongs to the screen geometry: chains that visit several strips, the analogue of the
    non-classical paths of continuum quantum mechanics. Its size here is that of the retarded chain propagator with
    a = ½, not of a physical screen; it was not compared with the literature (Sawant et al., D3 of the card).
  - **What it does not say:** the measure μ = K² is assumed, not derived; the screen uses the embedding; one mass, 1+1.

## Does not hold

- **Q.1c: one sprinkled 1+1 order carries the continuum SJ vacuum within the statistics at m = 5 and 20, but not at
  m = 10 (FAILED, calibration, seed 0); the replication with seed 1 PASSED: not replicated**
  - **Setup:** card docs/quantum/Q1c_card_draft.md draft 1, frozen (decision 51). Light-cone square, m = 5, 10, 20,
    N_exp = 1000, 2000, 4000, 8000, 12 probe pairs in 8 groups, R = 48 per (m, N_exp, group). Run by the author on 8
    workers, 28-30 Nov, on the frozen file (sha256 2defb344, core 6eac15c4), 125 926 s. Record
    results/Q_quantum/Q.1c/20261130T042743Z_main_seed0_2defb344.json.
  - **Instruments (all OK):**
    - I1: |Re Q − |Δ|/2| 7.3e-15, |Im Q − Δ/2| 2.7e-15;
    - I2: the mean of K_R at the timelike pairs, max |z| 3.90 (tol 4.0);
    - I3: general position OK;
    - I4: the non-negative null differs from W_SJ by far (rms bias 1.44, p 0).
  - **Criterion at N_exp = 8000 (bias) and over the four densities (fluctuation):**

    | m | χ²/12 at 8000 | p | bias | fluctuation slope [95 %] | fluctuation |
    |---|---|---|---|---|---|
    | 5 | 1.10 | 0.358 | consistent | −0.465 [−0.557, −0.428] | falls |
    | 10 | 2.78 | 0.00085 | **deviant** | −0.429 [−0.486, −0.354] | falls |
    | 20 | 1.03 | 0.42 | consistent | −0.497 [−0.562, −0.432] | falls |

    The bias at m = 10 is deviant (p < 0.001), so the verdict is FAILED. The bands are not widened after the run.
  - **Reported (not judged):**
    - rms bias (units of ¼) at N_exp 1000 / 2000 / 4000 / 8000: m = 5: 0.0150 / 0.0083 / 0.0042 / 0.0055; m = 10:
      0.0176 / 0.0135 / 0.0082 / 0.0071; m = 20: 0.0385 / 0.0167 / 0.0175 / 0.0066. Slopes against ln N_exp: −0.53,
      −0.47, −0.76. The bias falls with the density.
    - At m = 10 the bias falls at about the rate of the statistical error, so χ²/12 stays at 1.9-2.8 at all four
      densities. No single pair dominates at N_exp 8000: max |z| 2.7, χ² spread over the 12 pairs.
    - Over all 12 cells (3 m × 4 densities) Σχ²/144 = 1.99: an excess over the statistics is present at every m, not
      only at the judged point; at m = 5 and 20 it falls below the threshold at N_exp 8000.
    - At m = 20, N_exp 1000 and 4000, the two shortest pairs (time 1, space 1) lie below the reference (z −2.7 to
      −3.7).
    - The offset of the continuum SJ state against Minkowski: +0.012 … +0.041 at m = 5, −0.005 … +0.007 at m = 10,
      −0.002 … +0.002 at m = 20.
  - **Reading (declared on the card):** a systematic difference from the continuum SJ state remains at the highest
    density at m = 10. Test A (Q.2) would then need another vacuum (or an ensemble), decided before it is designed.
    The fluctuation of one order falls at all three m.
  - **Not established (Claude's remarks, unverified):** whether the deviation is a finite-density effect that vanishes
    in the limit (the bias falls with N_exp), a property of the spectral construction (the causal-set SJ spectrum is
    known to depart from the continuum at small eigenvalues: Sorkin and Yazdi, arXiv:1611.10281; Afshordi et al.,
    arXiv:1207.7101), or a fluctuation near the threshold (p 0.00085 against 0.001). The replication (seed 1,
    decision 52) is the next step; none of this changes the verdict of seed 0.
  - **Replication, seed 1 (7 Dec 2026): PASSED. The two verdicts disagree: Q.1c is not replicated.**
    - Revision 2 of the test file (sha256 d4db20cc, core 6eac15c4; decision 53), run by the author, 43 789 s, no file
      changed during the run. Record results/Q_quantum/Q.1c/20261207T120505Z_main_seed1_d4db20cc.json.
    - Instruments all OK: I1 1.7e-12; I2 max |z| 2.59 (tol 4.0); I3 OK; I4 rms bias 1.444, p 0.

      | m | χ²/12 at 8000 | p | bias | fluctuation slope [95 %] | fluctuation |
      |---|---|---|---|---|---|
      | 5 | 1.18 | 0.288 | consistent | −0.495 [−0.548, −0.425] | falls |
      | 10 | 0.62 | 0.829 | consistent | −0.458 [−0.553, −0.383] | falls |
      | 20 | 2.11 | 0.0136 | consistent | −0.470 [−0.516, −0.393] | falls |

    - Reported: χ²/12 over the 12 cells, m = 5: 1.21 / 2.63 / 0.86 / 1.18; m = 10: 3.98 / 1.27 / 2.13 / 0.62;
      m = 20: 4.91 / 4.22 / 3.15 / 2.11 (N_exp 1000 … 8000); Σχ²/144 = 2.36. As with seed 0, an excess over the
      statistics is present at lower density and falls with N_exp. rms-bias slopes −0.47, −0.81, −0.73.
    - The runs are not pooled (R132). Seed 0 deviant at m = 10 (p 0.00085, just under 0.001); seed 1 consistent at
      every m, with m = 20 near the lower band (p 0.0136 against 0.01). Neither verdict is confirmed. How Q.1c is
      closed (a rule fixed before any further run, or a revision with a new ID) is the author's decision.

## Closed without a verdict

- **Q.4 D1: the quantised soft mode (R2) and the classical blur (N2) change the age term over the whole plane;
  the cusp term cannot be isolated in this form (development, no verdict; decisions 56 and 57)**
  - **Setup:** card docs/quantum/Q4_card_draft.md draft 0 (not frozen; closed by decision 57). Script
    diag/q4_dev.py, Claude's container, 1 Dec. Cusp normal form V(a) = a⁴/4 + σa²/2 + τa, λ = N′ = 1, dimensionless
    ħ = 0.03.
    - R2: w_ħ(c) = (3πħ/(2√2)) Σ_n (c − (E_n − E_0))₊, reference E_0.
    - N2: the classical needle blurred by a Gaussian of width ℓ = e₀ħ^{4/3}, e₀ = 0.420805.
    - Classical control: the needle of f68i_d2b_nf, whose plane integral is Cγ^{11/7}, C = −8.8324e-3.
  - **Records:** diag/out/q4_dev_checks_20261201T105125Z, q4_dev_scan_20261201T105136Z,
    q4_dev_domain_20261201T112256Z (.txt and .json each).
  - **Numerics of R2 (checks): stable.**
    - The levels pass the harmonic and pure-quartic checks and grid halving.
    - w_ħ with V_min as the reference tends to w as ħ → 0 (Weyl/Riesz).
    - J_ħ is stable against nodes and grid, and symmetric in τ.
  - **Locality (scan).** Away from the cusp, J_ħ and J_blur do not fall with σ or τ, while the classical J falls
    as σ⁻⁵.
  - **Procedure for the plane integral (domain).**
    - The plane is laid out in the canonical variables of the cusp: σ = γ^{4/7}σ̂, τ = γ^{6/7}τ̂.
    - Rows: |σ̂| ≤ Σ̂, with Σ̂ = 1, 2, 4, …, 1024 (Gauss-Legendre, 3 nodes per segment).
    - Columns: τ̂ ≤ t·max(|σ̂|, 1)^{3/2}, with t = 0.1, 0.3, 1, 4, 10, 30 (the τ segments of f68i_d2b_nf, 6 nodes
      each).
    - No tail fits. γ = 0.4, 0.1, 0.025 at ħ 0.03.
  - **Classical control.**
    - The partial integrals settle for Σ̂ ≥ 8 and t ≥ 4, at 0.908 Cγ^{11/7} for all three γ. The canonical layout
      makes the classical term exactly self-similar, so the equal ratio is by construction.
    - The 9 % shortfall is the σ̂ quadrature. A scratch check at γ 0.1 (Σ̂ ≤ 32, t ≤ 10) gives 0.908 with 3/6
      nodes, 0.997 with 6/6 and 0.9993 with 8/16.
    - In the far corner (Σ̂ ≥ 256 with t = 30, and Σ̂ = 1024 with t ≥ 4) the control itself drifts away from its
      plateau, up to −9.9e-3 against −2.15e-4 at γ 0.1. This layout does not resolve that corner.
  - **Results** (the partial integral at Σ̂ = 1024, t = 30; the last factor is per doubling of Σ̂):

    | γ | Cγ^{11/7} | classical | blur N2 | quantum R2 |
    |---|---|---|---|---|
    | 0.4 | −2.09e-3 | −1.90e-3 (plateau) | +2.2e4, ×4.8 | +3.6e8, ×4.9 (×7.4 at t 0.1) |
    | 0.1 | −2.37e-4 | −2.15e-4 (plateau) | +5.9e4, ×4.8 | −7.7e5, ×2.1; changes sign between Σ̂ 16 and 32 |
    | 0.025 | −2.68e-5 | −2.43e-5 (plateau) | +1.5e5, ×4.8 | −0.593; −0.539, −0.550, −0.556, −0.570 at Σ̂ 64 … 512 |

    - **Blur** grows steadily with Σ̂ and with t at all three γ, without settling. Its size at fixed domain grows as
      γ falls.
    - **R2** grows without settling at γ 0.4 and 0.1.
    - At γ 0.025, R2 levels off near −0.55 and then drifts by a few per cent at Σ̂ ≥ 512. That drift lies where the
      layout's own control starts to drift, so this run does not decide whether R2 converges there.
    - Where R2 levels off, it is about 2×10⁴ times the cusp term, and most of it comes from |σ̂| ≈ 4–64, away from
      the cusp.
  - **Reading (decision 57).**
    - The numerical implementation of R2 passed.
    - Within this domain, the construction does not show the convergence over the plane that an isolated cusp term
      needs. Where it may converge, it is dominated by the region away from the cusp.
    - So R2 cannot test the quantum regulation of the cusp on its own. H3 stays open.
  - **Not established:**
    - Whether the R2 and blur integrals diverge in the mathematical sense. A finite domain shows steady growth,
      not a proof.
    - Whether R2 at small γ converges.
    - How the growth depends on ħ: only ħ 0.03 was run.
  - **Correction (Claude):** on 1 Dec Claude first called the R2 plane integral divergent from a table of three
    points. That was too strong. The author pointed it out in decision 57, and this entry states what the domain run
    shows instead.

## Open

(none yet)
