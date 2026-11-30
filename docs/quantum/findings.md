# Findings of the quantum section

The verdicts of the quantum tests (IDs Q.n) and their reading, kept apart from the classical findings
(`docs/findings.md`). The notes and the rules of the section are in `docs/quantum/README.md`, the planned tests in
`docs/quantum/planned_tests.csv`.

State of 30 Nov 2026: the section is open (decision 49); two verdicts (Q.1 PASSED, Q.1c FAILED).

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

## Does not hold

- **Q.1c: one sprinkled 1+1 order carries the continuum SJ vacuum within the statistics at m = 5 and 20, but not at
  m = 10 (FAILED, calibration, seed 0, not yet replicated)**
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

## Open

(none yet)
