# Card C2 (draft 1, FROZEN 4 Dec 2026): does a wall of the C0 field fall on a curved 3+1 order as the continuum predicts?

**Status: draft 1, FROZEN by the author 4 Dec 2026 (decision 61), unchanged; verdict of F5.8: PASSED.** The author accepted decisions 1–3 on 3 Dec (decision 59):
- the reference is the C1 mean field (judged); the local continuum is reported;
- the window is L 7, T 3.3, ρ 30, with 256 + 256 seeds;
- the bands are |R| ≤ 0.05 (holds) and |R| − 2 SE > 0.10 (fails).

Decisions 4 (arms) and 5 (ID F5.8) were taken as proposed. All three arms share one sprinkling per seed, so the launch
arms run on all 256 + 256 seeds at almost no extra cost.

Test file: phases/F5_gravity/F5_08_wall_fall_3p1.py (hash in the delivery note). Every seed is cached.

## Why

B2 (F5.2c2, PASSED) showed that walls of a field fall alike in a prescribed curved 2+1 order. C1 (F5.3, PASSED,
replicated) showed that the field of the C0 instrument on a curved 3+1 order follows the **exact mean** of the rule
(curvature along the whole null segment), not the local conformally coupled field. C2 joins the two: an extended
defect (a sine-Gordon kink of the C0 field) in a curved 3+1 order. Does it move as the continuum predicts for its
passive weight? This is the weak equivalence principle for an extended field defect in 3+1. The planned sequel (agreed
18 Nov) is a 3+1 active test (F5.2d-like), then mutual (F5.2b-like).

## Model (as in development)

- **Order:** Poisson sprinkling, density ρ, of the metric −Π² dt² + Π⁻² dx² (+ flat y, z), Π² = (x + ℓ)/ℓ, ℓ = 24.
  Its optical metric is H³ of radius ℓ (closed form). y and z periodic (minimum image), which needs L > 2T: wrapped
  cones otherwise (development error of 19 Nov, runs with L 5, T 4, discarded).
- **Field:** the C0 rule (MV8 + counterterm, order-only Green function), sine-Gordon potential μ sin φ; the kink starts
  at rest (arm rest) or moving with v = ±0.3 (arms launch, launchm).
- **Continuum 3+1 reference:** φ_tt = Π⁴ φ_xx − Π² μ sin φ. The passive weight is E − 2σ, so the kink **rises** at the
  particle rate (continuum +0.4418 at t 6.5 against a particle −0.4347; development).
- **Readout:** the kink centre x_c(t) from a profile fit, at t = 0.5, 1, 1.5, 2, 2.5, 3.

## What development showed (not results)

- **Early offset explained.** At t 0.5 the discrete kink is ahead of the local continuum by ~9–10 % of the gravity
  part, the same at ρ 15/30/60 (64 seeds each). The C1 mean field (the exact mean, nonlocal) predicts it without
  tuning: residual +0.8 ± 0.5 % pooled over ρ.
- **The "17 %" at t 3 was not reproduced.** It came from 4 seeds at L 9, T 4. L 7, T 3.3 (16 curved + 17 flat):
  curved − flat at t 3 −1.3 ± 6 %; pooled L9 + L7 at t 3: +1.6 ± 4.9 %.
- **cl14 (author's PC, 256 + 256 seeds, ρ 60, L 5, T 2.45):** R(0.5) +0.22 ± 0.35 %, R(1.0) +1.30 ± 1.12 %, R(1.5)
  +3.07 ± 1.28 % (R = residual beyond the mean field). The flat control had +2.96 ± 1.07 % at t 1 (2.8 SE). The mirror
  test showed the engine exactly symmetric (E = 0 in flat), so it was a fluctuation. The control rule "within 2 SE" has
  a 5 % false-alarm rate: a design weakness, corrected below.
- **Launch arms:** the discrete kink runs ~+0.02 ahead in flat too (not protected by symmetry: v sets a direction),
  so launch arms are read as curved − flat.

## Question

> In a prescribed curved 3+1 order, does the C0 kink move as the reference predicts, within a few per cent of the
> gravity part, up to t = 3?

**The reference (decision 1 below):**
- (a) the C1 mean field (exact mean of the rule; it explains the early offset), or
- (b) the local continuum PDE (then the early ~9 % is a known nonlocal offset, reported, not judged), or
- both, with (a) judged and (b) reported (proposal).

## Measured quantity

For each t in {1, 2, 3} and each arm:
- D(t) = mean over seeds of [x_c,curved(t) − x_c,flat(t)] (paired: same seed numbers, independent sprinklings);
- R(t) = [D(t) − D_ref(t)] / D_ref(t), with D_ref the gravity part of the reference;
- the standard error from the seed-to-seed spread.

Window: L 7, T 3.3, readouts to t 3 (L > 2T asserted), ρ 30. Seeds (proposal): rest arm 256 curved + 256 flat;
launch arms 128 + 128 each. Development: 16 curved + 17 flat seeds gave SE ~6 % of the gravity part at t 3, so 256 + 256
give ~1.5 % (rest) and 128 + 128 ~2 % (launch).

## Instruments (INSTRUMENT_FAILED if any fails)

- **I1 mirror.** One flat sprinkling mirrored x → −x: x_c → −x_c and φ → 2π − φ within 1e-10.
- **I2 flat control.** Flat rest arm, mean x_c(t) within 3 SE of 0 at every t (the theorem gives exactly 0; 3 SE in
  place of 2 SE, after cl14).
- **I3 the reference.** The mean-field solve grid-converged (Δx, Δt halved: change ≤ 1e-4 in x_c); it reproduces the
  discrete kink widths at t 0.5 within 1 %.
- **I4 the cut.** The candidate cut at safety 1.4 against 1.15 on two curved seeds: the same x_c(3) to 1e-4.

## Criterion (proposal)

For the rest arm and the mean of the two launch arms:
- **PASSED** if |R(t)| ≤ 0.05 at t = 2 and 3, and |R(t)| − 2 SE ≤ 0.05 at t = 1;
- **FAILED** if |R(t)| − 2 SE > 0.10 at any judged t;
- **UNDECIDED** otherwise.

Reported, not judged: R against the local continuum; R at t 0.5, 1.5, 2.5; the kink widths; the launch arms
separately; the residual beyond the mean field per t.

## What this test cannot say

- It is a passive test in a prescribed order. It says nothing about how the defect curves the order (active mass) or
  about the dynamics of the order.
- One curvature scale (ℓ = 24) and one density; the ρ scan of development (15/30/60) is reported, not repeated.

## Implementation (to be written after the decisions)

- **Engine:** diag/c2_dev.py unchanged (the rule of C0/F5.3 with the exact curved relation; cut of the candidate set
  on τ² with safety 1.15; periodic y, z with L > 2T asserted). Its arms rest / launch / launchm share one sprinkling per
  seed.
- **Readout:** the centre of the kink by a profile fit at the readout times (development: the readout patch of the
  late window, scratch scripts late.py / scan.py; to be moved into the test file). The fit guess is rounded to 1e-3
  (a guess of ~1e-17 freezes least_squares; development).
- **Reference:** diag/c2_meanfield.py (the C1 mean field: Mecke kernel in the exact H³ geometry, nonlinear
  time-dependent solve) for decision 1 (a); the continuum PDE φ_tt = Π⁴φ_xx − Π²μ sin φ for (b).
- **Seeds:** derive_seed(base, "F5.8", geometry, seed); curved and flat seeds independent (paired by number only).
- **Parts:** curved, flat and reference separately, so that each resumes from its own cache.

## Cost (measured in development, one core of Claude's workspace)

- L 7, T 3.3, ρ 30, arm rest: median 612 s per curved seed (16 seeds, ~140 000 elements), 155 s per flat seed (17).
- Rest arm, 256 + 256 seeds: 256 × (612 + 155) s ≈ 55 CPU-h. Both launch arms at 128 + 128 seeds each, if run as
  separate tasks: another ≈ 55 CPU-h (less if the arms share the sprinkling within one task; to be measured).
- On the author's PC (8 workers, cores ~1.5–2× faster) that is roughly 4 h (rest only) or 8 h (all arms).
- The mean-field reference is minutes.

## Decisions for the author

1. The reference: (a) mean field judged, (b) local continuum reported (proposal), or another split.
2. The judged times (1, 2, 3), the window L 7, T 3.3, ρ 30, and the seed counts (cost above).
3. The bands: |R| ≤ 0.05 holds, |R| − 2 SE > 0.10 fails.
4. The arms: rest judged alone, or rest and launch (proposal: both, launch as curved − flat).
5. The ID F5.8.
