# B4-O development, 24 Dec 2026 (decides nothing): sine-Gordon oscillons in the 3+1 continuum against the reach of C0

`osc_radial.c`: spherically symmetric phi_tt = lap phi - sin phi (mass 1), u = r phi, dr 0.05, dt 0.02, r_max 400 with
an absorbing sponge beyond 250; initial phi = A exp(-r^2/R0^2) at rest; core energy E(r < 8).

- **An attractor exists.** For A 3-6 and R0 3-5 the core sheds energy and settles on a plateau E ≈ 380-410 (from
  initial energies 400-2250), e.g. A 4, R0 4: E 419 (t 200-400), 400 (400-600), frequency of phi(0) 0.90 → 0.92 → 0.98
  below the mass 1, central amplitude 4.2-5.0 rad; the plateau ends at t ≈ 730 (half of its energy). Small or narrow
  profiles (A ≤ 2, or R0 ≤ 2) disperse within t ≈ 100. The higher terms of the potential (family V'(phi) = phi - phi^3/6
  + c5 phi^5/120) are not yet scanned.
- **Against the substrate.** The oscillon needs t ≈ 50-100 to form and lives ≈ 700 (units of 1/mass); its core has a
  radius ≈ 4 (≈ 10 ℓ at ρ 30). The C0 rule in 3+1 reaches T ≈ 6-8 at ρ 30, and its noise grows as t^0.85-1.2 with
  sd 0.33-0.50 at t ≈ 5-7 (findings: C0 development rows, 13-14 Nov), against a signal of a few radians at t ≈ 100: the
  substrate falls short by one to two orders of magnitude in time. An oscillon on the order in 3+1 is out of reach
  without a rule whose noise does not accumulate over the whole past.

## 25 Dec: 2+1 (osc_radial2d.c; phi_tt = phi_rr + phi_r/r - sin phi, same grid and sponge)

- Oscillons of 2+1 are far longer-lived: A 3-5, R0 3-5 keep a core energy E ≈ 55-65 to t 3000 (end of the run), still
  alive. A 2, R0 5 keeps 60-72 throughout.
- **A Gaussian of A 3, R0 3 starts practically on the attractor:** E 58.0 → 57.2 (t 20) → 55.1 (t 50) → 54.5 (t 1000):
  no formation time is needed. Narrow profiles (R0 2) disperse within t ≈ 50-200.
- Consequence for the substrate: in 2+1 an oscillon can be prepared on its attractor, so the order need only carry it
  for a few periods (period ≈ 2π/ω ≈ 7), not through a formation of 50-100. In 3+1 the attractor profile (e.g. the
  A 4, R0 4 state at t ≈ 300) could likewise be taken as initial data; the reach T ≈ 6-8 of C0 is still about one period.

## 25 Dec: step 1 on the 2+1 order (osc_2p1_order.py; rule of B1/B2, chain weight variant B; runs osc_2p1_runs.log)

A 3, R0 3 on a flat 2+1 Poisson sprinkling (pyramid X = T + 7), paired with the exact radial sine-Gordon solution;
one sprinkling each; decides nothing.
- ρ 10, T 8 (one period, 89 s): the core rms error rises to ≈ 0.3 by t ≈ 2 and stays 0.27-0.39; the central field
  follows the exact one through the period (e.g. −3.38 / −3.10 at t 3.25, +3.13 / +2.90 at t 6.75).
- ρ 20, T 8 (643 s): error 0.20-0.29 after t ≈ 2, projection on the exact field 0.89-1.07: the error falls with
  density and does not grow over the period.
- ρ 10, T 16 (two periods, 3187 s): the lump persists and oscillates, but its amplitude falls behind (central 2.5
  against 2.9 at t ≈ 7, 1.7 against 2.4 at t ≈ 14) and its half-period shortens (3.65, 3.35, 3.25 against 3.6, 3.6,
  3.45), so by t ≈ 15 the phase is off by about a quarter period (error 0.66-0.73). Consistent in sign with the noise
  softening μ → μ e^(−s²/2) seen in 3+1 plus the smaller amplitude (ω rises towards the mass); not yet measured.
- Cost grows about as N²: ρ 10, T 16 has 157 587 events; ρ 20, T 16 would take ≈ 3-4 h per sprinkling (one core).

## 25-26 Dec: what the order does to the oscillon (osc_2p1_meanfield.py, osc_damping_fit.py; ρ 10, one sprinkling)

- The noise of the field on the order (within-bin variance of φ − φ_exact in the core) is s² ≈ 0.07-0.15 (rising
  from 0 over the first ≈ 2), so the Gaussian softening e^(−s²/2) lowers the mass by ≈ 4-5 %. It does not explain the
  order's oscillon: the softened continuum fits the binned mean field no better than the bare one (T 8: 0.162 against
  0.149; T 16: 0.368 against 0.337), and it shifts the frequency the wrong way (the order's oscillon runs faster).
- A weak friction does: φ_tt + γ φ_t = ∇²φ − sin φ with γ ≈ 0.015-0.02 fits the T 16 mean field to 0.165 overall and
  0.19 over the last four slabs (bare: 0.335 / 0.66; γ 0.04 is too much; a larger mass does not help). At ρ 10 the
  order acts on the oscillon as the continuum with an energy loss of e-folding time ≈ 50-70, i.e. several periods.
- Open: whether γ falls with density (the batch at ρ 10/20/30 on the author's PC answers it) and where the loss goes
  (radiation into the noise, or a dissipative bias of the rule).

## 26 Dec: the batch on the author's PC (ρ 10 and 20 done, 4 sprinklings each; osc_gamma_rho.py,
## diag/out/osc2p1_gamma_20261226.txt) — correction of 25-26 Dec

- **The friction of 25 Dec was one sprinkling.** Per sprinkling at ρ 10 the best γ is +0.016 (seed 0, the one of the
  workspace run), −0.012, −0.003, −0.000: the order makes the oscillon wander in amplitude and phase from sprinkling to
  sprinkling, without a systematic loss. The ensemble mean of the four fits best with no friction (rms 0.163; γ ±0.005
  give 0.196 / 0.216; late slabs t > 10: 0.176 at γ = 0).
- ρ 20: per-sprinkling γ −0.003, +0.004, +0.004, +0.011 (mean +0.004 ± 0.003); the ensemble mean fits to rms 0.087 at
  γ 0.005 and 0.111 bare (late slabs 0.112 / 0.151). The noise variance falls with density: s² 0.117 (ρ 10), 0.063
  (ρ 20).
- Reading: averaged over sprinklings, the order carries the prepared oscillon for two periods as the continuum
  oscillon of the theory, within rms 0.09-0.16 of a field of about 3 rad; each single sprinkling scatters around it,
  less at higher density. ρ 30 is still running.

## 26 Dec: F5.5 development in 2+1 — the oscillon as the source of the order's growth (f55_dev.py, f55_growth.py)

The B3 growth (F5.2d) with the prepared oscillon as its matter; the load is the trace of T (3V + X/2) through the
identity X = (c − φ)□φ − □f, f = cφ − φ²/2 (f55_growth.py: a copy of b3_growth.grow with c a parameter; b3_growth is
unchanged). Continuum reference: L_tt − ∇²L = −κ (3V + X/2) of the flat continuum oscillon, first order in κ. For an
oscillon the time-averaged integrated trace load is its energy (von Laue), so r_L = 1 means: active mass = E.
- c = π (as for the kink) gives the wrong sign: the linear pieces πφ of the load and of the local term must cancel,
  and they do not on the order. c = 0 (f vanishes on the oscillon's vacuum) fixes it.
- A gravity switch s(t) needs the term −s′ ∂_t f, which the rule does not have (it vanishes for the static kink);
  for the oscillon it does not vanish, and the 2+1 Green tail carries it: r_L 0.58-0.90 with the switch (κ 0.01 and
  0.002 alike, ρ 10-30). With gravity on from t = 0 instead, the moved □f term leaves an initial-surface term
  κ f_free/2 (f_free the free wave of the initial data f(0), f_t(0) = 0), computed from the initial data like φ0.
- Gravity from t = 0, κ 0.002, T 8 (one sprinkling each): r_L inside (r < 3) / outside (r 4-8), early (t 1-3.5) and
  late (t 5-8):
  - ρ 10, seed 0: 0.94 / 0.97 / 1.02 / 0.99; seed 1: 1.10 / 1.22 / 1.10 / 1.15; seed 2: 0.95 / 1.16 / 1.00 / 1.09
  - ρ 20: 0.99 / 1.16 / 1.00 / 1.06; ρ 30: 1.08 / 1.03 / 1.04 / 1.03
  - late outside, all five: 1.06 ± 0.03; density 0.997-1.000, no overflow. The late profile at ρ 10 seed 0 follows the
    continuum to 2-5 % at every radius (−0.0301 / −0.0318 at r 0.5, −0.0061 / −0.0061 at r 6.5).
- Reading: the oscillon, a localised structure living on the order, sources the order's growth with the active mass the
  theory gives it (its energy), to about 5 ± 3 %, the single sprinklings scattering by ±10 %.

## 26 Dec: rho 30 batch (4 seeds, T 16) and the damping fit over rho 10/20/30

Output: diag/out/osc2p1_gamma_20261226.txt.

| rho | best gamma (4 seeds) | ensemble rms at gamma 0 | per-slab variance s^2 | noise floor sqrt(s^2/4) |
|---|---|---|---|---|
| 10 | +0.0001 +- 0.0058 | 0.163 | 0.117 | 0.17 |
| 20 | +0.0037 +- 0.0027 | 0.111 | 0.063 | 0.13 |
| 30 | -0.0019 +- 0.0052 | 0.123 | 0.045 | 0.11 |

- No systematic friction at any density: gamma is consistent with 0 everywhere.
- s^2 falls roughly as 1/rho (s^2 * rho = 1.17, 1.26, 1.35).
- The ensemble deviation from the bare continuum is at the 4-seed noise floor at every density, so no systematic
  departure from the continuum oscillon is resolved over 16 time units.
- Seed 1 at rho 30 is an outlier (bare rms 0.47).
- Development only; decides nothing.

## 27 Dec: F5.7 passive batch (40 sprinklings, rho 10, T 12, kappa 0.01, Q 40, a 1.5, d 5), development only

Output: diag/out/f57p_summary_20261227.txt.
- No overflow; min L -0.88.
- The paired drift of the V centroid (kappa minus kappa 0, same candidates) is significant: -0.17 +- 0.01 averaged
  over t 2-6.
- It does not follow the test-body fall:
  - late (t 9-12) the drift is +0.05 +- 0.04, while the test body falls -0.27 to -0.44;
  - a fit of drift = r * fall over t > 8 gives r = -0.02 +- 0.14.
- Reason found with the continuum reference (diag/osc/f57_continuum_ref.py: the sine-Gordon field on
  ds^2 = -Pi^2 dt^2 + dx^2 + dy^2 with Pi = exp(L) of the same load, 2D grid; dx 0.1 and 0.07 agree):
  - the per-slab (0.5) V centroid swings with the breathing (V period about 3.5), by -1.0 / +0.3 at the V minima,
    in the continuum too;
  - so it is not a position readout.
- Averaged over one V period (ratio of sums over 3.5), the continuum oscillon falls smoothly. Around t 10.25:
  - V r<5: -0.31; energy r<5: -0.26; test body: -0.28.
  - The extended field oscillon falls like a test body within about 10-20 % in the continuum.
- The batch run also carried the oscillon's own gravity (kappa on both its own load and the inserted one), which shifts
  its breathing and hence the per-slab readout.
- Next: rerun with the own load off (--own 0, pure test field, the exact counterpart of the continuum reference) and
  per-slab sums stored, so the one-period readout can be formed; diag/osc/f57_passive_summary.py compares it with the
  continuum field and the test body.

## 28 Dec: F5.7 passive batch with the own load off (--own 0, 40 sprinklings, rho 10), development only

Output: diag/out/f57p_own0_summary_20261228.txt (continuum reference with the order's metric, b = -1).

**The order's metric.** It is ds^2 = -Pi^2 dt^2 + Pi^-2 (dx^2 + dy^2), read off f55_growth:
- cone test d^2 < Pi^4 dt^2;
- proper time Pi^2 dt^2 - d^2 / Pi^2;
- realised density rho / Pi = sqrt(g) rho.
The first continuum reference had flat space (b = 0); f57_continuum_ref now takes --b, default -1.

**One-period readout (V r<5), t about 9.75:**
- order: -1.28 +- 0.02;
- continuum field in the same potential: -0.11;
- test body: -0.23.
The order oscillon falls about 5x a test body and about 10x the continuum field. With the core only (r<3), the order
gives -0.55, about 4x the continuum. The order drift starts at t about 2, when only the near side of the oscillon is in
the field. Statistically it is far beyond noise.

**Checks:**
- Not discreteness: rho 6 gives the same (-1.20 at t 9.25, 3 seeds).
- Decomposition (diag/osc/f57_diag), drift at t 9.25:
  - geo 1 (thinning only): -0.004;
  - geo 2 (cones only): -1.19;
  - geo 3 (model): -1.20;
  - geo 0: 0.
  The excess comes entirely from the cone / proper-time structure of the grown order.
- The flat free wave phi0 of the order runs, modelled in the continuum (--flat-phi0), roughly doubles the continuum
  fall. That is not enough.
- In a uniform potential L0 -0.15 the order oscillon slows its breathing about like the continuum (order omega_V
  1.55 -> 1.25, continuum 1.81 -> 1.30; rough, 9 time units). No gross anomaly without a gradient.
- The load's own L on the order is 20-40 % deeper than F5.radial_L. Its gradient at r 5 is about the same.

Open: what in the order's field rule (variant B: flat phi0, flat-calibrated Green weights over the order's cones) gives
the oscillon a response to a cone gradient about 5-10x the covariant one. Not yet determined.
