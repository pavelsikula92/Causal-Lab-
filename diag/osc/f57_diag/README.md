# F5.7 passive fall: diagnosis of the excess (28 Dec, development only, decides nothing)

Scripts are run from the repo root (python diag/osc/f57_diag/<script>); outputs in diag/out/f57_diag/.

- decomp_run.py GEO SEED: rho 6, T 12, own 0, kappa 0.01 vs 0 on the same candidates.
  - geo bits (f55_growth): 1 thins by L, 2 uses the cones and proper time of Pi = e^L.
- decomp_summary.py: one-period (3.5) V r<5 drift per geo.
- uniform_order.py L0 SEED and uniform_continuum.py: the oscillon in a uniform potential L0 (breathing frequency).
- L_order_vs_continuum.py: the inserted load's L on the grown order vs F5.radial_L.

## 28 Dec afternoon: the excess is field amplification at the load, not a fall

Data in diag/out/f57_diag/; the axial V profile is stored per slab (hist, |y| < 2.5, bins of 0.5 in x - d).

**scan_run / scan_summary** (rho 6, own 0). The paired difference of the late (t > 8) V profile is not a shift:
- V piles up on the side facing the load, out to the load itself. At t 11.8, V in x - d in [-6, -3):

  | run | kappa | kappa 0 |
  |---|---|---|
  | Q 40, d 5 | 60 | 6 |
  | Q 20, d 5 | 40 | 3 |
  | Q 40, d 7 | 62 | 7 |

- The far side is about unchanged; the core moves little.
- The rigid-shift fit leaves 63-86 % residual.
- The V r<5 "drift" is this pile-up.

**Linear amplitude** (A 0.3, sin phi ~ phi). The same effect, larger relative to the field: the late V near the load is
about 10-17x that of kappa 0, and the total V in the window is 2-4x. Amplification of a linear field: no energy
balance.

**static_well.py** (L held fixed in time; kappa 0). Late V profile, well / flat, A 0.3:

| x - d | -5.8 | -4.8 | -3.8 | -2.8 |
|---|---|---|---|---|
| order, flat phi0 | 16 | 7.9 | 3.9 | 3.0 |
| order, phi0 = the curved free wave (static_well_curvedphi0.py) | 10.5 | 5.7 | 3.4 | 2.4 |
| continuum, same metric (static_well_continuum.py) | 1.4 | 1.75 | 1.4 | 1.2 |

- So it is not the time dependence of L.
- The flat free part phi0 is only a minor part of it.
- It sits in the order's retarded sum in the well: largest inside the load (r < 1.5).
- In a uniform L0 (no gradient) there is none.

**Curvature coupling ruled out as the explanation.** For this metric, R = -2 e^{2L} |grad L|^2 (the Laplacian of L
cancels), which is small. A xi R phi term cannot explain it.

**Open.** The mechanism in the B-rule sum over the grown order's cones where L varies, about 7-10x beyond the covariant
field near and inside the load.

## 31 Dec: F5.7a step 1, the chain statistic P(n | tau) in the static well (chain_stats.py, rho 10, 6 sprinklings)

Setup: the same candidates and marks, ordered as "well" (static L of the load) and as "flat"; no field; 25 targets per
region at t 6.5-7.5; ancestors within static-frame proper time 3. Output: diag/out/f57_diag/chainstats_rho10_summary.txt.

**tau >= 1, all regions** (the bulk of the kernel):
- <n> well / flat: 1.00-1.03;
- ancestor density per proper volume: about 1.00;
- kernel density (1/rho) sum w per proper volume: 0.95-1.00.

**tau < 1** (near-null and short pairs, where w is largest), well / flat:

| region | <n> | ancestor density | kernel density |
|---|---|---|---|
| inside the load (r < 1.5) | 1.05-1.16 | 0.84-0.99 | 0.75-0.88 |
| r 2.5-4 | 1.01-1.06 | 0.82-1.00 | 0.78-0.95 |
| r > 7 (L about -0.03) | 1.02-1.05 | 0.85-1.03 | 0.82-1.00 |

Caveat: tau is estimated along the straight segment with Pi averaged on it. For near-null pairs this misses the bending
of the true cone, so part of the tau < 1 deviation (seen also far out, where L is small) may be the estimator, not the
order.

Reading: no large shift of P(n | tau) in the bulk; a 10-25 % deficit of kernel weight near the cone in the well. Whether
that, fed back step by step through the recursive sum, makes the 7-10x amplification is not shown.

Next: the kernel response to a prescribed source on the static-well order against the continuum curved Green solution
(the source enters through q_ext with a tiny kappa, so the geometry stays the static well), static and oscillating,
inside and outside the load.
