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

## 31 Dec: F5.7a step 2, the kernel response and the cones of the links

### kernel_response.py: a prescribed source J enters as q_ext with kappa 1e-4

The source is static or oscillating (omega 0.8), Gaussian of width 1, at x = 0 (the load centre) or x = 5. psi =
(L - L_extra)/kappa = -(1/rho) sum w(n) J exactly; rho 8, 2 sprinklings. Continuum: box_g psi = J, same metric.
Output: kresp_summary.txt.

- **Flat order:** order / continuum = 1.00 +- 0.05 everywhere, static and oscillating. The flat calibration of w(n)
  transports the Green function correctly.
- **Static well:** the response is wrong where the signal crosses the well. Source at x = 5, late (t 8-10):

  | x | -2.75 | -1.75 | -0.75 | +0.25 |
  |---|---|---|---|---|
  | order / continuum | 7.6x | 4.6x | 2.4x | 1.5x |

  - The order's front through the well arrives about 1 time unit early, close to the timing of a b = 0 continuum
    (speed Pi), not the metric's Pi^2.
  - After the front its amplitude exceeds both.
  - Source at the load centre: the core is fine (0.9-1.1); the edges are 1.3-1.6x.

### link_cones.py: the links of the well order against the metric's cone (d / (Pi_mid^2 dt), rho 8)

- The links are long: dt mean 2.3, median 2.0 (tau_cut 2.6).
- 68 % of the links find their midpoint bin (0.25 x 0.5 x 0.5) empty, and the growth rule then reads the cone at the
  PARENT (Pi_u^2).
- Those links lie outside the metric's cone:
  - midpoint in the well: 41 %, by up to 16 %;
  - outside: 31 %, by up to 10 %.
- Links with a filled bin: 4-9 %, by at most 4 %.
- The fallback is directional: links into the well (parent outside) get too wide a cone.

### geo bit 4 (diagnosis only): the cone from both ends, Pi^2 = exp(L(u) + L(v)), for a prescribed static L

- Outside the well: no violations beyond 3 %. Inside: still 22-26 %, up to 15 %, because the midpoint is deeper than the
  ends.
- Kernel response at x -0.75 / +0.25: 2.35x / 1.52x -> 1.33x / 0.90x. The front through the well is still early (3-7x
  at x < -1.75).
- Linear packet near the load (well / flat): 16 / 7.9 / 3.9 -> 8.1 / 2.7 / 1.6; continuum 1.4 / 1.75 / 1.4. Total
  2.07 -> 1.72 (continuum 1.12).
- The far side becomes 1.4-1.5 (continuum 0.6).

### Reading

- The amplification is mainly in the construction of the order's cones in a spatial gradient: the Pi lookup for
  macroscopically long links, with the parent fallback for empty bins. It is not in w(n): the flat transport is exact
  and P(n | tau) is unchanged in the bulk.
- A better, symmetric lookup removes much of it but not all. What remains is the cone of links that cross the well.
- The fallback fraction should fall with rho (more filled bins).
- This is the B3a cone rule (frozen design of B3 / F5.2d). Any change is the author's.

## 31 Dec: F5.7a step 3, the density scaling of the frozen B3a rule (geo 3), PC

Output: diag/out/f57_diag/b3a_rho_scan_summary_20261231.txt. 3 sprinklings per rho; the rho 2 row is the smoke run.
Bins: 0.25 / 0.5 / 0.5, as in all F5.5 / F5.7 runs; frozen F5.2d had dy 2 for the 1D kink.

| rho | parent-read | well links > 1 / > 1.05 | kernel well/cont x -1.75 / -0.75 / +0.25 | flat/cont | packet near load, per seed (median) |
|---|---|---|---|---|---|
| 6 | 0.74 | 0.28 / 0.09 | 4.07 / 1.92 / 1.44 | 0.98-1.05 | 6.4 7.7 5.8 (6.4) |
| 8 | 0.68 | 0.30 / 0.09 | 4.17 / 2.25 / 1.51 | 1.05-1.06 | 6.2 5.6 8.8 (6.2) |
| 15 | 0.48 | 0.30 / 0.08 | 3.43 / 1.97 / 1.38 | 1.01-1.04 | 6.6 12.8 6.4 (6.6) |
| 30 | 0.22 | 0.27 / 0.05 | 2.74 / 1.59 / 1.24 | 1.01-1.03 | 5.2 4.0 4.8 (4.8) |

The continuum ratio for the packet near the load is 1.46.

Correction of the 17:15 preliminary note: "the packet amplification grows with rho" came from one seed at rho 15 (12.8).
The medians are flat at about 6.3 for rho 6-15 and fall to 4.8 at rho 30.

Reading:
- The flat transport is exact at every rho.
- In the well, the kernel excess falls from rho 15 to 30. At x +0.25 it goes 0.38 -> 0.24 and at x -0.75 0.97 -> 0.59,
  about rho^-0.6 to -0.7 there; from rho 8 it is about rho^-0.5.
- The packet excess over the continuum falls only at the last point.
- Consistent with a slow convergence beginning at rho 15-30. At rho 30 the error is still a factor 1.2-2.7 (kernel)
  and about 3 (packet).
- Not shown: whether it goes to 1. Expectation, unverified: the cone error of a link grows with its length, about
  tau_cut ~ rho^-1/3.

## 1 Jan 2027: rho 60, kernel only (3 sprinklings)

Output: diag/out/f57_diag/b3a_rho_scan_summary_20270101.txt.
- Links: dt mean 1.86; parent-read 0.03; well links > 1: 0.25, > 1.05: 0.01.
- Kernel well/cont at x -1.75 / -0.75 / +0.25: 1.47 / 1.31 / 1.16. Flat/cont 1.01-1.05.

Excess over 1, rho 15 -> 30 -> 60:

| x | excess | exponent (15-60) | exponent (30-60) |
|---|---|---|---|
| -1.75 | 2.43 -> 1.74 -> 0.47 | -1.2 | -1.9 |
| -0.75 | 0.97 -> 0.59 -> 0.31 | -0.8 | -0.9 |
| +0.25 | 0.38 -> 0.24 -> 0.16 | -0.6 | -0.6 |

Reading:
- B3a converges to the continuum Green transport in the well. The parent fallback almost vanishes at rho 60; the
  remaining error is that of the binned midpoint cone of long links.
- Convergence is slow. By these power laws, 5 % needs rho about 400-550.
- The packet (recursive field) was measured only up to rho 30 (median 4.8x near the load, against the continuum 1.46).
- Per the author's rule the amplification converges, so the cone-construction test is not forced by
  non-convergence. It would be a question of accuracy at practical densities. Author's decision.

## 1 Jan 2027: cone-construction test, variant S (geo 11), the author's option 2; B3a (geo 3) is the control

f55_growth gained _links (the link search, factored out).
- geo 3 is bit-identical to before: checked on geo 3 / 1 / 7, own 0 / 1.
- Variant S on a flat order equals B3a: checked.
- Variant S: after the B3a links, Lbar = the mean L of v's provisional parents; the cone of (u, v) is redone with
  Pi^2 = exp(L(u) + Lbar), and between realised events with exp(L(k) + L(m)); two passes, no bins.

rho 8, 2 sprinklings, kernel only (b3a_rho_scan --geo 11), against B3a:

| | well links > 1 / > 1.05 | kernel well/cont, x -1.75 / -0.75 / +0.25 |
|---|---|---|
| variant S | 0.40 / 0.11 | 4.96 / 2.25 / 1.53 |
| B3a | 0.30 / 0.09 | 4.17 / 2.25 / 1.51 |

Flat/cont 1.03-1.07.

Reading: **variant S does not help; it is slightly worse.**
- The parents of v are spread over its whole past shell (the links are long), so their mean L is an average over a
  wide region, not the potential at v.
- The exact-endpoint diagnostic (geo 7, L_extra at both ends) did help (1.33 / 0.90 at x -0.75 / +0.25), so a better
  estimate of the potential at v is needed.
- Even exact ends leave the error of long links that cross the well: the ends do not know the middle.
