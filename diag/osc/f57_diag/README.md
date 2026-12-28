# F5.7 passive fall: diagnosis of the excess (28 Dec, development only, decides nothing)

Scripts are run from the repo root (python diag/osc/f57_diag/<script>); outputs in diag/out/f57_diag/.

- decomp_run.py GEO SEED: rho 6, T 12, own 0, kappa 0.01 vs 0 on the same candidates.
  - geo bits (f55_growth): 1 thins by L, 2 uses the cones and proper time of Pi = e^L.
- decomp_summary.py: one-period (3.5) V r<5 drift per geo.
- uniform_order.py L0 SEED and uniform_continuum.py: the oscillon in a uniform potential L0 (breathing frequency).
- L_order_vs_continuum.py: the inserted load's L on the grown order vs F5.radial_L.
