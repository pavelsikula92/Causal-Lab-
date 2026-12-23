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
