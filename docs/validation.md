# Verification and validation

The order the checks were done in matters as much as the results. Each stage was
run against a problem whose answer was already known before the next stage was
built on top of it.

## 1. Laplace on an annulus

The diffusion operator alone, on a curved structured mesh, against the
analytical solution of Laplace's equation in an annulus. This isolates the
gradient reconstruction and face-flux assembly from everything else.

| N | h | L2 error | Max error | Observed order | Relative flux imbalance |
|---|---|---|---|---|---|
| 25 | 0.360 | 1.518e-03 | 5.934e-03 | - | 5.1e-11 |
| 50 | 0.180 | 3.844e-04 | 1.615e-03 | 1.982 | 2.9e-10 |
| 100 | 0.090 | 9.642e-05 | 4.213e-04 | 1.995 | 1.3e-09 |
| 200 | 0.045 | 2.412e-05 | 1.076e-04 | 1.999 | 5.6e-09 |

Second order, as a cell-centred finite-volume scheme on this mesh should be.
The flux imbalance column is the discrete conservation check: what enters at the
inner radius leaves at the outer one to within round-off.

Source: `src/verification/laplace_annulus_verification.cpp`.
Data: `data/annulus_convergence.csv`, `data/annulus_profile.csv`.

## 2. Convection-diffusion

Adds convection, and compares two schemes on the same problem so the difference
is attributable to the scheme rather than the mesh.

| Scheme | N | Cell Pe | L2 error | Observed order |
|---|---|---|---|---|
| Central | 10 | 1.000 | 3.924e-02 | - |
| Central | 20 | 0.500 | 9.654e-03 | 2.023 |
| Central | 40 | 0.250 | 2.404e-03 | 2.006 |
| Central | 80 | 0.125 | 6.003e-04 | 2.001 |
| Central | 160 | 0.0625 | 1.500e-04 | 2.000 |
| Upwind | 10 | 1.000 | 5.159e-02 | - |
| Upwind | 20 | 0.500 | 3.113e-02 | 0.729 |
| Upwind | 40 | 0.250 | 1.740e-02 | 0.840 |
| Upwind | 80 | 0.125 | 9.244e-03 | 0.912 |
| Upwind | 160 | 0.0625 | 4.773e-03 | 0.954 |

Central differencing converges at second order and first-order upwind at first,
which is the expected result and the reason the final aerofoil solver uses a
limited second-order scheme rather than plain upwinding.

Source: `src/verification/convection_diffusion_verification.cpp`.
Data: `data/convection_diffusion_convergence.csv`.

## 3. Lid-driven cavity at Re = 100

The first case with pressure-velocity coupling in it, and the first with a
published benchmark to fail against. Centreline u and v profiles were compared
with Ghia, Ghia and Shin (1982) on a 100 × 100 mesh, with the same code run at
50 × 50 to confirm the answer was mesh-converged rather than coincidental.

Source: `src/cavity/lid_driven_cavity_final.cpp` (set `Nx = Ny = 50` for the
coarse run). Data: `data/cavity_solution.csv`.

## 4. The mesh that was rebuilt

The first O-grid around the aerofoil converged and produced a plausible-looking
answer. Measuring it before solving on it showed a peak cell aspect ratio of
539. The generator was rewritten and the rebuilt mesh peaks at 5.

This is the reason the mesh generators report aspect ratio and
non-orthogonality before anything is solved: a mesh can be valid, converge, and
still be quietly degrading the solution.

Source: `src/mesh/generate_highRe_mesh.cpp`.
Data: `data/highRe_wall_spacing.csv`.

## 5. Symmetry at zero incidence

A symmetric section at zero angle of attack must produce exactly zero lift, so
whatever lift the solver reports is pure numerical and modelling error with no
physics concealing it. The turbulent solver returns Cl = 2.3e-07.

Source: `src/solver/naca_sst_alpha0.cpp`.
Data: `data/naca_sst_wall_alpha0.csv`.

## 6. NACA 0012 at 10°, Re = 6×10⁶

The case of interest, against the NASA Turbulence Modeling Resource. The
solution is wall-resolved at a mean y⁺ of 1.07 with no wall functions anywhere.

| Quantity | This solver | NASA three-code SST mean | Difference |
|---|---|---|---|
| Cl | 1.119 | 1.079 | 3.6 % |

Source: `src/solver/naca_sst_second_order.cpp`.
Data: `data/naca_sst_second_order_wall.csv`, with the first-order result in
`data/naca_sst_wall.csv` for comparison.

## References

- U. Ghia, K. N. Ghia and C. T. Shin, "High-Re solutions for incompressible flow
  using the Navier-Stokes equations and a multigrid method", Journal of
  Computational Physics 48(3), 1982, pp. 387-411.
- NASA Langley Turbulence Modeling Resource, 2D NACA 0012 airfoil validation
  case. https://tmbwg.github.io/turbmodels/naca0012_val_sst.html
- F. R. Menter, "Two-equation eddy-viscosity turbulence models for engineering
  applications", AIAA Journal 32(8), 1994, pp. 1598-1605.
