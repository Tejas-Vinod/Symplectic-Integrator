# Symplectic Integrators for GEO Orbit Propagation

This project compares Symplectic Euler and Velocity-Verlet for GEO orbit
simulations, with and without Earth's J2 perturbation. It was prepared for
AOE 6314 - Advanced Dynamics  and investigates trajectory accuracy, computational
cost, and covariance propagation. An accompanying presentation can be found at: [Video Link](https://virginiatech-my.sharepoint.com/:v:/g/personal/tejasv22_vt_edu/IQBIVHJMW9QXQrFesCHkbHoNAapldmHq5K25JisV7c9MEKM?nav=eyJyZWZlcnJhbEluZm8iOnsicmVmZXJyYWxBcHAiOiJTdHJlYW1XZWJBcHAiLCJyZWZlcnJhbFZpZXciOiJTaGFyZURpYWxvZy1MaW5rIiwicmVmZXJyYWxBcHBQbGF0Zm9ybSI6IldlYiIsInJlZmVycmFsTW9kZSI6InZpZXcifX0%3D&e=T7gXrd)

## Requirements

- MATLAB R2026a; no external toolboxes or downloaded data are required.
- Run commands from the project root. Figures are written to `outputs/figures/`.

## Model and initial conditions

All quantities use km and seconds. The initial orbit is a circular, equatorial
GEO orbit:

- Earth gravitational parameter: $\mu_E=3.986004418\times10^5\ \mathrm{km^3/s^2}$
- Initial position: $\mathbf r_0=[42164,0,0]^T\ \mathrm{km}$
- Initial velocity: $\mathbf v_0=[0,\sqrt{\mu_E/42164},0]^T\ \mathrm{km/s}$
- Duration: 31 orbital periods, with $T=2\pi\sqrt{42164^3/\mu_E}$

The J2 simulation additionally uses $R_E=6378.1363\ \mathrm{km}$ and
$J_2=1.08262668\times10^{-3}$. The two-body simulation does not include J2.

## Numerical settings

Both simulations compare Symplectic Euler and Velocity-Verlet. The two-body
baseline timestep is $T/100$; its convergence runs use $T/N$ for
$N=50,100,200,400,800$. The J2 baseline timestep is $T/1000$; its
convergence runs use $T/N$ for $N=250,500,1000,2000,4000$.

For the J2 comparison, `ode45` uses `RelTol = 1e-9` and `AbsTol = 1e-12`.
It is an adaptive reference solver, sampled at the fixed-step methods' output
times. Covariance propagation starts with
$$
P_0=\operatorname{diag}(1,1,1,10^{-6},10^{-6},10^{-6}),
$$
corresponding to position standard deviations of 1 km and velocity standard
deviations of $0.001\ \mathrm{km/s}$, with no initial cross-covariances.

## Reproduce the figures

From the MATLAB Command Window, run:

```matlab
run('main.m')            % Two-body baseline and figures
run('main_perturbed.m')  % J2 simulation and figures
```

For example, the covariance determinant figures are
`outputs/figures/unperturbed_covariance_determinants.pdf` and
`outputs/figures/j2_covariance_determinants.pdf`. The scripts also print
trajectory errors, convergence results, and covariance determinant diagnostics.
