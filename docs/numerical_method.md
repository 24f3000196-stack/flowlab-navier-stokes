# Numerical method: a guided overview

## 1. Physical problem

A square cavity contains a Newtonian, incompressible fluid. The upper wall moves at speed `U`; the other walls are stationary. The no-slip condition sets fluid velocity equal to wall velocity.

## 2. Dimensionless control parameter

The Reynolds number compares inertial and viscous effects:

\[
Re = \frac{UL}{\nu}.
\]

For fixed `U` and `L`, increasing `Re` means decreasing kinematic viscosity `nu`.

## 3. Projection idea

The incompressible momentum equation couples velocity and pressure. The code first computes a tentative velocity `u_star, v_star` without the new pressure field. It then solves

\[
\nabla^2 p = \frac{1}{\Delta t}\nabla\cdot\mathbf{u}^{*}
\]

and corrects velocity:

\[
\mathbf{u}^{n+1}=\mathbf{u}^{*}-\Delta t\nabla p.
\]

The pressure correction aims to make the updated velocity divergence-free.

## 4. Finite differences

On a uniform grid, central differences approximate first derivatives, for example

\[
\left.\frac{\partial u}{\partial x}\right|_{i,j}
\approx \frac{u_{i,j+1}-u_{i,j-1}}{2\Delta x}.
\]

The Laplacian is approximated by the sum of second derivatives in x and y. The implementation uses explicit forward Euler time stepping, so the time step must remain small enough for stability.

## 5. Diagnostics

The solver reports the root-mean-square interior divergence:

\[
D_{\mathrm{RMS}}=
\sqrt{\frac{1}{N}\sum_{i,j}(\nabla\cdot\mathbf{u})_{i,j}^{2}}.
\]

A small value is useful, but it alone does not prove that the solution is accurate. Grid convergence, time-step sensitivity and comparison with a trusted benchmark are also needed.

## 6. Questions to investigate

- Does the centreline velocity profile change as the grid is refined?
- Does a smaller time step change the final flow?
- How many pressure iterations are needed before the divergence diagnostic stops improving?
- At what Reynolds number does this simple explicit method become impractical?
- What changes when a more accurate advection scheme is used?

## 7. Important implementation caveat

This project uses a compact educational pressure-projection implementation. Its discrete pressure boundary conditions and velocity correction are simplified. A rigorous CFD study should use a carefully derived staggered-grid or finite-element formulation, verify discrete mass conservation, and compare against established benchmark data.
