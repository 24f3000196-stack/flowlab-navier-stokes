# FlowLab — 2D Incompressible Flow Simulator

FlowLab is a small, readable computational-fluid-dynamics (CFD) learning project. It solves the **two-dimensional incompressible Navier–Stokes equations** in a square lid-driven cavity using a finite-difference projection method.

The top wall moves to the right while the other three walls remain stationary. The resulting recirculating flow is a classic introductory CFD problem.

> **Scope:** educational numerical experiment, not validated engineering software. Results depend on grid resolution, time step, pressure-solver convergence and boundary treatment. Do not use this code for safety-critical or design decisions.

## What it includes

- A NumPy-based velocity/pressure solver.
- Explicit momentum update and pressure-projection step.
- No-slip walls and a moving lid.
- Automatic conservative time-step estimate.
- Velocity magnitude, pressure and streamline plots.
- CSV export of the centreline velocity profile.
- Command-line runner and optional Streamlit interface.
- Small tests for boundary conditions and finite-valued output.

## Quick start

Python 3.10 or newer is recommended.

```bash
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate

pip install -r requirements.txt
python run_simulation.py --n 41 --re 100 --steps 1500
```

The run writes plots and data to `outputs/`.

To launch the interactive interface:

```bash
streamlit run app.py
```

## Model

For constant density and kinematic viscosity, the governing equations are

\[
\nabla \cdot \mathbf{u} = 0
\]

\[
\frac{\partial \mathbf{u}}{\partial t}
+(\mathbf{u}\cdot\nabla)\mathbf{u}
=-\nabla p+\nu\nabla^2\mathbf{u}
\]

Here pressure is scaled by density, so it is pressure per unit density. The Reynolds number is

\[
Re = \frac{U L}{\nu}.
\]

FlowLab uses a fractional-step idea:

1. Advance the momentum equation without the new pressure gradient to obtain a tentative velocity.
2. Solve a Poisson equation for a pressure correction.
3. Correct the tentative velocity so that its discrete divergence is reduced.
4. Reapply wall velocities.

The pressure equation is solved with Jacobi iterations. This is intentionally straightforward to read; it is not the fastest available method.

## Numerical choices and limitations

- Uniform Cartesian grid on a unit square.
- Constant density and viscosity.
- First-order forward Euler time integration.
- Central differences for diffusion and pressure gradients.
- A simple centred treatment of advection.
- Jacobi pressure iterations with Neumann pressure boundary conditions.
- A fixed pressure reference is used to remove the arbitrary pressure offset.

This implementation is a teaching baseline. In particular, the simple explicit advection/diffusion update and pressure boundary treatment can become inaccurate or unstable at higher Reynolds numbers or coarse resolutions. Always inspect convergence and grid sensitivity before interpreting a result physically.

## Suggested experiments

1. Run `Re=100` at `n=31`, `41`, and `61`; compare the centreline velocity profiles.
2. Increase pressure iterations and observe whether the divergence residual changes.
3. Compare `Re=50` and `Re=100`.
4. Change the number of time steps and check whether the flow has approached a steady state.
5. Record the maximum velocity and divergence norm for each run.

A useful next research step is to compare the centreline profiles against a published lid-driven-cavity benchmark and document the error. Do not call a result validated until that comparison has actually been performed.

## Repository layout

```text
flowlab/
├── app.py
├── run_simulation.py
├── requirements.txt
├── src/
│   └── flowlab/
│       ├── __init__.py
│       ├── solver.py
│       └── plotting.py
├── tests/
│   └── test_solver.py
├── docs/
│   ├── numerical_method.md
│   └── learning_log_template.md
├── outputs/
│   └── .gitkeep
├── .gitignore
└── LICENSE
```

## Reproducibility

Record the Python version, package versions, grid size, Reynolds number, time-step settings, pressure iteration count and number of steps whenever you share a plot. The CLI prints the final time step and divergence diagnostic.

## Honest portfolio note

Before presenting this as your own research, run the code, understand the solver, make at least one experiment of your own, and write your observations in your own words. This repository is a learning project starter, not evidence of publication or professional CFD experience.
