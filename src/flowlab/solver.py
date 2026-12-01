"""Readable finite-difference solver for the 2-D lid-driven cavity.

The implementation is intentionally educational. It uses a projection-style
update and should not be treated as a validated CFD package.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class CavityConfig:
    n: int = 41
    reynolds: float = 100.0
    lid_speed: float = 1.0
    length: float = 1.0
    cfl: float = 0.20
    pressure_iterations: int = 80
    pressure_tolerance: float = 1e-5
    max_dt: float = 2.5e-4

    def validate(self) -> None:
        if self.n < 11:
            raise ValueError("Use at least 11 grid points per direction.")
        if self.reynolds <= 0 or self.lid_speed <= 0 or self.length <= 0:
            raise ValueError("Reynolds number, lid speed and length must be positive.")
        if self.pressure_iterations < 1:
            raise ValueError("pressure_iterations must be positive.")
        if self.cfl <= 0 or self.max_dt <= 0:
            raise ValueError("cfl and max_dt must be positive.")


@dataclass
class FlowState:
    x: np.ndarray
    y: np.ndarray
    u: np.ndarray
    v: np.ndarray
    p: np.ndarray
    time: float
    steps: int
    dt_last: float
    divergence_l2: float
    reynolds: float


def _apply_velocity_boundaries(u: np.ndarray, v: np.ndarray, lid_speed: float) -> None:
    # Array rows are y and columns are x. The top wall moves in +x;
    # the bottom and both vertical walls are stationary.
    u[0, :] = 0.0
    u[-1, :] = lid_speed
    u[:, 0] = 0.0
    u[:, -1] = 0.0
    v[0, :] = 0.0
    v[-1, :] = 0.0
    v[:, 0] = 0.0
    v[:, -1] = 0.0


def _pressure_poisson(
    p: np.ndarray,
    rhs: np.ndarray,
    dx: float,
    dy: float,
    iterations: int,
    tolerance: float,
) -> np.ndarray:
    """Solve Laplacian(p)=rhs with zero-normal-gradient pressure boundaries."""
    p = p.copy()
    dx2, dy2 = dx * dx, dy * dy
    denom = 2.0 * (dx2 + dy2)

    for _ in range(iterations):
        old = p.copy()
        p[1:-1, 1:-1] = (
            (old[1:-1, 2:] + old[1:-1, :-2]) * dy2
            + (old[2:, 1:-1] + old[:-2, 1:-1]) * dx2
            - rhs[1:-1, 1:-1] * dx2 * dy2
        ) / denom

        # Neumann boundaries: copy the adjacent interior pressure.
        p[:, 0] = p[:, 1]
        p[:, -1] = p[:, -2]
        p[0, :] = p[1, :]
        p[-1, :] = p[-2, :]
        # Fix the arbitrary pressure constant (gauge).
        p -= p[-1, -1]

        change = np.max(np.abs(p - old))
        if change < tolerance:
            break
    return p


def _divergence(u: np.ndarray, v: np.ndarray, dx: float, dy: float) -> np.ndarray:
    dudx = (u[1:-1, 2:] - u[1:-1, :-2]) / (2.0 * dx)
    dvdy = (v[2:, 1:-1] - v[:-2, 1:-1]) / (2.0 * dy)
    return dudx + dvdy


def simulate(config: CavityConfig, steps: int = 1000) -> FlowState:
    """Run the cavity simulation for a requested number of explicit steps."""
    config.validate()
    if steps < 1:
        raise ValueError("steps must be at least 1.")

    n = config.n
    dx = dy = config.length / (n - 1)
    nu = config.lid_speed * config.length / config.reynolds

    x = np.linspace(0.0, config.length, n)
    y = np.linspace(0.0, config.length, n)
    u = np.zeros((n, n), dtype=float)
    v = np.zeros((n, n), dtype=float)
    p = np.zeros((n, n), dtype=float)
    _apply_velocity_boundaries(u, v, config.lid_speed)

    time = 0.0
    dt = min(config.max_dt, config.cfl * min(dx, dy) ** 2 / max(nu, 1e-15))

    for _ in range(steps):
        un = u.copy()
        vn = v.copy()

        # Conservative explicit time-step estimate from advection and diffusion.
        speed = max(float(np.max(np.abs(un))), float(np.max(np.abs(vn))), config.lid_speed)
        dt_adv = config.cfl * min(dx, dy) / speed
        dt_diff = 0.20 * min(dx, dy) ** 2 / nu
        dt = min(config.max_dt, dt_adv, dt_diff)

        du_dx = (un[1:-1, 2:] - un[1:-1, :-2]) / (2.0 * dx)
        du_dy = (un[2:, 1:-1] - un[:-2, 1:-1]) / (2.0 * dy)
        dv_dx = (vn[1:-1, 2:] - vn[1:-1, :-2]) / (2.0 * dx)
        dv_dy = (vn[2:, 1:-1] - vn[:-2, 1:-1]) / (2.0 * dy)

        lap_u = (
            (un[1:-1, 2:] - 2.0 * un[1:-1, 1:-1] + un[1:-1, :-2]) / dx**2
            + (un[2:, 1:-1] - 2.0 * un[1:-1, 1:-1] + un[:-2, 1:-1]) / dy**2
        )
        lap_v = (
            (vn[1:-1, 2:] - 2.0 * vn[1:-1, 1:-1] + vn[1:-1, :-2]) / dx**2
            + (vn[2:, 1:-1] - 2.0 * vn[1:-1, 1:-1] + vn[:-2, 1:-1]) / dy**2
        )

        # Tentative velocity: momentum update without the new pressure.
        u_star = un.copy()
        v_star = vn.copy()
        u_star[1:-1, 1:-1] = un[1:-1, 1:-1] + dt * (
            -un[1:-1, 1:-1] * du_dx
            -vn[1:-1, 1:-1] * du_dy
            +nu * lap_u
        )
        v_star[1:-1, 1:-1] = vn[1:-1, 1:-1] + dt * (
            -un[1:-1, 1:-1] * dv_dx
            -vn[1:-1, 1:-1] * dv_dy
            +nu * lap_v
        )
        _apply_velocity_boundaries(u_star, v_star, config.lid_speed)

        # Pressure correction from tentative-velocity divergence.
        div_star = _divergence(u_star, v_star, dx, dy)
        rhs = np.zeros_like(p)
        rhs[1:-1, 1:-1] = div_star / dt
        p = _pressure_poisson(
            p, rhs, dx, dy, config.pressure_iterations, config.pressure_tolerance
        )

        # Correct velocity with pressure gradient.
        u = u_star.copy()
        v = v_star.copy()
        u[1:-1, 1:-1] -= dt * (p[1:-1, 2:] - p[1:-1, :-2]) / (2.0 * dx)
        v[1:-1, 1:-1] -= dt * (p[2:, 1:-1] - p[:-2, 1:-1]) / (2.0 * dy)
        _apply_velocity_boundaries(u, v, config.lid_speed)
        time += dt

    div = _divergence(u, v, dx, dy)
    divergence_l2 = float(np.sqrt(np.mean(div**2)))
    return FlowState(
        x=x, y=y, u=u, v=v, p=p, time=time, steps=steps,
        dt_last=float(dt), divergence_l2=divergence_l2,
        reynolds=config.reynolds,
    )
