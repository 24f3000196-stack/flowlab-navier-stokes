"""Plot helpers for FlowLab."""
from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from .solver import FlowState


def make_summary_figure(state: FlowState):
    X, Y = np.meshgrid(state.x, state.y)
    speed = np.sqrt(state.u**2 + state.v**2)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)

    c0 = axes[0].contourf(X, Y, speed, levels=24, cmap="viridis")
    axes[0].streamplot(state.x, state.y, state.u, state.v, color="white", density=1.1, linewidth=0.7)
    axes[0].set_title("Velocity magnitude and streamlines")
    fig.colorbar(c0, ax=axes[0], label="Speed")

    c1 = axes[1].contourf(X, Y, state.p, levels=24, cmap="coolwarm")
    axes[1].set_title("Scaled pressure")
    fig.colorbar(c1, ax=axes[1], label="Pressure / density")

    axes[2].plot(state.u[:, len(state.x)//2], state.y, label="u at x = L/2")
    axes[2].plot(state.v[len(state.y)//2, :], state.x, label="v at y = L/2")
    axes[2].set_title("Centreline velocity samples")
    axes[2].set_xlabel("Velocity")
    axes[2].set_ylabel("Position")
    axes[2].grid(alpha=0.25)
    axes[2].legend(fontsize=8)

    for ax in axes[:2]:
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_aspect("equal")
    return fig


def save_outputs(state: FlowState, output_dir: str | Path = "outputs") -> None:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    fig = make_summary_figure(state)
    fig.savefig(output / "flow_summary.png", dpi=180)
    plt.close(fig)

    mid = len(state.x) // 2
    np.savetxt(
        output / "centreline_u.csv",
        np.column_stack((state.y, state.u[:, mid])),
        delimiter=",",
        header="y,u_at_x_mid",
        comments="",
    )
    np.savetxt(
        output / "centreline_v.csv",
        np.column_stack((state.x, state.v[mid, :])),
        delimiter=",",
        header="x,v_at_y_mid",
        comments="",
    )
