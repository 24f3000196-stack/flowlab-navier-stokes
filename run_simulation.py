from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

from flowlab import CavityConfig, simulate
from flowlab.plotting import save_outputs


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the FlowLab lid-driven cavity model.")
    parser.add_argument("--n", type=int, default=41, help="Grid points per direction.")
    parser.add_argument("--re", type=float, default=100.0, help="Reynolds number.")
    parser.add_argument("--steps", type=int, default=1000, help="Number of time steps.")
    parser.add_argument("--pressure-iterations", type=int, default=80)
    parser.add_argument("--output", default="outputs")
    args = parser.parse_args()

    config = CavityConfig(
        n=args.n,
        reynolds=args.re,
        pressure_iterations=args.pressure_iterations,
    )
    state = simulate(config, steps=args.steps)
    save_outputs(state, args.output)
    print(f"Completed {state.steps} steps")
    print(f"Simulated time: {state.time:.6g}")
    print(f"Last time step: {state.dt_last:.6g}")
    print(f"Final divergence RMS (interior): {state.divergence_l2:.6g}")
    print(f"Outputs saved in: {Path(args.output).resolve()}")


if __name__ == "__main__":
    main()
