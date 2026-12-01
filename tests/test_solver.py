import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
from flowlab import CavityConfig, simulate


def test_output_shapes_and_finite_values():
    state = simulate(CavityConfig(n=15, reynolds=50, pressure_iterations=30), steps=5)
    assert state.u.shape == (15, 15)
    assert state.v.shape == (15, 15)
    assert state.p.shape == (15, 15)
    assert np.isfinite(state.u).all()
    assert np.isfinite(state.v).all()
    assert np.isfinite(state.p).all()


def test_velocity_wall_conditions():
    state = simulate(CavityConfig(n=15, reynolds=50, lid_speed=1.0), steps=3)
    assert np.allclose(state.u[0, :], 0.0)
    assert np.allclose(state.u[-1, 1:-1], 1.0)
    assert np.allclose(state.u[:, 0], 0.0)
    assert np.allclose(state.u[:, -1], 0.0)
    assert np.allclose(state.v[0, :], 0.0)
    assert np.allclose(state.v[-1, :], 0.0)
    assert np.allclose(state.v[:, 0], 0.0)
    assert np.allclose(state.v[:, -1], 0.0)


def test_invalid_grid_is_rejected():
    import pytest
    with pytest.raises(ValueError):
        simulate(CavityConfig(n=5), steps=1)
