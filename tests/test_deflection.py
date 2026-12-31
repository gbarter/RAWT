"""Shape of the bent and twisted blades."""
import json
import os

import numpy as np
import pytest

import rawt
from rawt.aero import RotorModel
from rawt.deflection import BentBlade

HERE = os.path.dirname(__file__)
EXAMPLES = os.path.join(HERE, "..", "examples")


def model(name="IEA-15-240-RWT", more="monopile"):
    return RotorModel(rawt.read(os.path.join(EXAMPLES, name + ".yaml"), os.path.join(EXAMPLES, more + ".yaml")), tower_shadow=False)


def test_against_beamdyn():
    with open(os.path.join(HERE, "data", "beamdyn_iea15.json")) as f:
        data = json.load(f)
    m = model()
    blade, straight = BentBlade(m), BentBlade(m, torsion=False)
    for (U, Omega, pitch, thrust, torque, tip), (_, *rigid) in zip(data["values"], data["rigid"]):
        s = blade.solve(U, Omega, pitch)
        x = np.cos(np.radians(pitch)) * s.tip[0] - np.sin(np.radians(pitch)) * s.tip[1]
        assert abs(s.thrust / 1e3 / thrust - 1) < 0.05 and abs(s.torque / 1e3 / torque - 1) < 0.05
        assert abs(x - tip) < 0.05 * tip + 0.4
        # better than without the deflection, or with bending only
        for T, Q in (rigid, [v / 1e3 for v in (lambda y: (y.thrust, y.torque))(straight.solve(U, Omega, pitch))]):
            assert abs(s.thrust / 1e3 - thrust) < 0.35 * abs(T - thrust)


def test_small_loads():
    """A very stiff blade keeps its shape and loads, and a stiff one bends in proportion to its loads, like a cantilever."""
    m = model()
    s, stiffness = m.rotor.blade.structure, m.rotor.blade.structure.section_stiffness
    s.section_stiffness = 1e6 * stiffness
    x = BentBlade(m).solve(8.0, 5.69, 0.0, tolerance=1e-9)
    y = m.model.evaluate(8.0, 5.69, 0.0)
    assert np.abs(x.tip).max() < 1e-4 and np.abs(x.twist).max() < 1e-4
    np.testing.assert_allclose((x.thrust, x.torque), (y["T"], y["Q"]), rtol=1e-5)
    s.section_stiffness = 1e5 * stiffness
    np.testing.assert_allclose(BentBlade(m).solve(8.0, 5.69, 0.0, tolerance=1e-9).tip[:2], 10 * x.tip[:2], rtol=2e-3)
    # uniform cantilever with a uniform load
    s.section_stiffness = np.repeat(np.diag([1e12, 1e12, 1e13, 1e13, 1e13, 1e13])[None], len(s.grid), axis=0)
    s.section_inertia = np.repeat(np.diag([100.0, 100, 100, 0, 0, 0])[None], len(s.grid), axis=0)
    m.rotor.blade.precurve, m.rotor.blade.precurve_tip, m.rotor.precone = 0 * m.rotor.blade.precurve, 0.0, 0.0
    b = BentBlade(m)
    L = b.length
    b._loads = lambda *a: (np.tile([100.0 * L / 60, 0.0, 0.0], (60, 1)), np.zeros((60, 3)))
    z = b.solve(8.0, 5.69, 0.0)
    np.testing.assert_allclose(z.tip[0], 100.0 * L**4 / 8 / 1e13, rtol=2e-3)
    np.testing.assert_allclose(z.root_moment, [0, 100.0 * L**2 / 2, 0], rtol=1e-6, atol=1.0)


def test_large_rotations():
    """A moment at the tip bends a uniform cantilever to a part of a circle."""
    m = model()
    b = BentBlade(m)
    L, n, EI, angle = b.length, 60, 1e9, 1.2
    b.compliance = np.repeat(np.diag([0, 0, 0, 1 / EI, 1 / EI, 1 / EI])[None], n, axis=0)
    b.points = np.stack((0 * b.edges, 0 * b.edges, m.rotor.blade.Rhub + b.edges * L), axis=1)
    end = np.zeros((n, 3))
    end[-1, 1] = EI * angle / L * 1.0
    b._loads = lambda *a: (np.zeros((n, 3)), end)
    b._model = lambda *a: m.model
    s = b.solve(8.0, 5.69, 0.0)
    np.testing.assert_allclose(s.tip[[0, 2]], [L / angle * (1 - np.cos(angle)), L / angle * np.sin(angle) - L], rtol=0.02)


def test_refused_input():
    with pytest.raises(ValueError, match="section"):
        BentBlade(model("IEA-3.4-130-RWT", "onshore"))
