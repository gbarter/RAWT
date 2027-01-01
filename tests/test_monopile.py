"""Waves, soil, and the response of a turbine on a monopile."""
import json
import os

import numpy as np
import openmdao.api as om
import pytest

import rawt
from rawt import sea
from rawt.aero import RotorModel
from rawt.fixed import Monopile, Onshore
from rawt.omdao import TurbineResponse, TowerStress, TubeMass
from rawt.response import trapezoid
from rawt.soil import pile_springs
from rawt.turbine import Case, Waves

EXAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")
OUTPUTS = ("moment_mean", "moment_std", "moment_del", "moment_max", "motion_std", "acceleration_max", "frequency", "axial_mean", "speed_max")


def turbine(cases=None, **site):
    t = rawt.read(os.path.join(EXAMPLES, "IEA-15-240-RWT.yaml"), os.path.join(EXAMPLES, "monopile.yaml"))
    for k, v in site.items():
        setattr(t.site, k, v)
    if cases is not None:
        t.cases = [t.cases[i] for i in cases]
    return t


# waves


def test_wave_theory():
    w = np.array([0.02, 0.5, 1.0, 4.0])
    k = sea.wave_number(w, 30.0)
    np.testing.assert_allclose(9.80665 * k * np.tanh(30 * k), w**2, rtol=1e-12)
    np.testing.assert_allclose(sea.velocity(w, k, [0.0, -30.0], 30.0), np.stack((w / np.tanh(30 * k), w / np.sinh(30 * k)), axis=1), rtol=1e-10)
    f = np.linspace(0.01, 3, 30000)
    for wave in (Waves(4.5, 9.45), Waves(9.0, 13.5, spectrum="PM"), Waves(9.0, 11.0, gamma=3.3)):
        assert abs(4 * np.sqrt(np.trapezoid(sea.spectrum(f, wave), f)) / wave.height - 1) < 0.01
    with pytest.raises(ValueError, match="spectrum"):
        sea.spectrum(f, Waves(1.0, 5.0, spectrum="other"))


def test_diffraction():
    x = np.array([1e-6, 0.01, 0.3, 1.0, 3.0])
    c, d = sea.diffraction(x, derivative=True)
    np.testing.assert_allclose(c[:2], 2, atol=1e-3)
    assert abs(c[-1]) < 0.4  # short waves hardly push
    np.testing.assert_allclose(d[1:], (sea.diffraction(x[1:] + 1e-6) - sea.diffraction(x[1:] - 1e-6)) / 2e-6, atol=1e-8)


def test_linear_drag():
    C = np.array([[2, 1, 0.5], [1, 1, 0], [1, 1.0004, 0], [3, 1e-4, 0], [1, 1, 0.99], [0.2, 5, -0.3], [1, 1, 1e-4], [1, 1.002, 0]])
    b, J = sea.drag_damping(C, derivative=True)
    a = 2 * np.pi * (np.arange(20000) + 0.5) / 20000
    for c, y in zip(C, b):
        # polar coordinates of the normal distribution: the size has a Rayleigh distribution
        u = np.linalg.cholesky([[c[0], c[2]], [c[2], c[1]]]) @ [np.cos(a), np.sin(a)] * np.sqrt(np.pi / 2)
        n = np.hypot(*u)
        np.testing.assert_allclose(y, [np.mean(n + u[0] ** 2 / n), np.mean(n + u[1] ** 2 / n), np.mean(u[0] * u[1] / n)], atol=1e-4)
    for i in range(3):
        d = 1e-6 * np.eye(3)[i]
        np.testing.assert_allclose(J[:, :, i], (sea.drag_damping(C + d) - sea.drag_damping(C - d)) / 2e-6, atol=1e-5)
    np.testing.assert_allclose(sea.drag_damping(np.array([[4.0, 0, 0], [0, 0, 0]])), [[2 * np.sqrt(8 / np.pi), np.sqrt(8 / np.pi), 0], [0, 0, 0]], atol=1e-6)


# soil


def test_soil_springs():
    z = np.array([40.0, 25.0, 18.0, 5.0, 0.0])
    for name, n in (("uniform", 0), ("parabolic", 0.5), ("linear", 1)):
        k, k_z, k_phi = pile_springs(8.0, z, 5e7, 0.4, name)
        total = np.sum(0.5 * k.sum(axis=1) * -np.diff(z))
        assert abs(total / (2 * 2 * 5e7 * 1.4 * 8.0**-n * 40 ** (n + 1) / (n + 1)) - 1) < 1e-12
    assert abs(k_phi / (16 * 5e7 * 4**3 / 3) - 1) < 1e-12
    with pytest.raises(ValueError, match="profile"):
        pile_springs(8.0, z, 5e7, 0.4, "other")


def test_soft_and_stiff_soil():
    """Very stiff soil holds the pile like a clamp at the sea floor, up to what bends within the first element in the soil."""
    f = lambda G, n: Monopile(turbine([1], soil_shear_modulus=G), n_elements=n, n_azimuth=6, frequencies=[0.01, 0.02]).run()["frequency"][0, 0]
    clamped, rigid, stiff, soft = f(None, 20), f(1e13, 20), f(1.4e8, 20), f(2e7, 20)
    assert abs(rigid / clamped - 1) < 0.02
    assert clamped > stiff > soft
    assert abs(f(1.4e8, 60) / stiff - 1) < 0.002  # the elements are short enough for soil


# response


@pytest.fixture(scope="module")
def monopile():
    t = turbine([2], soil_profile="parabolic", soil_damping=0.02)
    return Monopile(t, damping=[(0.3, 0.01), (0.6, 0.03)], n_elements=8, n_azimuth=12)


def test_waves_only():
    """Without wind the overturning moment at the clamped foot is close to that of a rigid pile, as long as resonance is weak."""
    t = turbine([3], soil_shear_modulus=None)
    t.cases[0].wind_speed, t.cases[0].turbulence, t.cases[0].waves = 0.1, 0.0, [Waves(4.0, 20.0)]
    t.monopile.Cd[:] = 0.0
    a = Monopile(t, n_elements=20, damping=0.05)
    r = a.run()
    f = a.f
    w, z = 2 * np.pi * f, np.linspace(-30, 0, 400)
    k = sea.wave_number(w, 30.0)
    x = 1025 * np.pi * 25 * w[:, None] * sea.velocity(w, k, z, 30.0) * sea.diffraction(k * 5)[:, None]
    M = np.trapezoid(x * (z + 30), z, axis=1)
    # the static part of the response: the first mode makes the loads larger by 1 / (1 - (f / f1)^2) in part
    low = f < 0.055
    np.testing.assert_allclose(np.sqrt(a.responses[0].bending_spectrum[: len(f), 0][low]), np.abs(M[low]) * np.sqrt(sea.spectrum(f[low], t.cases[0].waves[0])),
                               rtol=0.12, atol=1e4)


def test_drag_against_simulation():
    """The variance of a mass on a spring with quadratic relative drag in random waves."""
    rng = np.random.default_rng(0)
    f = np.arange(1, 400) * 1e-3
    S = sea.spectrum(f, Waves(3.0, 9.0))
    w, K, m, c = 2 * np.pi * f, 0.9, 1.0, 0.35
    b = 0.0
    for _ in range(100):
        H = b / (K - m * w**2 + 1j * w * b)  # displacement per velocity of the water, which is w times the elevation here
        v = np.sum(np.abs(w * (1 - 1j * w * H)) ** 2 * S) * 1e-3
        b = c * sea.drag_damping([[v, 0, 0]])[0, 0]
    linear = np.sqrt(np.sum(np.abs(w * H) ** 2 * S) * 1e-3)
    dt, n = 0.05, 100000
    stds = []
    for _ in range(3):
        spectrum = np.zeros(n // 2 + 1, complex)
        g = np.fft.rfftfreq(n, dt)
        a = np.sqrt(2 * np.interp(g, f, S, 0, 0) * g[1])
        spectrum[:] = a * np.exp(2j * np.pi * rng.random(len(g))) * 2 * np.pi * g * n / 2
        u = np.fft.irfft(spectrum, n)
        x = y = 0.0
        out = np.empty(n)
        for i, ui in enumerate(u.tolist()):
            r = ui - y
            y += dt * (c * abs(r) * r - K * x) / m
            x += dt * y
            out[i] = x
        stds.append(out[n // 10:].std())
    assert abs(linear / np.mean(stds) - 1) < 0.1


def test_drag_is_consistent(monopile):
    monopile.run()
    r = monopile.responses[0]
    m = r.moments_of(r.water()[0])[0][0].reshape(3, -1)
    np.testing.assert_allclose((r.COVARIANCE @ m).T, r.velocity_covariance, rtol=1e-7, atol=1e-9 * m.max())
    assert r.drag_iterations < 20


@pytest.mark.parametrize("name", ["diameter", "thickness", "pile_diameter", "pile_thickness", "nacelle"])
def test_derivatives(monopile, name):
    a = monopile
    J = a.derivatives(OUTPUTS)
    x = a.design
    d = np.random.default_rng(1).normal(size=x[name].shape) * x[name]
    h = 2e-4 if name != "nacelle" else 1e-3

    def at(s):
        a.set(**{name: x[name] + s * h * d})
        return a.run()

    try:
        r = [at(s) for s in (-2, -1, 1, 2)]
    finally:
        a.set(**x)
    for o in OUTPUTS:
        fd = (8 * (r[2][o] - r[1][o]) - (r[3][o] - r[0][o])) / (12 * h)
        np.testing.assert_allclose(J[o, name] @ d, fd, rtol=2e-4, atol=1e-4 * np.abs(fd).max(), err_msg=o)


def test_damping_by_frequency():
    t = turbine([1], soil_shear_modulus=None)
    a, b, c = [Monopile(t, damping=x, n_elements=6, n_azimuth=6) for x in (0.01, [(0.1, 0.01), (1.0, 0.01)], [(0.3, 0.01), (0.31, 0.04)])]
    x, y, z = a.run(), b.run(), c.run()
    np.testing.assert_allclose(x["moment_del"], y["moment_del"], rtol=1e-12)
    assert np.all(z["moment_del"][0, 0] < x["moment_del"][0, 0])
    # below 0.3 Hz only the linearized drag of the water changes a little
    slow = a.responses[0].f <= 0.3
    p, q = a.responses[0].bending_spectrum[slow], c.responses[0].bending_spectrum[slow]
    assert np.all(np.abs(p - q) < 1e-3 * p.max(axis=0))


def test_components():
    t = turbine([3], soil_shear_modulus=None)
    p = om.Problem(reports=False)
    r = TurbineResponse(turbine=t, outputs=("moment_del", "moment_max"), settings=dict(n_elements=6, n_azimuth=6))
    p.model.add_subsystem("response", r, promotes=["*"])
    p.model.add_subsystem("pile", TubeMass(turbine=t, part="monopile"), promotes=["*"])
    p.model.add_subsystem("stress", TowerStress(tower=Monopile(t, n_elements=6, n_azimuth=6).tower, probability=[1.0]), promotes=["*"])
    for k, m in (("", t.tower), ("pile_", t.monopile)):
        p.model.set_input_defaults(k + "diameter", m.outer, units="m")
        p.model.set_input_defaults(k + "thickness", m.t, units="m")
    p.setup()
    p.run_model()
    assert abs(p["pile_mass"][0] / t.monopile.mass() - 1) < 1e-12
    of = ["pile_mass", "stress_max", "stress_range"]
    J = p.compute_totals(of=of, wrt=["pile_thickness"])
    x, values = p["pile_thickness"].copy(), []
    d = np.random.default_rng(2).normal(size=x.shape) * x
    for s in (-1, 1):
        p["pile_thickness"] = x + s * 1e-4 * d
        p.run_model()
        values.append({o: p[o].copy().ravel() for o in of})
    for o in of:
        fd = (values[1][o] - values[0][o]) / 2e-4
        np.testing.assert_allclose(J[o, "pile_thickness"] @ d, fd, rtol=1e-3, atol=1e-3 * np.abs(fd).max())


@pytest.mark.parametrize("model, std, damage", [("waves", 0.10, 0.10), ("rigid", 0.17, 0.15), ("full", 0.20, 0.19)])
def test_against_openfast(model, std, damage):
    """The differences are explained in docs/validation.md; side-side at 8 to 11 m/s has its own limit."""
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_iea15_monopile.json")) as f:
        data = json.load(f)
    speeds = list(data[model])
    t = turbine(soil_shear_modulus=None, gravity=9.81)
    t.control.speed_filter, t.control.speed_damping = 1.008, 0.7  # as in the reference
    wind = model != "waves"
    t.cases = [Case(float(U) if wind else 0.1, turbulence="B" if wind else 0.0, status="operating" if wind else "parked",
                    waves=[Waves(data["sea"][U]["height"], data["sea"][U]["period"])]) for U in speeds]
    a = Monopile(t, damping=[(0.3, 0.0078), (0.6, 0.038)], n_elements=10)
    r = a.run(keep=False)
    for q, U in enumerate(speeds):
        for place, e in (("mudline", 0), ("tower", a.tower.joint)):
            for i, name in enumerate(("fore_aft", "side_side") if wind else ("fore_aft",)):
                mean, s, d, _ = np.array(data[model][U][place + "_" + name]) * 1e6
                _, s_error, d_error, _ = np.array(data[model][U][place + "_" + name + "_error"]) * 1e6
                more = 0.06 if U in ("8", "10", "11") else 0.0
                assert abs(r["moment_mean"][q, e, i] / mean - 1) < (0.16 if U != "10" else 0.19)
                assert abs(r["moment_std"][q, e, i] / s - 1) < std + more + s_error / s
                assert abs(r["moment_del"][q, e, i] / d - 1) < damage + more + d_error / d


def near_rated():
    t = turbine([0], soil_shear_modulus=None)
    t.cases = [Case(U, turbulence="B", waves=[Waves(1.8, 7.8)]) for U in (6.0, 11.0)]
    return Monopile(t, n_elements=5, n_azimuth=6)


def test_two_states_near_rated():
    """The mean wind of the states, the variance of the wind in them and the swings between them add up to those of the load case."""
    a = near_rated()
    assert [c for c, _ in a.mixture] == [0, 1, 1]
    U, p = np.array([o.U for o in a.operations[1:]]), np.array([p for _, p in a.mixture[1:]])
    assert not a.operations[1].full_load and a.operations[2].full_load and a.rotor.rated_wind() > U[0]
    np.testing.assert_allclose([p.sum(), p @ U], [1, 11.0], rtol=1e-12)
    h = a.rotor.hub_loads(a.rotor.operation(11.0))
    S = a._follow(h, a.sigma[1])[1] * trapezoid(a.f)
    left = np.array([x @ S for x in a.remaining[1:]])
    np.testing.assert_allclose(p @ left + p[0] * p[1] * (U[1] - U[0]) ** 2, S.sum(), rtol=0.02)
    for x in a.remaining[1:]:
        assert np.all(np.diff(x) >= 0) and x[0] < 0.05 and x[-1] > 0.99  # quick changes stay
    r, parts = a.run(), a.state_results
    np.testing.assert_allclose(r["moment_mean"][1], np.tensordot(p, parts["moment_mean"][1:], 1))
    np.testing.assert_allclose(r["moment_max"][1], parts["moment_max"][1:].max(axis=0))
    extra = r["moment_spectral"][1] - np.tensordot(p, parts["moment_spectral"][1:], 1)
    np.testing.assert_allclose(extra[..., 0], p[0] * p[1] * np.diff(parts["moment_mean"][1:], axis=0)[0] ** 2, atol=1e-9 * r["moment_spectral"][1, ..., 0].max())
    one = Monopile(a.turbine, n_elements=5, n_azimuth=6)
    for k in ("moment_del", "moment_std"):  # the other load case is the same alone
        alone = turbine([0], soil_shear_modulus=None)
        alone.cases = a.turbine.cases[:1]
        np.testing.assert_allclose(Monopile(alone, n_elements=5, n_azimuth=6).run()[k][0], one.run()[k][0], rtol=1e-12)


@pytest.mark.parametrize("name", ["thickness", "pile_diameter", "nacelle"])
def test_derivatives_near_rated(name):
    test_derivatives(near_rated(), name)


def test_refused_input():
    t = turbine([0])
    with pytest.raises(ValueError, match="support onshore"):
        Onshore(t)
    t.cases[0].current = 1.0
    with pytest.raises(ValueError, match="current"):
        Monopile(t)
    t = turbine([0], depth=80.0)
    with pytest.raises(ValueError, match="does not reach"):
        Monopile(t)


def test_layout():
    """The number of elements stays when the heights change, for finite differences."""
    a = Monopile(turbine([1]), n_elements=8, n_azimuth=6)
    t = turbine([1])
    t.tower.ends = t.tower.ends + np.array([[0, 0, 0], [0, 0, 9.0]])
    t.rotor.hub_height += 9.0
    b = Monopile(t, n_elements=a.tower.layout, n_azimuth=6)
    assert b.tower.n == a.tower.n and b.tower.layout == a.tower.layout
    with pytest.raises(ValueError, match="layout"):
        Monopile(t, n_elements=[a.tower.layout[0] + [1], a.tower.layout[1]], n_azimuth=6)


def test_without_keeping_the_responses():
    """The same results and derivatives with less memory."""
    a, b = (Monopile(turbine([0]), n_elements=6) for _ in range(2))
    x, y = a.run(), b.run(keep=False)
    assert len(a.responses) == 1 and not b.responses
    for k in OUTPUTS:
        np.testing.assert_array_equal(x[k], y[k])
    J, K = a.derivatives(), b.derivatives()
    for k in J:
        np.testing.assert_allclose(K[k], J[k], rtol=1e-10, atol=1e-10 * np.abs(J[k]).max())


def test_pitch_between_points_of_a_table():
    """A coarse table of operation must not give more than rated power between its points."""
    t = turbine([0])
    exact = RotorModel(t)
    at = [6.0, 9.0, 11.5, 14.0, 20.0, 25.0]
    points = [exact.operation(U) for U in at]
    t.rotor.U, t.rotor.Omega, t.rotor.pitch = np.array(at), np.array([p.Omega for p in points]), np.array([p.pitch for p in points])
    table = RotorModel(t)
    for U in (11.5, 12.0, 13.0, 17.0, 23.0):
        x, y = table.operation(U), exact.operation(U)
        np.testing.assert_allclose([x.pitch, x.power], [y.pitch, y.power], rtol=1e-6)
    assert table.operation(8.0).pitch == np.interp(8.0, at, t.rotor.pitch)
