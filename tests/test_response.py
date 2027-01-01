"""Statistics, wind, rotor loads and the response of a turbine on land."""
import json
import os
from dataclasses import replace

import numpy as np
import openmdao.api as om
import pytest

import rawt
from rawt import statistics, wind
from rawt.aero import DEG, RPM, RotorModel
from rawt.omdao import TurbineResponse, TubeMass, TowerStress
from rawt.fixed import Onshore

EXAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")
OUTPUTS = ("moment_mean", "moment_std", "moment_del", "moment_max", "moment_spectral", "motion_std", "acceleration_max", "frequency", "axial_mean", "speed_max")


def turbine(cases=None):
    t = rawt.read(os.path.join(EXAMPLES, "IEA-3.4-130-RWT.yaml"), os.path.join(EXAMPLES, "onshore.yaml"))
    if cases is not None:
        t.cases = [t.cases[i] for i in cases]
    return t


@pytest.fixture(scope="module")
def onshore():
    a = Onshore(turbine([1, 3]), n_elements=10)
    a.run()
    return a


# statistics


def test_damage_of_a_narrow_band():
    """A band around 0.5 Hz has Rayleigh distributed ranges."""
    f0, s, k = 0.5, 3.0, 4
    m = np.array([s**2 * f0**n for n in statistics.ORDERS]) * np.array([1, 1, 1.0001, 1.0004])
    expected = (f0 * (2 * np.sqrt(2) * s) ** k * 2) ** (1 / k)  # gamma(1 + 2) = 2
    assert abs(statistics.damage_equivalent(m, k) / expected - 1) < 0.02


def test_peak_against_simulation():
    rng = np.random.default_rng(0)
    f = np.arange(1, 600) / 600.0
    S = 1 / (1 + ((f - 0.3) / 0.1) ** 2)
    m = np.array([np.sum(f**n * S) / 600 for n in statistics.ORDERS])
    t = np.arange(0, 600, 0.25)
    wave = np.exp(2j * np.pi * np.outer(f, t))
    a = np.sqrt(2 * S / 600)
    x = [np.max(((a * np.exp(2j * np.pi * rng.random(len(f)))) @ wave).real) for _ in range(200)]
    assert abs(np.mean(x) / np.sqrt(m[0]) / statistics.peak_factor(m, 600) - 1) < 0.03


def test_derivatives_of_statistics():
    m = np.array([[2.0, 0.6, 0.3, 0.12], [1.0, 0.3, 0.2, 0.2]]).T
    for f in (lambda m, **k: statistics.damage_equivalent(m, 4.0, **k), lambda m, **k: statistics.peak_factor(m, 600.0, **k)):
        J = f(m, derivatives=True)[1]
        for i in range(4):
            d = np.zeros_like(m)
            d[i] = 1e-6 * m[i]
            np.testing.assert_allclose((f(m + d) - f(m - d)) / (2 * d[i]), J[i], rtol=1e-6, atol=1e-8)
    assert statistics.damage_equivalent(np.zeros(4), 4.0) == 0


# wind and rotor


def test_deviation():
    assert abs(wind.deviation(15.0, "A") - 0.16 * (0.75 * 15 + 5.6)) < 1e-12
    assert abs(wind.deviation(40.0, 0.11) - 4.4) < 1e-12


def test_rotor_against_ccblade():
    m = RotorModel(turbine(), n_azimuth=36, tower_shadow=False)
    op = m.operation(14.0)
    h = m.hub_loads(op)
    m.model.n_sector = 36
    f = lambda **k: m.model.evaluate(**{**dict(U=14.0, Omega=op.Omega, pitch=op.pitch), **k})
    e = f()
    a = m.axis
    np.testing.assert_allclose([a @ h.mean[:3], h.torque], [e["T"], e["Q"]], rtol=1e-6)
    # small steps, because the polars have kinks at the given angles
    for name, given, d, unit in (("Omega", h.speed, 1e-4, RPM), ("pitch", h.pitch, 1e-4, DEG)):
        p, q = f(**{name: getattr(op, name) + d}), f(**{name: getattr(op, name) - d})
        np.testing.assert_allclose([a @ given[:3], a @ given[3:]], [(p[k] - q[k]) / (2 * d * unit) for k in ("T", "Q")], rtol=1e-4)


@pytest.mark.parametrize("corner, order, power", [(0.01, 3, 1), (0.08, 3, 2), (0.08, -3, 1), (0.01, 6, 0)])
def test_changes_of_speed(corner, order, power):
    """Spread of a periodic load, against a simulation with random speed: slow and fast changes."""
    rng = np.random.default_rng(3)
    spectrum = lambda f: 0.12**2 * 2 / np.pi * corner / (corner**2 + f**2) * (f < 1)
    c = wind.SpeedChanges(spectrum, 3.0, 1.0)
    rest, density = c.line(order, power)
    n, dt, runs = 2**14, 0.1, 150
    f, g, found = np.fft.rfftfreq(n, dt), np.fft.fftfreq(n, dt), 0.0
    for _ in range(runs):
        e = np.fft.irfft((rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) * np.sqrt(np.append(0, spectrum(f[1:])) * n / (4 * dt)), n)
        x = (1 + power * e) * np.exp(1j * order * np.cumsum(e) * dt)
        found = found + np.abs(np.fft.fft(x * np.hanning(n)))**2 * dt / n / 0.375 / runs
    edges = np.linspace(-0.16, 0.16, 9)
    mean = lambda x, y: np.array([y[(x >= a) & (x < b)].mean() for a, b in zip(edges, edges[1:])])
    expected = mean(g, found)
    np.testing.assert_allclose(mean(c.f, density), expected, atol=0.05 * expected.max())
    assert rest < 0.05


def test_filters_of_the_controller():
    """The transfer functions of ROSCO's filters, at their corners and far from them."""
    from rawt.control import Controller

    t = turbine()
    c = t.control
    make = lambda: Controller(c, t.rotor, 1.2, np.radians(c.pitch_angle[2]), 2e6, True)(np.array([1e-5, 0.5, 0.05, 1e3]))
    c.float_kp, c.speed_filter, c.speed_damping = -9.0, None, None
    plain, _, rotation = make()
    np.testing.assert_allclose(rotation, 9j * np.array([1e-5, 0.5, 0.05, 1e3]))
    c.speed_filter = 0.5
    np.testing.assert_allclose((make()[0] / plain)[:2], [1, 1 / (1 + 1j)], rtol=1e-4)
    c.speed_damping, c.float_filter, c.float_damping, c.float_high_pass = 0.7, 0.5, 0.9, 0.05
    pitch, _, filtered = make()
    np.testing.assert_allclose((pitch / plain)[:2], [1, 1 / 1.4j], rtol=1e-4)
    high = lambda w: 1j * w / (1j * w + 0.05)
    np.testing.assert_allclose((filtered / rotation)[:2], [high(1e-5), high(0.5) / 1.8j], rtol=1e-4)
    assert abs(pitch[-1] / plain[-1]) < 1e-6 and abs(filtered[-1] / rotation[-1]) < 1e-6


def test_disk_averages_the_wind():
    m = RotorModel(turbine())
    h = m.hub_loads(m.operation(14.0))
    f = np.linspace(0.002, 1.5, 750)
    S = m.wind_spectrum(f, h, 2.0)
    std = np.sqrt(np.trapezoid(S[:, 0, 0].real, f))
    whole = 2.0 * abs(h.wind[0, 0])
    assert 0.5 * whole < std < whole
    np.testing.assert_allclose(S, np.conj(np.swapaxes(S, 1, 2)), atol=1e-9 * np.abs(S).max())


# response


def test_frequency_and_results(onshore):
    r = onshore.run()
    np.testing.assert_allclose(r["frequency"][:, :2], [[0.405, 0.409]] * 2, atol=0.006)
    assert r["moment_mean"].shape == (2, onshore.tower.n, 2)
    # moments grow toward the ground
    assert np.all(np.diff(r["moment_std"][0, :, 0]) < 0)
    # the elements of the tower and of the spectrum are fine enough
    fine = Onshore(turbine([1]), n_elements=20, frequencies=np.sort(np.append(onshore.f, 0.5 * (onshore.f[1:] + onshore.f[:-1]))))
    b = fine.run()
    for name in ("moment_mean", "moment_std", "moment_del", "moment_max"):
        np.testing.assert_allclose(r[name][0, 0], b[name][0, 0], rtol=0.01)


def test_derivatives(onshore):
    J = onshore.derivatives(OUTPUTS)
    some = onshore.derivatives(["moment_spectral"], places=[2, 5])["moment_spectral", "diameter"]
    expected = np.zeros_like(some)
    expected[:, [2, 5]] = J["moment_spectral", "diameter"][:, [2, 5]]
    np.testing.assert_allclose(some, expected, rtol=1e-12)
    T = onshore.tower
    x = dict(diameter=T.outer.copy(), thickness=T.t.copy(), nacelle=T.model.get("point_mass").ravel())
    rng = np.random.default_rng(1)
    try:
        for name in x:
            d = rng.normal(size=x[name].shape) * x[name]

            def at(h):
                onshore.set(**{**x, name: x[name] + h * d})
                return onshore.run()

            h = 1e-4
            r = [at(s * h) for s in (-2, -1, 1, 2)]
            for o in OUTPUTS:
                fd = (8 * (r[2][o] - r[1][o]) - (r[3][o] - r[0][o])) / (12 * h)
                np.testing.assert_allclose(J[o, name] @ d, fd, rtol=2e-4, atol=1e-4 * np.abs(fd).max(), err_msg=o + " " + name)
    finally:
        onshore.set(**x)


def test_components():
    t = turbine([1])
    p = om.Problem(reports=False)
    r = TurbineResponse(turbine=t, outputs=("moment_del", "moment_max", "frequency"), settings=dict(n_elements=10))
    p.model.add_subsystem("response", r, promotes=["*"])
    p.model.add_subsystem("mass", TubeMass(turbine=t), promotes=["*"])
    p.model.add_subsystem("stress", TowerStress(tower=Onshore(t, n_elements=10).tower, probability=[0.7]), promotes=["*"])
    p.model.set_input_defaults("diameter", t.tower.outer, units="m")
    p.model.set_input_defaults("thickness", t.tower.t, units="m")
    p.setup()
    p.run_model()
    assert abs(p["tower_mass"][0] / t.tower.mass() - 1) < 1e-12
    W = np.pi / 32 * (5.99**4 - (5.99 - 2 * 0.05697) ** 4) / 5.99
    assert abs(p["stress_range"][0, 0] / (0.7 ** (1 / 4) * p["moment_del"][0, 0, 0] / W) - 1) < 1e-3
    of = ["tower_mass", "stress_max", "stress_range", "frequency"]
    J = p.compute_totals(of=of, wrt=["thickness"])
    x = p["thickness"].copy()
    d = np.random.default_rng(2).normal(size=x.shape) * x
    values = []
    for s in (-1, 1):
        p["thickness"] = x + s * 1e-4 * d
        p.run_model()
        values.append({o: p[o].copy().ravel() for o in of})
    for o in of:
        fd = (values[1][o] - values[0][o]) / 2e-4
        np.testing.assert_allclose(J[o, "thickness"] @ d, fd, rtol=1e-3, atol=1e-3 * np.abs(fd).max())


def test_average_over_the_wind():
    """The average slope of the loads is that of the best straight line: the covariance of load and wind over the variance of the wind."""
    t, sigma, azimuth = turbine(), 1.9, np.arange(0.0, 360.0, 30.0)
    t.rotor.tilt = t.site.shear = 0.0  # so that the wind changes only the velocity normal to the blade
    m = RotorModel(t, tower_shadow=False)
    y = np.linspace(-4, 4, 401)
    g = np.exp(-(y**2) / 2)
    g /= g.sum()
    op = m.operation(14.0)
    each = np.array([m._average(replace(op, U=op.U + sigma * v), azimuth)["Np"] for v in y])
    line = np.tensordot(g * y, each, 1) / sigma / np.cos(m.cone)
    outer = m.Z > 25.0  # further inside, loads jump where a section stalls
    average = m._average(m.with_gusts(op, sigma, 0.0, n=25), azimuth)
    np.testing.assert_allclose(average["dNp_dVx"][:, outer], line[:, outer], rtol=0.01)
    np.testing.assert_allclose(average["Np"][:, outer], np.tensordot(g, each, 1)[:, outer], rtol=0.002)
    # near stall, with the jumps
    op = m.operation(8.0)
    each = np.array([m.hub_loads(replace(op, U=op.U + sigma * v)).mean[0] for v in y[50:-50:3]])
    line = np.sum(g[50:-50:3] * y[50:-50:3] * each) / np.sum(g[50:-50:3] * y[50:-50:3] ** 2) / sigma
    found = m.hub_loads(m.with_gusts(op, sigma, 0.0)).wind[0, 0]
    assert line < found < 1.1 * line and m.hub_loads(op).wind[0, 0] > 1.3 * line
    # speed and pitch that follow the wind are those of steady operation
    for _, U, Omega, pitch in m.with_gusts(op, sigma, 1.0).points[2:]:
        z = m.operation(U)
        np.testing.assert_allclose((Omega, pitch), (z.Omega, z.pitch), rtol=1e-9)
    assert m.with_gusts(op, 0.0, 1.0) is op


@pytest.mark.parametrize("model, std, damage", [("rigid", 0.15, 0.17), ("full", 0.24, 0.21)])
def test_against_openfast(model, std, damage):
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_iea34.json")) as f:
        reference = json.load(f)[model]
    t = turbine([0, 1, 2])
    t.control.speed_filter = 1.684  # as in the reference
    a = Onshore(t, damping=0.0052, n_elements=10)
    r = a.run(keep=False)
    for q, U in enumerate(("8", "14", "20")):
        for i, name in enumerate(("fore_aft", "side_side")):
            mean, s, d, _ = np.array(reference[U][name]) * 1e6
            _, s_error, d_error, _ = np.array(reference[U][name + "_error"]) * 1e6  # standard error of the average over the seeds
            assert abs(r["moment_mean"][q, 0, i] / mean - 1) < 0.15
            assert abs(r["moment_std"][q, 0, i] / s - 1) < std + s_error / s
            assert abs(r["moment_del"][q, 0, i] / d - 1) < damage + d_error / d
        assert abs(r["motion_std"][q, 4] / (reference[U]["rotor_speed_rpm"][1] * RPM) - 1) < 0.14


def test_refused_input():
    t = turbine([1])
    t.cases[0].yaw = 10.0
    with pytest.raises(ValueError, match="from the side"):
        Onshore(t)
    t.cases = []
    with pytest.raises(ValueError, match="no load cases"):
        Onshore(t)
