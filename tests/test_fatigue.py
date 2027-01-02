"""Loads and fatigue of blades and drivetrain."""

import json
import os

import numpy as np
import openmdao.api as om
import pytest

import rawt
from rawt import blades, fatigue, statistics
from rawt.aero import RPM
from rawt.fatigue import Bearing, Detail, Gearbox, RotorFatigue, shaft_factors, two_bearings
from rawt.fixed import Fixed
from rawt.floating import Floating
from rawt.omdao import RotorFatigue as Component
from rawt.tape import Var
from rawt.turbine import Case, Waves

EXAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")
SECTIONS = (0.0, 0.31, 0.61)


def turbine(name, speeds=(14.0,)):
    files = dict(land=("IEA-3.4-130-RWT.yaml", "onshore.yaml"), monopile=("IEA-15-240-RWT.yaml", "monopile.yaml"))[name]
    t = rawt.read(*(os.path.join(EXAMPLES, f) for f in files))
    if name == "land":
        t.control.speed_filter = 1.684
        t.cases = [Case(U, turbulence="A") for U in speeds]
    else:
        t.site.soil_shear_modulus, t.site.gravity = None, 9.81
        t.control.speed_filter, t.control.speed_damping = 1.008, 0.7
        sea = {8.0: (1.3, 7.5), 11.0: (1.8, 7.8), 14.0: (2.3, 8.1), 20.0: (3.6, 9.3)}
        t.cases = [Case(U, turbulence="B", waves=[Waves(*sea[U])]) for U in speeds]
    return t


def analysis(name, speeds=(14.0,), **options):
    damping = 0.0052 if name == "land" else [(0.3, 0.0078), (0.6, 0.038)]
    return Fixed(turbine(name, speeds), damping=damping, n_elements=10, **options)


def moments(n=len(SECTIONS)):
    """Factors for each load of a blade: moments about x and y and force along z of each section."""
    return np.eye(3 * n).reshape(3 * n, n, 3)


# statistics


def ranges(x):
    """Ranges of the cycles of a signal and their numbers (rainflow)."""
    d = np.diff(x)
    x = np.concatenate((x[:1], x[1:-1][d[:-1] * d[1:] < 0], x[-1:])).tolist()
    s, out = [], []
    for v in x:
        s.append(v)
        while len(s) > 2 and abs(s[-1] - s[-2]) >= abs(s[-2] - s[-3]):
            y = abs(s[-2] - s[-3])
            if len(s) == 3:
                out.append((y, 0.5))
                s.pop(0)
            else:
                out.append((y, 1.0))
                del s[-3:-1]
    return np.array(out + [(abs(a - b), 0.5) for a, b in zip(s[:-1], s[1:])])


@pytest.mark.parametrize("ratio", [0.5, 5.0, 100.0])
@pytest.mark.parametrize("k", [4, 10])
def test_regular_and_random_loads(ratio, k):
    """A sine wave with a random load on top, against counted cycles."""
    n, dt, f1 = 80000, 0.05, 0.15
    f = np.fft.rfftfreq(n, dt)
    S = 1 / (1 + (f / 0.02) ** 2) ** 0.8 * (f > 0) * (f < 3) + 0.02 / ((1 - (f / 0.6) ** 2) ** 2 + (0.2 * f / 0.6) ** 2) * (f > 0) * (f < 3)
    S /= S.sum() * f[1]
    rng, damage = np.random.default_rng(0), []
    for _ in range(4):
        x = np.fft.irfft((rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) * np.sqrt(S * f[1]) * n / 2, n)
        c = ranges(x + np.sqrt(2 * ratio) * np.cos(2 * np.pi * f1 * dt * np.arange(n)))
        damage.append(np.sum(c[:, 1] * c[:, 0] ** k) / (n * dt))
    at = np.array(statistics.ORDERS)
    m, d = (S * f ** at[:, None]).sum(axis=1) * f[1], ratio * f1 ** at.astype(float)
    assert abs(statistics.damage_equivalent_mixed(m, d, k) / np.mean(damage) ** (1 / k) - 1) < 0.08


def test_regular_and_random_loads_at_the_limits():
    at = np.array(statistics.ORDERS)
    m = np.array([2.0, 0.6, 0.3, 0.12])
    assert abs(statistics.damage_equivalent_mixed(m, 0 * m, 4) / statistics.damage_equivalent(m, 4) - 1) < 1e-12
    # a sine wave: its range, and once per second
    d = 0.5 * 3.0**2 * 0.2 ** at.astype(float)
    np.testing.assert_allclose(statistics.damage_equivalent_mixed(0 * m, d, 6), 6.0 * 0.2 ** (1 / 6), rtol=1e-5)
    m, d = np.array([m, 0.1 * m]).T, np.array([d, 4 * d]).T
    J = statistics.damage_equivalent_mixed(m, d, 7.0, derivatives=True)[1:]
    for i in range(4):
        for j in range(2):
            e = [np.zeros_like(m), np.zeros_like(d)]
            e[j][i] = 1e-6 * (m, d)[j][i]
            fd = (statistics.damage_equivalent_mixed(m + e[0], d + e[1], 7.0) - statistics.damage_equivalent_mixed(m - e[0], d - e[1], 7.0)) / (2 * e[j][i])
            np.testing.assert_allclose(J[j][i], fd, rtol=1e-5, atol=1e-8)


# blades


def test_shapes_of_a_beam():
    """Frequencies of a uniform beam, and the sag from the sum of its shapes."""
    n, L, m, EI = blades.GRID, 50.0, 200.0, 4e8
    s = blades.Shapes(2.0, 2.0 + L, np.full(n, m * L / n), np.array([[EI, 4 * EI, 0.0]] * n), 4)
    first = np.sqrt(EI / m) / L**2 / (2 * np.pi)
    np.testing.assert_allclose(s.frequencies, first * np.array([1.8751**2, 2 * 1.8751**2, 4.6941**2, 2 * 4.6941**2]), rtol=2e-3)
    np.testing.assert_allclose(np.einsum("klnc,nc->kl", s.stiffness, np.array([[EI, 4 * EI, 0.0]] * n)), np.diag((2 * np.pi * s.frequencies) ** 2), atol=1e-6 * (2 * np.pi * s.frequencies[-1]) ** 2)
    np.testing.assert_allclose(s.at(s.r), s.u, atol=1e-12)


@pytest.mark.parametrize("name, count", [("land", 0), ("land", 4), ("monopile", 4)])
def test_both_solutions(name, count):
    """The rotor on its tower solved by `Response`, and by `Coupled` with the blades, the wind and the tower in one."""
    a = analysis(name, blade_shapes=count, speed_changes=False)
    a.run()
    M = a.blades or blades.BladeModel(a.rotor, n_shapes=0)
    r, h = a.responses[0], a.hub_loads[0]
    x = {k: Var(v) for k, v in M.design.items()}
    c = blades.Coupled(M, r, h, a.sigma[0], blades.fixed_loads(M, np.eye(6)), x, Var(np.radians(h.operation.pitch)))
    X = r.Phi_I[:6] @ r.Y
    n = len(c.f)
    for new, old in ((c.motion.value[:n, :6], X[:n, :, : M.rows]), (c.motion_free.value[:n, :6], X[:n, :, M.rows :])):
        assert np.abs(new - old).max() < 1e-9 * np.abs(old).max()
    speed = (r.rotor.speed_motion[:, None] @ X[:, :, : M.rows])[:, 0] + r.rotor.speed_load
    assert np.abs(c.motion.value[:n, 6] - speed[:n]).max() < 1e-9 * np.abs(speed).max()
    if count == 0:
        l = c.linear
        for new, old in ((l.lines.value[:6, 0], h.mean), (l.lines.value[:6, 1:].T, h.harmonics), (l.order[1].value[:6, :6], h.velocity), (l.order[0].value[:6, 6], h.speed), (l.order[0].value[:6, 7], h.pitch)):
            assert np.abs(new - old).max() < 1e-10 * np.abs(old).max()


def test_weight_and_rotation():
    """Loads of the masses alone, against those of simple mechanics."""
    t = turbine("land")
    t.site.rho_air = 1e-9
    t.cases[0].turbulence = 0.0
    t.rotor.U, t.rotor.Omega, t.rotor.pitch = np.array([3.0, 25.0]), np.array([10.0, 10.0]), np.array([0.0, 0.0])
    a = Fixed(t, damping=0.01, n_elements=10)
    f = RotorFatigue(a, [Detail("blade", "blade", moments(1)), Detail("hub", "hub", np.eye(6))], n_shapes=0)
    r, m = f.run(), f.model
    mass, g = m._masses({k: Var(v) for k, v in m.design.items()}).value, t.site.gravity
    cone, tilt, w = np.radians(t.rotor.precone), np.radians(t.rotor.tilt), 10.0 * RPM
    z = m.points[:, 2]
    np.testing.assert_allclose(r["hub", "mean"][0, [0, 2]], (3 * mass.sum() + t.rotor.hub_mass) * g * np.array([np.sin(tilt), -np.cos(tilt)]), rtol=1e-5)
    pull = np.sum(mass * w**2 * np.cos(cone) * (z * np.cos(cone) + m.points[:, 0] * np.sin(cone)))
    np.testing.assert_allclose(r["blade", "mean"][0, 2], pull - mass.sum() * g * np.sin(tilt) * np.sin(cone), rtol=1e-5)
    edge = np.sum(mass * (z - t.rotor.blade.Rhub)) * g * np.cos(tilt)  # amplitude of the moment in the plane of the rotor
    np.testing.assert_allclose(r["blade", "std"][0, 0], edge / np.sqrt(2), rtol=0.002)
    np.testing.assert_allclose(r["blade", "del"][0, 0], 2 * edge * (10 / 60) ** (1 / 4), rtol=0.005)


# details


def test_bearings_and_offsets():
    """Forces of two bearings in balance with the loads at the hub, and the mean power of their load against random numbers."""
    A, B = two_bearings(2.0, 5.0)
    load = np.array([1.0, 2.0, -3.0, 0.5, 7.0, -4.0])
    a, b = A @ load, B @ load
    np.testing.assert_allclose(a + b, load[:3])
    np.testing.assert_allclose(np.cross([2.0, 0, 0], a) + np.cross([5.0, 0, 0], b), [0, load[4], load[5]], atol=1e-12)
    bearing = Bearing("b", A, 1e6, radial=0.6, axial=1.7, exponent=10 / 3)
    mean, C = np.array([3.0, -2.0, 5.0]), np.array([[1.0, 0.3, 0.2], [0.3, 2.0, -0.5], [0.2, -0.5, 0.8]])
    pairs = np.einsum("ki,ij,kj->k", fatigue._PAIRS, C, fatigue._PAIRS)
    found = RotorFatigue._bearing(bearing, Var(mean), Var(pairs)).value[0]
    x = np.random.default_rng(0).multivariate_normal(mean, C, 400000)
    assert abs(found / np.mean((0.6 * np.hypot(x[:, 1], x[:, 2]) + 1.7 * np.abs(x[:, 0])) ** (10 / 3)) - 1) < 0.01


def test_constant_load_in_the_shaft():
    """A weight between hub and bearing is the same as a further load at the hub."""
    a = analysis("land")
    add = np.array([0, 3e5])  # moments about y and z
    f = shaft_factors(2.0, 0.3, 0.05, angles=(0.4,))
    offset = np.array([[0.0], [f[1, 0, 4:] @ add], [f[2, 0, 4:] @ add]])
    r = RotorFatigue(a, [Detail("with", "shaft", f, offset=offset), Detail("without", "shaft", f)], n_shapes=0)
    res = r.run()
    c = r._last
    line = c.lines.value[:, 0]
    amplitude = 2 * abs(line[4] + 0.5 * (offset[1, 0] - 1j * offset[2, 0]))  # rows: with (3), without (3)
    before = 2 * abs(line[4])
    np.testing.assert_allclose(res["with", "std"] ** 2 - res["without", "std"] ** 2, (amplitude**2 - before**2) / 2, rtol=1e-8)


def parts():
    A, B = two_bearings(2.0, 5.0)
    return dict(
        details=[Detail("hub", "hub", np.eye(6)), Detail("moments", "blade", moments()[[0, 1, 4]], 10.0), Detail("cap", "blade", 2 * moments()[3:5], 10.0, strength=(1e8, 8e7)),
                 Detail("shaft", "shaft", shaft_factors(2.0), offset=np.array([[0], [3e4], [1e4]]), resistance=1e9), Detail("tip", "tip", np.eye(2))],
        bearings=[Bearing("first", A, 5e6), Bearing("second", B, 5e6)], gearbox=Gearbox(), sections=SECTIONS)


OF = [("moments", "del"), ("moments", "max"), ("tip", "max"), ("hub", "del"), ("cap", "damage"), ("shaft", "damage"), ("tip", "std"), ("moments", "mean"), ("first", "life"), ("second", "load"), ("gearbox", "equivalent")]


@pytest.mark.parametrize("name, count, speeds", [("land", 4, (8.0, 14.0)), ("monopile", 0, (8.0, 14.0)), ("monopile", 0, (11.0,))])
def test_derivatives(name, count, speeds):
    """At 11 m/s the load case has two states."""
    a = analysis(name, speeds, blade_shapes=count)
    r = RotorFatigue(a, n_shapes=count, **parts())
    J, x, rng = r.derivatives(OF), r.design, np.random.default_rng(0)
    for k, v in x.items():
        d = rng.normal(size=v.shape) * (1.0 if k in ("twist", "pitch", "structural_twist") else v)
        h, y = 4e-6, []
        for s in (-1, 1):
            r.set(**{k: v + s * h * d})
            y.append(r.run())
        r.set(**{k: v})
        for o in OF:
            fd = (y[1][o] - y[0][o]) / (2 * h)
            # the airfoil tables have kinks
            np.testing.assert_allclose(np.tensordot(J[o, k], d, axes=d.ndim), fd, rtol=1e-4, atol=1e-4 * np.abs(fd).max() + 1e-9 * np.abs(y[0][o]).max(), err_msg="{} {}".format(o, k))


def test_two_states_near_rated():
    """Results of a load case near rated wind, from those of its states, and the thrust as in the analysis of the tower."""
    a = analysis("monopile", (11.0,))
    a.run()
    r = RotorFatigue(a, n_shapes=0, **parts())
    res = r.run()
    assert len(r.states) == 2 and res["hub", "del"].shape == (1, 6) and r.design["pitch"].shape == (2,)
    thrust = np.array([h.mean[0] for h in a.hub_loads])
    p = np.array([p for _, p in a.mixture])
    weight = RotorFatigue(analysis("monopile"), [Detail("hub", "hub", np.eye(6))], n_shapes=0)  # of the tilted rotor, along the shaft
    weight = weight.run()["hub", "mean"][0, 0] - weight.analysis.hub_loads[0].mean[0]
    np.testing.assert_allclose(res["hub", "mean"][0, 0], p @ thrust + weight, rtol=3e-3)
    spread = p[0] * p[1] * np.diff(thrust)[0] ** 2
    assert res["hub", "std"][0, 0] ** 2 > spread > 0


def test_many_places_at_the_hub():
    """With many stresses the spectra are those of the loads, with the same results and derivatives."""
    a = analysis("monopile", (11.0,))
    f = np.random.default_rng(0).normal(size=(30, 6))
    of = [("d", k) for k in ("del", "mean", "max")]
    many, few = RotorFatigue(a, [Detail("d", "hub", f)], n_shapes=0), RotorFatigue(a, [Detail("d", "hub", f[:5])], n_shapes=0)
    x, y, J, K = many.run(), few.run(), many.derivatives(of), few.derivatives(of)
    for o in of:
        np.testing.assert_allclose(x[o][:, :5], y[o], rtol=1e-9)
        np.testing.assert_allclose(J[o, "d"][:, :5, :5], K[o, "d"], rtol=1e-7, atol=1e-7 * np.abs(K[o, "d"]).max())
        np.testing.assert_allclose(J[o, "chord"][:, :5], K[o, "chord"], rtol=1e-7, atol=1e-7 * np.abs(K[o, "chord"]).max())


def test_largest_value_and_memory():
    """The largest value of the moments at the hub is near that of the same signal in time, and the responses need not be kept."""
    a = analysis("monopile", (14.0,))
    r = RotorFatigue(a, [Detail("hub", "hub", np.eye(6)[:1])], n_shapes=0)
    res, c = r.run(), r._last
    f, S = c.f, c.spectrum.value[:, 0]
    rng, n, dt = np.random.default_rng(0), 6000, 0.1
    g = np.fft.rfftfreq(n, dt)
    size, top = np.sqrt(np.interp(g, f, S, 0, 0) * n / (2 * dt)), []
    for _ in range(200):
        x = np.fft.irfft(size * (rng.normal(size=len(g)) + 1j * rng.normal(size=len(g))) / np.sqrt(2), n)
        top.append(x.max())
    regular = np.sqrt(2 * np.sum(np.abs(c.lines.value[0, 1:]) ** 2) / 2)
    np.testing.assert_allclose(res["hub", "max"][0, 0], res["hub", "mean"][0, 0] + np.mean(top) + regular, rtol=0.03)
    b = analysis("monopile", (14.0,))
    b.run(keep=False)
    again = RotorFatigue(b, [Detail("hub", "hub", np.eye(6)[:1])], n_shapes=0).run()
    np.testing.assert_allclose(again["hub", "del"], res["hub", "del"], rtol=1e-12)


def test_component():
    a = analysis("land")
    r = RotorFatigue(a, [Detail("root", "blade", moments(1)[:2], 10.0)])
    p = om.Problem(reports=False)
    p.model.add_subsystem("fatigue", Component(fatigue=r, outputs=[("root", "del")]), promotes=["*"])
    p.setup()
    p.run_model()
    x = p["mass"].copy()
    J = p.compute_totals(of=["root_del"], wrt=["mass"])["root_del", "mass"]
    values = []
    for s in (-1, 1):
        p["mass"] = x * (1 + 1e-5 * s)
        p.run_model()
        values.append(p["root_del"].ravel().copy())
    np.testing.assert_allclose(J @ x, (values[1] - values[0]) / 2e-5, rtol=1e-6)


def test_floating():
    """The same motions in both solutions, for a turbine on a platform."""
    t = rawt.read(os.path.join(EXAMPLES, "VolturnUS-S.yaml"), dict(site=dict(gravity=9.81, depth=200.0)))
    t.rotor.blade.structure = turbine("monopile").rotor.blade.structure
    t.cases = [Case(14.0, turbulence="B", waves=[Waves(3.0, 9.0)])]
    a = Floating(t, damping=0.01, n_elements=6, spacing=5.0, blade_shapes=2, speed_changes=False)
    a.run()
    r = RotorFatigue(a, [Detail("root", "blade", moments(1)[:2], 10.0)])
    res, X, c = r.run(), a.responses[0].Phi_I[:6] @ a.responses[0].Y, r._last
    n = len(c.f)
    assert np.abs(c.motion_free.value[:n, :6] - X[:n, :, a.blades.rows :]).max() < 1e-8 * np.abs(X).max()
    fixed = RotorFatigue(analysis("monopile"), [Detail("root", "blade", moments(1)[:2], 10.0)]).run()
    np.testing.assert_allclose(res["root", "del"], fixed["root", "del"], rtol=0.25)


# OpenFAST

NAMES = ["RootMxb1", "RootMyb1", "RootFzb1", "Spn1MLxb1", "Spn1MLyb1", None, "Spn2MLxb1", "Spn2MLyb1", None]


@pytest.mark.parametrize("name, kind, limit, hub", [("land", "rigid", 0.1, 0.2), ("land", "flex", 0.1, 0.1), ("monopile", "rigid", 0.08, 0.08), ("monopile", "flex", 0.13, 0.1), ("land", "full", 0.12, 0.1),
                                                     ("monopile", "full", 0.17, 0.16)])
def test_against_openfast(name, kind, limit, hub):
    """Standard deviations and fatigue of moments in the blades and at the hub, and the tip.  The turbine on land at 8 m/s differs more: see docs/validation.md."""
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_blades.json")) as f:
        data = json.load(f)[name][kind]
    count = 0 if kind == "rigid" else 4
    speeds = (14.0, 20.0) if name == "land" else (8.0, 14.0, 20.0)
    a = analysis(name, speeds, blade_shapes=count)
    root = RotorFatigue(a, [Detail("root", "blade", moments(1), 10.0)], n_shapes=count).run()
    d = [Detail("blade", "blade", moments(), 10.0), Detail("hub", "hub", np.eye(6)[4:]), Detail("shaft", "shaft", shaft_factors(0.0))]
    more = RotorFatigue(a, d + [Detail("tip", "tip", np.eye(2))], sections=SECTIONS, axes="section", n_shapes=count).run()
    found = {n: (root["root", k][:, i] if i < 3 else more["blade", k][:, i]) for k in ("std",) for i, n in enumerate(NAMES) if n}
    dels = {n: (root["root", "del"][:, i] if i < 3 else more["blade", "del"][:, i]) for i, n in enumerate(NAMES) if n}
    found |= dict(LSSTipMys=more["hub", "std"][:, 0], LSSTipMzs=more["hub", "std"][:, 1], LSSTipMya=more["shaft", "std"][:, 0])
    dels |= dict(LSSTipMys=more["hub", "del"][:, 0], LSSTipMzs=more["hub", "del"][:, 1], LSSTipMya=more["shaft", "del"][:, 0])
    bad = []
    for q, U in enumerate(speeds):
        for n in found:
            v, e = data["%g" % U][n]["value"], data["%g" % U][n]["error"]
            column = 2 if n.startswith("LSS") else 3
            for what, x, i in (("std", found[n][q], 1), ("del", dels[n][q], column)):
                ratio = x / 1e3 / v[i]
                if abs(ratio - 1) > (hub if n.startswith("LSS") else limit) + 2 * e[i] / v[i]:
                    bad.append((n, U, what, round(ratio, 3), round(e[i] / v[i], 3)))
    assert not bad


@pytest.mark.parametrize("count, power", [(0, False), (3, False), (3, True)])
def test_torque_of_shaft_and_generator(count, power):
    """Without inertia of the generator both are the same, also when the inertia of the rotor differs from that of its blades."""
    t = turbine("land", (14.0,))
    t.rotor.inertia, t.rotor.generator_inertia = 1.1 * t.rotor.inertia, 0.0
    t.control.constant_power = power
    a = Fixed(t, damping=0.0052, n_elements=10, blade_shapes=count, speed_changes=False)
    r = RotorFatigue(a, [Detail("hub", "hub", np.eye(6)[3:4])], n_shapes=count).run()
    shaft, generator, mean = r["hub", "std"][0, 0], a.run()["motion_std"][0, 6], r["hub", "mean"][0, 0]
    assert (generator > 0.01 * mean) == power
    assert abs(shaft - generator) < 1e-3 * mean  # the inertia of the blades leaves out their curve


def test_land_below_rated_speed():
    """At 8 m/s gusts reach stall and rated power, so that loads depend on the average over the wind's distribution."""
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_blades.json")) as f:
        data = json.load(f)["land"]["flex"]["8"]
    std, dels = [], []
    for average in (False, True):
        a = analysis("land", (8.0,), blade_shapes=4, average_wind=average)
        r = RotorFatigue(a, [Detail("root", "blade", moments(1), 10.0), Detail("hub", "hub", np.eye(6)[4:])]).run()
        std.append(np.append(r["root", "std"][0, :2], r["hub", "std"][0]) / 1e3 / [data[n]["value"][1] for n in ("RootMxb1", "RootMyb1", "LSSTipMys", "LSSTipMzs")])
        dels.append(a.run()["moment_del"][0, 0] / 1e3 / [data[n]["value"][2] for n in ("TwrBsMyt", "TwrBsMxt")])
    assert np.all(np.abs(std[1] - 1) < [0.03, 0.2, 0.09, 0.15]) and np.all(np.abs(dels[1] - 1) < 0.05)
    assert np.all(std[0][1:] > std[1][1:] + 0.04) and dels[0][0] > 1.07


def test_high_frequencies_against_openfast():
    """Shaft and nacelle of a large turbine have loads at many multiples of the blade passing frequency, where flexible blades matter."""
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_blades.json")) as f:
        data = json.load(f)["monopile"]["flex"]["14"]
    std, dels = {}, {}
    for n in (3, 8):
        a = analysis("monopile", blade_shapes=4, multiples=n)
        r = RotorFatigue(a, [Detail("hub", "hub", np.eye(6)[1:4])]).run()
        std[n] = np.append(r["hub", "std"][0] / 1e3, a.run()["motion_std"][0, 2:4])
        dels[n] = r["hub", "del"][0] / 1e3
    names = ("LSShftFys", "LSShftFzs", "RotTorq", "YawBrTAxp", "YawBrTAyp")
    np.testing.assert_allclose(std[8], [data[n]["value"][1] for n in names], rtol=0.2)
    np.testing.assert_allclose(dels[8], [data[n]["value"][2] for n in names[:3]], rtol=0.22)
    assert std[3][2] < 0.6 * data["RotTorq"]["value"][1] and std[3][4] < 0.6 * data["YawBrTAyp"]["value"][1]  # too few multiples


# WISDEM


def test_strain_factors():
    """Signs: loads that bend the tip downwind and to the leading edge, and pull."""
    from rawt.wisdem import blade_factors, strain_factors

    f = strain_factors(np.array([0.5, 0.0]), np.array([0.0, 2.0]), 1e9, 1e8, 4e8, 0.0)
    np.testing.assert_allclose(f, [[0, -0.5 / 1e8, 1e-9], [2 / 4e8, 0, 1e-9]], atol=1e-20)
    turned = strain_factors(0.5, 0.0, 1e9, 1e8, 1e8, 30.0)
    np.testing.assert_allclose(turned, f[0], atol=1e-20)  # the same stiffness in all directions
    np.testing.assert_allclose(blade_factors([0, 0, -1.0, 2.0, 3.0, 0]), [-2, -3, 1])


def test_refused_input():
    a = analysis("land")
    with pytest.raises(ValueError, match="kind"):
        Detail("x", "tower", np.eye(6))
    with pytest.raises(ValueError, match="names"):
        RotorFatigue(a, [Detail("x", "hub", np.eye(6))] * 2)
    with pytest.raises(ValueError, match="unknown inputs"):
        RotorFatigue(a, [Detail("x", "hub", np.eye(6))]).set(y=1.0)
    a.turbine.rotor.blade.structure = None
    with pytest.raises(ValueError, match="option blade"):
        RotorFatigue(a, [Detail("x", "hub", np.eye(6))])


def test_cases_in_parallel():
    """Exactly the same results and derivatives with several load cases at the same time, also with two states in one of them."""
    of, out = [("d", "damage"), ("d", "max")], []
    for workers in (1, 3):
        a = analysis("monopile", (8.0, 11.0, 14.0))
        a.workers = workers
        r = RotorFatigue(a, [Detail("d", "hub", np.eye(6)[3:5], slope=4.0, resistance=1e8)], n_shapes=0)
        out.append((a.run(keep=False), a.derivatives(("moment_del", "moment_max")), r.run(), r.derivatives(of)))
    assert len(a.mixture) > 3
    for x, y in zip(*out):
        for k in x:
            if k != "operation":
                np.testing.assert_array_equal(x[k], y[k], err_msg=str(k))
