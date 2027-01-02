"""Rigid platforms, moorings, and the response of floating turbines."""
import json
import os
import warnings

import numpy as np
import openmdao.api as om
import pytest

import rawt
from rawt import sea
from rawt.drift import SlowForces
from rawt.floating import Floating, floating_grid
from rawt.lines import LineDynamics
from rawt.mooring import MooringLines, catenary, profile, rotation
from rawt.omdao import PlatformMass, TurbineResponse
from rawt.platform import Platform, PlatformMember, Strips
from rawt.turbine import Case, Member, Site, Waves
from test_drift import wamit

EXAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")


def turbine(name, **ballast):
    t = rawt.read(os.path.join(EXAMPLES, name + ".yaml"), dict(site=dict(gravity=9.81, depth=320.0 if "OC3" in name else 200.0)))
    for m in t.part("platform"):
        for k, rho in ballast.items():
            if m.name.startswith(k):
                m.ballast = [(a, b, rho) for a, b, _ in m.ballast]
    return t


def member(ends, outer, t=0.05, **more):
    n = len(outer)
    one = np.ones(n)
    return Member("test", "platform", np.array(ends, float), np.linspace(0, 1, n), np.array(outer, float), t * one, 2e11 * one, 8e10 * one, 7850 * one,
                  0.8 * np.ones((n, 2)), np.ones((n, 2)), Cd_axial=0.1 * one, Ca_axial=0 * one, Cd_end=0.6 * one, Ca_end=0.6 * one, **more)


SITE = Site(depth=200.0)


# platform


@pytest.mark.parametrize("name, mass, cg, volume, cb, added", [
    # from RAFT, with strips of 5 m
    ("OC3spar", 7489867.0, -89.9129, 8029.2092, -62.0657, (8.2288e6, 2.2324e5, 4.0947e10)),
    ("VolturnUS-S", 17113542.7, -15.197, 19565.1541, -13.532, (1.4606e7, 1.2001e7, 8.1578e9)),
])
def test_platforms_against_raft(name, mass, cg, volume, cb, added):
    p = Platform(turbine(name))
    np.testing.assert_allclose([p.mass, p.cg[2], p.volume[0], p.volume[3] / p.volume[0]], [mass, cg, volume, cb], rtol=5e-5)
    np.testing.assert_allclose(np.diag(p.added_mass)[[0, 2, 4]], added, rtol=4e-3)


@pytest.mark.parametrize("outer", [[8.0, 8.0], [[5.0, 9.0], [5.0, 9.0]]])
def test_buoyancy_of_an_inclined_member(outer):
    """Stiffness against the change of force and moment of the buoyancy in a moved position, with a slanted cut by the surface."""
    ends = np.array([[20.0, -7.0, -30.0], [31.0, 4.0, 12.0]])

    def load(X):
        R = rotation(X[3:])
        m = PlatformMember(member(ends, outer), SITE)
        m.side = R @ m.side  # the section turns with the member
        x = m.x.copy()
        x[:6] = ((R @ ends.T).T + X[:3]).ravel()
        V, _ = m.buoyancy(x)
        r = V[1:] / V[0] - X[:3]
        F = np.array([0, 0, SITE.rho_water * SITE.gravity * V[0]])
        return np.concatenate((F, np.cross(r, F)))

    t = turbine("OC3spar")
    t.site = SITE
    t.members = [member(ends, outer)]
    p = Platform(t)
    h, K = 1e-5, np.zeros((6, 6))
    for j in range(6):
        e = h * np.eye(6)[j]
        K[:, j] = -(load(e) - load(-e)) / (2 * h)
    np.testing.assert_allclose(p.buoyancy_stiffness(), K, atol=1e-6 * np.abs(K).max())


def test_mass_of_a_cylinder():
    m = PlatformMember(member([[0, 0, -30], [0, 0, 10]], [6.0, 6.0], ballast=[(0.0, 0.25, 2000.0)], caps=[(0.0, 0.1, 0.0)]), SITE)
    J = m.mass_moments(m.x)
    A, a = np.pi / 4 * (36 - 5.9**2), np.pi / 4 * 5.9**2
    masses = np.array([7850 * A * 40, 2000 * a * 10, 7850 * a * 0.1])
    np.testing.assert_allclose(J[3, 3], masses.sum(), rtol=1e-12)
    np.testing.assert_allclose(J[2, 3], masses @ [-10.0, -25.0, -29.95], rtol=1e-12)


@pytest.mark.parametrize("name", ["OC3spar", "VolturnUS-S"])
def test_derivatives_of_platforms(name):
    t = turbine(name)
    for m in t.members:
        m.ballast = [(a, a + 0.9 * (b - a), d) for a, b, d in m.ballast]
    p = Platform(t)
    rng = np.random.default_rng(0)
    w = {k: rng.normal(size=getattr(p, k).shape) for k in ("moments", "volume", "plane", "added_mass")}
    w["strips"] = {k: rng.normal(size=(len(p.strips),) + s) for k, s in Strips.fields.items()}

    def total():
        return sum(np.sum(w[k] * getattr(p, k)) for k in w if k != "strips") + sum(np.sum(x * getattr(p.strips, k)) for k, x in w["strips"].items())

    x, g = p.x.copy(), p.reverse(**w)
    d = rng.normal(size=x.shape) * np.abs(x)
    values = []
    for s in (-1, 1):
        p.set(x + s * 1e-6 * d)
        values.append(total())
    np.testing.assert_allclose(g @ d, (values[1] - values[0]) / 2e-6, rtol=1e-5)


def test_wave_kinematics():
    w = np.array([0.3, 0.8])
    k = sea.wave_number(w, 40.0)
    r = np.array([[3.0, -8.0, -5.0], [40.0, 10.0, -39.0]])
    y, d = sea.kinematics(w, k, r, 0.5, 40.0, derivative=True)
    np.testing.assert_allclose(np.hypot(abs(y[..., 0]), abs(y[..., 1])), sea.velocity(w, k, r[:, 2], 40.0), rtol=1e-12)
    # no divergence, and momentum: rho du/dt = -grad p
    np.testing.assert_allclose(d[:, :, 0, 0] + d[:, :, 1, 1] + d[:, :, 2, 2], 0, atol=1e-12)
    np.testing.assert_allclose(1025.0 * 1j * w[:, None, None] * y[..., :3], -d[:, :, 3], rtol=1e-9)
    for j in range(3):
        e = 1e-5 * np.eye(3)[j]
        fd = (sea.kinematics(w, k, r + e, 0.5, 40.0) - sea.kinematics(w, k, r - e, 0.5, 40.0)) / 2e-5
        np.testing.assert_allclose(d[..., j], fd, atol=1e-6 * np.abs(d).max())


# moorings


@pytest.mark.parametrize("span, L", [(780.0, 850.0), (840.0, 850.0), (300.0, 400.0)])
def test_catenary(span, L):
    f = catenary(span, 186.0, L, 5000.0, 3e9)
    y, J = profile(*f, L, 5000.0, 3e9)
    np.testing.assert_allclose(y, [span, 186.0], rtol=1e-10)
    x = np.array([*f, L, 5000.0, 3e9])
    J = J * x  # relative changes
    fd = np.array([(profile(*(x + e))[0] - profile(*(x - e))[0]) / 2e-5 for e in np.diag(1e-5 * x)]).T
    np.testing.assert_allclose(J, fd, atol=1e-5 * np.abs(J).max())


# from MoorPy at rest: vertical force, and tension of the first line
@pytest.mark.parametrize("name, vertical, tension", [("OC3spar", -1.60772e6, 911382.83594), ("VolturnUS-S", -6.04364e6, 2409009.65219)])
def test_moorings(name, vertical, tension):
    m = MooringLines(turbine(name))
    still = np.zeros(6)
    np.testing.assert_allclose([m.force(still)[2], m.tensions(still)[0]], [vertical, tension], rtol=3e-6)
    X = np.array([18.0, 4.0, -0.5, 0.0, 0.0, 0.0])
    K = m.stiffness(X)
    fd = np.array([-(m.force(X + e) - m.force(X - e)) / 2e-5 for e in 1e-5 * np.eye(6)]).T
    np.testing.assert_allclose(K, fd, atol=1e-6 * np.abs(K).max())
    d = np.random.default_rng(0).normal(size=m.x.shape) * np.maximum(np.abs(m.x), 1) * 1e-6
    for f in (m.force, m.stiffness):
        fd = 0.5 * (f(X, m.x + d) - f(X, m.x - d))
        np.testing.assert_allclose(f(X + 0j, m.x + 1e-30j * d).imag / 1e-30, fd, atol=1e-5 * np.abs(fd).max())


# response


@pytest.mark.parametrize("name, ballast, frequencies, std", [
    # from RAFT with strips of 1 m: surge (m), heave (m) and pitch (deg) in waves with Hs 6 m, Tp 10 s.  This ballast keeps the platform at its draft
    ("OC3spar", dict(center_spar=1793.4), [0.008, 0.008, 0.0325, 0.0336, 0.0336, 0.1537], (0.6900, 0.1294, 0.3654)),
    ("VolturnUS-S", dict(outer_column=5165.3), [0.0072, 0.0072, 0.0112, 0.0395, 0.0395, 0.0606], (0.4741, 0.3900, 0.1801)),
])
def test_waves_against_raft(name, ballast, frequencies, std):
    t = turbine(name, **ballast)
    t.tower.E, t.tower.G = 20 * t.tower.E, 20 * t.tower.G  # RAFT takes the tower as rigid
    t.cases = [Case(0.01, status="parked", waves=[Waves(6.0, 10.0, gamma=1.0)])]
    a = Floating(t, damping=0.0, n_elements=5, n_azimuth=6, line_drag=False, line_dynamics=False)  # as in RAFT
    r = a.run()
    assert abs(r["platform_mean"][0, 2]) < 0.02
    np.testing.assert_allclose(a.responses[0].frequencies[:6], frequencies, rtol=0.012)
    s = r["platform_std"][0]
    np.testing.assert_allclose([s[0], s[2], np.degrees(s[4])], std, rtol=0.03)
    np.testing.assert_allclose(s[[1, 3, 5]], 0, atol=1e-6)


def test_mean_position():
    """The loads balance in the displaced position."""
    t = turbine("VolturnUS-S")
    t.cases = [Case(11.0)]
    a = Floating(t, n_elements=5, n_azimuth=6)
    X, h, T = a.mean[0], a.hub_loads[0], a.tower
    assert X[0] > 5
    F = a.lines.force(X)
    drag = np.sum(0.5 * T.drag()[0] * T.U[0] * T.length)
    np.testing.assert_allclose(F[:2], -h.mean[:2] - [drag, 0], atol=2e-3 * h.mean[0])
    weight = T.model.mass * t.site.gravity
    up = t.site.rho_water * t.site.gravity * (a.platform.volume[0] - a.platform.plane[0] * X[2])
    np.testing.assert_allclose(weight - h.mean[2], up + F[2], rtol=2e-3)


def test_windio_with_variable_ballast():
    """Sea water keeps the platform at its draft, and the chain gets its mass from its diameter."""
    t = rawt.read(os.path.join(EXAMPLES, "IEA-15-240-RWT_VolturnUS-S.yaml"), dict(site=dict(depth=200.0), rna=dict(mass=991000.0, cg=[0.0, 0.0, 4.0]),
                  rotor=dict(inertia=3.1e8), cases=[dict(wind_speed=0.01, status="parked")]))
    np.testing.assert_allclose([t.mooring.line_types["main"][k] for k in ("mass_density", "stiffness")], [685.0, 3.27e9], rtol=0.11)
    with pytest.warns(UserWarning, match="count twice"):
        a = Floating(t, n_elements=5, n_azimuth=6)
    assert 0 < a.fill < 1
    assert abs(a.mean[0][2]) < 1e-3


def test_direction_of_waves_does_not_matter_for_a_spar():
    t = turbine("OC3spar")
    t.mooring = None
    t.platform_stiffness = np.diag([4e4, 4e4, 0, 0, 0, 1e8])
    parked = dict(status="parked")
    half = dict(height=6.0 * np.sqrt(0.5), period=10.0, gamma=1.0)
    t.cases = [Case(0.01, waves=[Waves(6.0, 10.0, gamma=1.0)], **parked), Case(0.01, waves=[Waves(6.0, 10.0, gamma=1.0, heading=90.0)], **parked),
               Case(0.01, waves=[Waves(**half), Waves(**half)], **parked)]
    s = Floating(t, n_elements=5, n_azimuth=6).run()["platform_std"]
    np.testing.assert_allclose(s[0, [0, 2, 4]], s[1, [1, 2, 3]], rtol=0.01)  # the mass of the nacelle is not at the axis
    np.testing.assert_allclose(s[0], s[2], rtol=1e-6, atol=1e-9)


def test_refused_input():
    with pytest.raises(ValueError, match="slack"):
        catenary(300.0, 186.0, 500.0, 5000.0, 3e9)
    t = turbine("OC3spar")
    t.mooring.points[0]["type"] = "free"
    with pytest.raises(ValueError, match="anchor to the platform"):
        MooringLines(t)


@pytest.mark.parametrize("length", [850.0, 822.0])  # a part on the sea floor, and none at one anchor
def test_drag_of_lines(length):
    """The motion of points on the lines against the difference of two equilibria, and the drag of a line that moves sideways."""
    t = turbine("VolturnUS-S")
    for line in t.mooring.lines:
        line["length"] = length
    m = MooringLines(t)
    X = np.array([18.0, 1.0, -0.3, 0.0, 0.0, 0.0])
    motion, half, by_motion, by_half = m.drag(X, derivative=True)
    F, arm, f, S, e, span = m._line(0, m.x, X)
    L, density, diameter, EA = m.x[6:10]
    w = (density - 1025 * np.pi / 4 * diameter**2) * 9.81
    hangs = min(f[1] / w, L)
    assert (hangs == L) == (length == 822.0)
    s = L - hangs * 0.5 * (1 - np.polynomial.legendre.leggauss(m.N_DRAG)[0])

    def points(X):
        """Positions from the horizontal and vertical forces, integrated along the line."""
        _, _, (H, V), _, e, _ = m._line(0, m.x, X)
        z = np.linspace(0, 1, 4001)[:, None] * s
        up = np.maximum(V - w * (L - z), 0)
        T = np.hypot(H, up)
        along, rise = (np.trapezoid(y * (1 / T + 1 / EA), z, axis=0) for y in (H * np.ones_like(up), up))
        return np.column_stack((along[:, None] * e, rise)), np.column_stack((H / T[-1], up[-1] / T[-1]))

    c, si = points(X)[1].T
    axes = np.stack((np.column_stack((-si[:, None] * e, c)), np.tile([-e[1], e[0], 0], (len(s), 1)), np.column_stack((c[:, None] * e, si))), axis=1)
    for i in range(6):
        d = 1e-3 * np.eye(6)[i]
        change = (points(X + d)[0] - points(X - d)[0]) / 2e-3
        np.testing.assert_allclose(motion[:len(s), :, i], np.einsum("nij,nj->ni", axes, change), atol=2e-3 * max(1, np.abs(change).max()))
    k = next(iter(t.mooring.line_types.values()))
    assert half[:len(s), 0].sum() == pytest.approx(0.5 * 1025 * k["transverse_drag"] * diameter * hangs)
    d = np.random.default_rng(0).normal(size=16) * np.append(np.full(6, 1e-5), 1e-6 * np.abs(m.x[:10]))
    a, b = (m.drag(X + i * d[:6], m.x + i * np.append(d[6:], np.zeros(20))) for i in (1, -1))
    for x, y, g in zip(a, b, (by_motion, by_half)):
        np.testing.assert_allclose((x - y)[:len(s)], 2 * (g @ d)[:len(s)], atol=1e-6 * np.abs(g @ d).max())


@pytest.mark.parametrize("length", [850.0, 822.0])
def test_dynamics_of_lines(length):
    """The static limit against the catenary, the passage of energy, and derivatives against finite differences."""
    t = turbine("VolturnUS-S")
    for line in t.mooring.lines:
        line["length"] = length
    m, X = MooringLines(t), np.array([18.0, 1.0, -0.3, 0.01, 0.04, 0.02])
    w, rng = 2 * np.pi * np.linspace(1e-3, 2, 200), np.random.default_rng(0)
    b = 0.2 + 0.1 * rng.random((3 * m.N_DRAG, 4))
    b[:, 2] = 0.02
    a = LineDynamics(m, X, w)
    Z = a.stiffness(b)
    static = sum(p["fairlead"].T @ z[0].real @ p["fairlead"] for p, (z, _) in zip(a.parts, a.solution))
    np.testing.assert_allclose(static[:3, :3], m.stiffness(X)[:3, :3], atol=5e-3 * np.abs(static[:3, :3]).max())
    assert np.linalg.eigvalsh(0.5 * (Z.imag + np.swapaxes(Z.imag, 1, 2))).min() > -1e-6 * np.abs(Z).max()  # they take energy at all frequencies
    # slow motions of lines that hang freely: the drag of the points that pass through positions of equilibrium (which leaves out the part on the sea floor)
    motion, half = m.drag(X)
    slow = np.einsum("nia,ni,nib->nab", motion, half * b[:, [0, 1, 3]], motion).reshape(3, m.N_DRAG, 6, 6).sum(1)
    free = [i for i, p in enumerate(a.parts) if not p["rests"]]
    assert len(free) == (length < 850)
    for i in free:
        only = b * (np.arange(3 * m.N_DRAG) // m.N_DRAG == i)[:, None] + 1e-9
        damping = LineDynamics(m, X, w).stiffness(only)[:, 0, 0].imag / w
        assert np.interp(2 * np.pi * 0.002, w, damping) == pytest.approx(slow[i, 0, 0], rel=0.03)
    by_b, by_x = a.derivatives()
    db, dx = rng.normal(size=b.shape) * 1e-4, np.append(rng.normal(size=6) * 1e-5, rng.normal(size=30) * 1e-7 * np.abs(m.x))

    def at(i):
        n = MooringLines(t)
        n.set(m.x + i * dx[6:])
        return LineDynamics(n, X + i * dx[:6], w).stiffness(b + i * db)

    expected = np.tensordot(a.to, np.tensordot(db.ravel(), by_b, 1) + np.tensordot(dx, by_x, 1), 1)
    np.testing.assert_allclose(0.5 * (at(1) - at(-1)), expected, atol=2e-5 * np.abs(expected).max())


def test_drag_by_own_velocity():
    """Drag of the platform in surge alone, against the damping of a linearized quadratic force."""
    t = turbine("VolturnUS-S")
    t.cases = [Case(0.1, turbulence=0.0, status="parked", waves=[Waves(4.0, 10.0)])]
    for m in t.part("platform"):
        m.Cd, m.Cd_axial, m.Cd_end = 0.0 * m.Cd, 0.0 * m.Cd_axial, 0.0 * m.Cd_end
    t.platform_drag = np.array([9e5, 0, 0, 0, 0, 0])
    a = Floating(t, line_drag=False)
    a.run()
    r = a.responses[0]
    velocity = np.sqrt(np.sum(r.weight * (2 * np.pi * r.f)**2 * r.platform_spectrum[:, 0]))
    expected = np.zeros((6, 6))
    expected[0, 0] = 9e5 * np.sqrt(8 / np.pi) * velocity
    np.testing.assert_allclose(r.drag, expected, rtol=1e-6, atol=1e-3)


@pytest.mark.parametrize("dynamics", [False, True])
def test_derivatives_with_more_drag(dynamics):
    """Drag of the lines, with and without their dynamics, and of the platform by its own velocity, against finite differences."""
    t = turbine("VolturnUS-S")
    t.cases = [Case(14.0, turbulence="B", waves=[Waves(3.0, 9.0)])]
    t.platform_drag = np.array([9e5, 9e5, 2e6, 1e10, 1e10, 4e10])
    a = Floating(t, n_elements=5, n_azimuth=6, line_dynamics=dynamics)
    J, design = a.derivatives(of=("platform_std",)), a.design
    for name in ("mooring_length", "mooring_diameter", "mooring_fairlead"):
        x = design[name]
        d = 1e-4 * np.maximum(np.abs(x), 1.0) * np.random.default_rng(1).uniform(0.5, 1, x.shape)
        values = []
        for sign in (1, -1):
            a.set(**{name: x + sign * d})
            values.append(a.run()["platform_std"][0])
        a.set(**{name: x})
        slope = 0.5 * (values[0] - values[1])
        np.testing.assert_allclose((J["platform_std", name] @ d)[0], slope, atol=2e-3 * np.abs(slope).max())


# derivatives

COARSE = dict(n_azimuth=6, n_elements=4, spacing=8.0, tower_shadow=False, frequencies=floating_grid(step=8e-4, coarse=4e-3, growth=1.1))
OUTPUTS = ["moment_mean", "moment_std", "moment_del", "moment_max", "motion_std", "frequency", "platform_mean", "platform_std", "tension_mean"]


def has_panels():
    try:
        import pyhams

        return hasattr(pyhams, "Body")
    except ImportError:
        return False


needs_panels = pytest.mark.skipif(not has_panels(), reason="needs pyHAMS 2")
PANELS = dict(panels=["center", "outer", "pontoon"], panel_settings=dict(panel=7.0, omega=[0.1, 0.3, 0.45, 0.6, 0.75, 0.9, 1.1, 1.4, 1.8]))


@pytest.fixture(scope="module", params=["OC3spar", "VolturnUS-S", "variable ballast", "table", pytest.param("panels", marks=needs_panels), pytest.param("slow", marks=needs_panels)])
def analysis(request):
    if request.param == "OC3spar":
        t = turbine("OC3spar")
    else:
        t = turbine("VolturnUS-S")
        for m in t.part("platform"):
            if m.name.startswith("outer_column"):
                m.ballast = [(0.0, 0.07, 5000.0)]
            elif m.name.startswith("pontoon"):
                m.ballast = [(0.0, 0.9, None if request.param == "variable ballast" else 1025.0)] if m.name != "pontoon1" else [(0.0, 0.8, 1025.0)]
    t.cases = [Case(16.0, turbulence="B", waves=[Waves(6.0, 10.0, heading=20.0), Waves(2.0, 14.0, heading=-50.0)])]
    more = PANELS if request.param == "panels" else dict(PANELS, slow_forces=True) if request.param == "slow" else {}
    if request.param == "table":  # of slow forces, with yaw and sway
        w = np.linspace(0.3, 1.8, 6)
        T = np.exp(-((w[:, None] - w) ** 2) + 0.5j * (w[:, None] - w))[:, :, None, None] * [[1e5, 2e4, 5e4, 1e5, 1e6, 3e5], [5e4, -8e4, 5e4, 2e6, 1e6, 1e5]]
        more = dict(slow_forces=SlowForces(w, [20.0, -50.0], T))
    a = Floating(t, **COARSE, **more)
    of = OUTPUTS + (["fill"] if a.fill is not None else [])
    a.run()
    return a, of, a.derivatives(of), a.design


def pairs(y):
    """Sums of the frequencies of the pairs of modes that are almost the same in both directions: each of them changes suddenly."""
    y = y.copy()
    for i in (0, 3, 6):
        y[..., i] = y[..., i + 1] = y[..., i] + y[..., i + 1]
    return y


@pytest.mark.parametrize("group", ["diameter", "thickness", "nacelle", "ends", "outer", "t", "ballast", "mooring_anchor", "mooring_fairlead", "mooring_length",
                                   "mooring_mass_density", "mooring_diameter", "mooring_stiffness"])
def test_derivatives(analysis, group):
    a, of, J, x = analysis
    names = [group] if group in x else [k for k in x if k.endswith("_" + group) and "mooring" not in k]
    assert names
    rng = np.random.default_rng(3)
    d = {k: rng.normal(size=x[k].shape) * np.maximum(np.abs(x[k]), 0.5 if group == "ends" else 0.0) for k in names}
    # rounding errors of the dynamics of the lines need a larger step where the results are smooth
    h = 1e-5 if group in ("mooring_anchor", "mooring_length") else 5e-4 if group in ("diameter", "thickness") else 1e-4
    hull = a.panels is not None and group in ("ends", "outer")
    if hull:  # corners must not move more than 5 mm, and the integrals over panels have small jumps where the rule changes with the distance
        h = 2e-5

    def at(s):
        a.set(**{k: x[k] + s * h * d[k] for k in names})
        return a.run()

    try:
        r = [at(s) for s in (-2, -1, 1, 2)]
    finally:
        a.set(**x)
    for o in of:
        y = [pairs(q[o]) if o == "frequency" else q[o] for q in r]
        fd = (8 * (y[2] - y[1]) - (y[3] - y[0])) / (12 * h)
        g = sum(J[o, k] @ d[k] for k in names)
        g = pairs(g) if o == "frequency" else g
        rounding = 1e-10 * np.abs(y[0]).max() / h
        np.testing.assert_allclose(g, fd, rtol=0, atol=(5e-3 if hull else 1e-3) * np.abs(fd).max() + rounding, err_msg=o)


def test_components():
    t = turbine("OC3spar")
    t.cases = [Case(16.0, turbulence="B", waves=[Waves(6.0, 10.0)])]
    p = om.Problem(reports=False)
    of = ("moment_del", "platform_mean", "platform_std", "tension_mean")
    p.model.add_subsystem("response", TurbineResponse(turbine=t, outputs=of, settings=COARSE), promotes=["*"])
    p.model.add_subsystem("steel", PlatformMass(turbine=t), promotes=["*"])
    p.setup()
    p.run_model()
    a = Floating(t, **COARSE)
    for o in of:
        np.testing.assert_allclose(p[o], a.run()[o])
    ballast = [np.pi / 4 * (m.outer[0] - 2 * m.t[0]) ** 2 * m.length * (b - c) * rho for m in t.part("platform") for c, b, rho in m.ballast]
    np.testing.assert_allclose(p["platform_mass"][0] + sum(ballast), a.platform.mass, rtol=1e-3)
    J = p.compute_totals([*of, "platform_mass"], ["mooring_length", "center_spar_outer", "nacelle_mass"])
    e = np.zeros(p["center_spar_outer"].shape)
    e[0], h = 1.0, 1e-4
    x = p["center_spar_outer"].copy()
    values = []
    for s in (-1, 1):
        p["center_spar_outer"] = x + s * h * e
        p.run_model()
        values.append({o: p[o].copy() for o in (*of, "platform_mass")})
    for o in (*of, "platform_mass"):
        fd = (values[1][o] - values[0][o]) / (2 * h)
        np.testing.assert_allclose(J[o, "center_spar_outer"][:, 0], fd.ravel(), rtol=0, atol=1e-3 * np.abs(fd).max(), err_msg=o)


@needs_panels
def test_panels_against_strips():
    """For a slender spar both methods agree.  For the VolturnUS-S the panel method finds the heave period of its designers, 20.4 s."""
    t = turbine("OC3spar", center_spar=1793.4)
    t.cases = [Case(0.01, status="parked", waves=[Waves(6.0, 10.0, heading=30.0)])]
    a, b = Floating(t, **COARSE), Floating(t, panels=True, panel_settings=dict(panel=3.0), **COARSE)
    x, y = a.run(), b.run()
    np.testing.assert_allclose(y["platform_std"][0, :2], x["platform_std"][0, :2], rtol=0.03)
    np.testing.assert_allclose(y["platform_std"][0, 2], x["platform_std"][0, 2], rtol=0.12)  # strips have a coefficient for the added mass at the end
    np.testing.assert_allclose(y["frequency"][0, :5], x["frequency"][0, :5], rtol=0.03)
    t = turbine("VolturnUS-S", outer_column=5165.3)
    t.cases = [Case(0.01, status="parked")]
    c = Floating(t, panel_settings=dict(panel=4.0), panels=True, **COARSE)
    assert 1 / c.run()["frequency"][0, 5] == pytest.approx(20.4, rel=0.03)
    # columns with panels, pontoons with strips
    d = Floating(t, panel_settings=dict(panel=4.0), panels=["center", "outer"], **COARSE)
    assert len(d.panels.which) == 4 and d.platform.added_mass[2, 2] > 0
    with pytest.raises(ValueError, match="no member"):
        Floating(t, panels="mast", **COARSE)


def as_in_openfast(cases, **options):
    """The VolturnUS-S with a tower that does not twist, and with the tower, the mass of the platform, the drag and the controller of the OpenFAST model; docs/validation.md explains the differences."""
    with open(os.path.join(EXAMPLES, "..", "tests", "data", "openfast_volturnus.json")) as f:
        data = json.load(f)
    sea = data["sea"] | data["near_rated"]
    t = turbine("VolturnUS-S", outer_column=5165.3)
    t.nacelle = rawt.read(os.path.join(EXAMPLES, "IEA-15-240-RWT.yaml"), os.path.join(EXAMPLES, "monopile.yaml")).nacelle
    t.cases = [Case(float(U) or 0.01, turbulence="B" if U != "0" else 0.0, status="operating" if U != "0" else "parked",
                    waves=[Waves(sea[U]["height"], sea[U]["period"])]) for U in cases]
    tower, given = t.tower, data["tower"]
    z = tower.ends[0, 2] + tower.s * (tower.ends[1, 2] - tower.ends[0, 2])
    inner = tower.outer - 2 * tower.t
    line = [np.polyfit(given["height"], given[k], 6) for k in ("mass", "stiffness")]
    tower.rho = np.polyval(line[0], z) / (np.pi / 4 * (tower.outer**2 - inner**2))
    tower.E = np.polyval(line[1], z) / (np.pi / 64 * (tower.outer**4 - inner**4))
    tower.Cd = np.full_like(tower.Cd, data["tower"]["wind_drag"])
    tower.G = 1e3 * np.asarray(tower.G)  # the tower of ElastoDyn does not twist, nor deform in shear
    for k, v in data["control"].items():
        setattr(t.control, k, np.array(v) if isinstance(v, list) else v)
    for m in t.part("platform"):
        m.Cd, m.Cd_axial, m.Cd_end = 0.0 * m.Cd, 0.0 * m.Cd_axial, 0.0 * m.Cd_end
    t.platform_drag = np.array(data["platform"]["quadratic_drag"])
    for x in t.mooring.line_types.values():
        x.update(data["lines"])
    a = Floating(t, n_azimuth=12, damping=data["tower"]["damping"], **options)
    own, P = data["platform"], a.platform
    xx, z = own["inertia_yaw"] / 2, own["center_of_mass"]
    P.moments = np.diag([xx, xx, own["inertia_roll_pitch"] - xx + own["mass"] * z**2, own["mass"]])
    P.moments[2, 3] = P.moments[3, 2] = own["mass"] * z
    P.volume = own["volume"] * np.array([1.0, 0, 0, own["center_of_buoyancy"]])
    a.balance()
    return a, data


@pytest.mark.parametrize("panels", [False, pytest.param(True, marks=needs_panels)])
def test_against_openfast(panels):
    speeds = ["0", "8", "14", "20"]
    a, data = as_in_openfast(speeds, panels=panels)
    r = a.run()
    degrees = np.array([1, 1, 1, 180 / np.pi, 180 / np.pi, 180 / np.pi])
    if panels:
        np.testing.assert_allclose(1 / r["frequency"][0, [5, 3]], [data["free_decay_periods"]["heave"], data["free_decay_periods"]["pitch"]], rtol=0.03)
    for q, U in enumerate(speeds):
        c = data["cases"][U]
        mean, std = r["platform_mean"][q] * degrees, r["platform_std"][q] * degrees
        assert abs(mean[0] - c["motion_mean"][0]) < 1.2 and abs(mean[2] - c["motion_mean"][2]) < 0.08 and abs(mean[4] - c["motion_mean"][4]) < 0.25
        limits = (0.22, 0.08, 0.10) if panels else (0.22, 0.24, 0.11 if U != "0" else 0.47)
        for i, limit in zip((0, 2, 4), limits):
            assert abs(std[i] / c["motion_std"][i] - 1) < limit, (U, i)
        if U != "0":
            x = np.array([r["moment_" + k][q, 0, 1] for k in ("std", "del", "max")]) / 1e6 / c["side_side"][1:]
            assert abs(r["motion_std"][q, 4] * 30 / np.pi / c["rotor_speed_std"] - 1) < 0.12, U
            assert np.all(np.abs(x - 1) < ([0.17, 0.14, 0.30] if panels else [0.15, 0.14, 0.28])), (U, x)
        x = np.array([r["moment_" + k][q, 0, 0] for k in ("mean", "std", "del", "max")]) / 1e6 / c["fore_aft"]
        if panels:
            limits = [0.14, 0.11, 0.19, 0.17]
        else:  # strips miss a part of the loads in waves
            limits = [0.02, 0.35, 0.28, 0.19] if U == "0" else [0.14, 0.08, 0.12, 0.19]
        assert np.all(np.abs(x - 1) < limits), (U, x)
        lines = data["tension"]["cases"][U]
        for k, name, limit in (("mean", "mean", 0.03), ("max", "largest", 0.05), ("std", "std", 0.3)):
            np.testing.assert_allclose(r["tension_" + k][q] / 1e6, lines[name], rtol=limit, err_msg=U + " " + k)


def compare_slow(a, data):
    """Results in waves of 6 m and 10 s without wind over those of OpenFAST with forces of second order."""
    r, c, degrees = a.run(), data["cases"]["0 with second-order forces"], np.array([1, 1, 180 / np.pi])
    mean, std = r["platform_mean"][0, [0, 2, 4]] * degrees, r["platform_std"][0, [0, 2, 4]] * degrees
    moment = np.array([r["moment_" + k][0, 0, 0] for k in ("std", "del", "max")]) / 1e6
    return mean[0] / c["motion_mean"][0], std / np.array(c["motion_std"])[[0, 2, 4]], moment / c["fore_aft"][1:]


@needs_panels
def test_slow_forces_against_openfast():
    """With the table that OpenFAST used too.  Without slow forces the platform moves less than half as far, and the mean offset is missing."""
    a, data = as_in_openfast(["0"], panels=True)
    mean, std, moment = compare_slow(a, data)
    assert mean < 0.25 and std[0] < 0.45 and std[2] < 0.65
    a, data = as_in_openfast(["0"], panels=True, slow_forces=wamit())
    mean, std, moment = compare_slow(a, data)
    np.testing.assert_allclose(mean, 1, atol=0.06)
    np.testing.assert_allclose(std, 1, atol=0.06)
    np.testing.assert_allclose(moment, 1, atol=0.08)


@needs_panels
def test_computed_slow_forces():
    """From slender-body theory and the waves far away, against the table of WAMIT and against OpenFAST."""
    a, data = as_in_openfast(["0"], panels=True, slow_forces=True)
    mean, std, moment = compare_slow(a, data)
    np.testing.assert_allclose(mean, 1, atol=0.08)
    np.testing.assert_allclose(std, 1, atol=0.06)
    np.testing.assert_allclose(moment, 1, atol=0.08)
    own, table, wave = a.states[0]["slow"], wamit(), a.turbine.cases[0].waves[0]
    assert own.mean[0] == pytest.approx(table.mean(wave)[0], rel=0.1)
    f = np.array([0.01, 0.035])  # surge, and pitch
    S, reference = own.spectrum(f), table.spectrum(f, wave)
    np.testing.assert_allclose(np.sqrt(S[0, 0, 0].real / reference[0, 0, 0].real), 1, atol=0.1)
    np.testing.assert_allclose(np.sqrt(S[1, 4, 4].real / reference[1, 4, 4].real), 1, atol=0.1)


@needs_panels
def test_direction_of_slow_forces():
    t = turbine("OC3spar", center_spar=1793.4)
    t.cases = [Case(0.01, status="parked", waves=[Waves(6.0, 10.0, heading=x)]) for x in (0.0, 90.0)] + [Case(0.01, status="parked")]
    options = dict(COARSE, panels=True, panel_settings=dict(panel=5.0, omega=PANELS["panel_settings"]["omega"]))
    a = Floating(t, slow_forces=True, **options)
    x, y = (a.states[q]["slow"].forces[0].table[:, :, 0] for q in (0, 1))
    assert a.states[2]["slow"] is None
    np.testing.assert_allclose(x, np.conj(np.swapaxes(x, 0, 1)), atol=1e-9 * abs(x).max())
    np.testing.assert_allclose(y[..., [1, 2, 3]], x[..., [0, 2, 4]] * [1, 1, -1], atol=0.03 * abs(x).max((0, 1))[[0, 2, 4]].max())
    with pytest.raises(ValueError, match="panels=True"):
        Floating(t, slow_forces=True, **COARSE)


def test_tension_of_lines():
    """At low frequencies the tension follows from the catenary, and in waves from the mass and drag of the line too."""
    t = turbine("VolturnUS-S", outer_column=5165.3)
    t.cases = [Case(14.0, turbulence="B", waves=[Waves(4.0, 9.0)])]
    a = Floating(t, **COARSE)
    r, lines, X = a.run(), a.lines, a.mean[0]
    step = 1e-5
    slope = np.array([(lines.tensions(X + step * e) - lines.tensions(X - step * e)) / (2 * step) for e in np.eye(6)]).T
    still = np.stack([along @ K @ lines.fairlead_motion(i, X) for i in range(3) for K, along in [lines.at_fairlead(i, X)]])
    size = np.abs(slope).max(0)
    np.testing.assert_allclose(still[:, :3], slope[:, :3], atol=1e-5 * size[:3].max())  # rotations about a turned platform differ a little
    np.testing.assert_allclose(still[:, 3:], slope[:, 3:], atol=0.03 * size[3:].max())
    response = a.responses[0]
    unit = np.broadcast_to(np.eye(6) + 0j, (len(response.w), 6, 6))
    moving = response.dynamics_of_lines.tension(unit)
    np.testing.assert_allclose(moving[0].real / size, still / size, atol=0.02)
    at = np.argmin(np.abs(response.f - 0.2))
    assert np.abs(moving[at, 0, 0]) > 3 * np.abs(still[0, 0])
    assert np.all(r["tension_max"] > r["tension_mean"] + 2.5 * r["tension_std"]) and np.all(r["tension_mean"][0] > 1e6)
    b = Floating(t, line_dynamics=False, **COARSE)
    assert np.all(b.run(keep=False)["tension_std"] < r["tension_std"]) and not b.responses
    np.testing.assert_allclose(b.derivatives(("platform_std",))["platform_std", "nacelle"], Floating(t, line_dynamics=False, **COARSE).derivatives(("platform_std",))["platform_std", "nacelle"])
    with pytest.raises(NotImplementedError, match="tension_max"):
        b.derivatives(("tension_max",))


def test_unstable_platform():
    """There is a warning if the controller excites the pitch motion of the platform, here because its feedback has the wrong sign."""
    a, _ = as_in_openfast(["8", "14"])
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*unstable")
        a.run()
    a, _ = as_in_openfast(["14"])
    a.turbine.control.float_kp *= -1
    with pytest.warns(UserWarning, match=r"unstable with this controller: motion near 0\.0[23]"):
        a.run()


def test_close_to_rated_wind():
    """The turbine changes between torque and pitch control while the platform moves.  One linear model for 11 m/s gives 2.3 times the surge and 2.9 times the fatigue of OpenFAST.  Without the
    torque control above rated power the two states give up to 1.4 times the fatigue."""
    speeds = ["10", "11", "12"]
    a, data = as_in_openfast(speeds)
    r = a.run()
    for q, U in enumerate(speeds):
        c, degrees = data["near_rated"][U], np.array([1, 180 / np.pi])
        np.testing.assert_allclose(r["platform_mean"][q, [0, 4]] * degrees, c["mean"], rtol=0.08, err_msg=U)
        std = r["platform_std"][q, [0, 4]] * degrees / c["std"]
        moment = np.array([r["moment_" + k][q, 0, 0] for k in ("mean", "std", "del", "max")]) / 1e6 / c["fore_aft"]
        assert np.all(np.abs(std - 1) < 0.1), (U, std)
        assert np.all((0.97 < moment) & (moment < [1.08, 1.15, 1.2, 1.17])), (U, moment)
        assert abs(r["motion_std"][q, 4] * 30 / np.pi / c["rotor_speed_std"] - 1) < 0.28, U
    # lower limit of the pitch angle in ROSCO's table, and part of the time in OpenFAST with less than 99% of the rated torque although the pitch angle is above this limit
    for U, limit in ((11.0, 3.38), (12.0, 4.61), (14.0, 6.85)):
        assert abs(np.degrees(a.rotor.lowest_pitch(a.rotor.operation(U))) - limit) < 0.05
    shares = [a._together[q][0][1][1].torque_share for q in range(3)]
    np.testing.assert_allclose(shares, [0.48, 0.30, 0.24], atol=0.09)


def test_derivatives_close_to_rated_wind():
    t = turbine("VolturnUS-S", outer_column=5165.3)
    t.cases = [Case(11.0, turbulence="B", waves=[Waves(2.0, 8.0, heading=20.0)])]
    a = Floating(t, **COARSE)
    a.run()
    assert len(a._together) == 1
    analysis = a, OUTPUTS, a.derivatives(OUTPUTS), a.design
    for group in ("diameter", "nacelle", "outer", "mooring_length"):
        test_derivatives(analysis, group)


def test_cases_in_parallel():
    """Exactly the same results and derivatives with several load cases at the same time."""
    res, J = [], []
    for workers in (1, 3):
        t = turbine("VolturnUS-S", outer_column=5165.3)
        t.cases = [Case(U, turbulence="B", waves=[Waves(3.0, 9.0)]) for U in (8.0, 11.0, 16.0)]
        a = Floating(t, workers=workers, **COARSE)
        res.append(a.run(keep=False))
        J.append(a.derivatives(("moment_del", "platform_std")))
    for x, y in (res, J):
        for k in x:
            if k != "operation":
                np.testing.assert_array_equal(x[k], y[k], err_msg=str(k))


def test_same_rotor_in_another_analysis():
    """The states of the rotor come from a similar analysis only if the rotor has the same loads, and the results are exactly the same."""

    def make(like=None, wall=1.0, chord=1.0, top=1.0):
        t = turbine("VolturnUS-S", outer_column=5165.3)
        t.cases = [Case(U, turbulence="B", waves=[Waves(3.0, 9.0)]) for U in (11.0, 16.0)]
        t.tower.t, t.tower.outer, t.rotor.blade.chord = wall * t.tower.t, top * t.tower.outer, chord * t.rotor.blade.chord
        t.control.float_filter = 0.2 * wall
        for m in t.part("platform"):
            m.t = wall * m.t
        return Floating(t, like=like, **COARSE | dict(tower_shadow=True))

    first = make()
    first.run(keep=False)
    for changes, same in ((dict(wall=1.01), True), (dict(chord=1.01), False), (dict(top=1.01), False)):
        a, b = make(like=first, **changes), make(**changes)
        assert (a.rotor is first.rotor) == same
        x, y = a.run(keep=False), b.run(keep=False)
        for k in x:
            if k != "operation":
                np.testing.assert_array_equal(x[k], y[k], err_msg=k)
