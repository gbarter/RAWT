"""Both input formats, against known values, RAFT's own results and each other."""

from pathlib import Path

import numpy as np
import pytest
import yaml

import rawt
from rawt.inputs import common
from rawt.inputs.common import blade_polars, read_frequencies

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


def read(name, options=None, **settings):
    return rawt.read(EXAMPLES / name, options, **settings)


@pytest.fixture(scope="module")
def raft15():
    return read("VolturnUS-S.yaml")


@pytest.fixture(scope="module")
def windio15():
    return read("IEA-15-240-RWT_VolturnUS-S.yaml", dict(site=dict(depth=200.0)))


def operate(t, U, Omega, pitch, **fit):
    """The default is a cubic spline through all points of the airfoil tables."""
    ccblade = pytest.importorskip("ccblade")
    r, b = t.rotor, t.rotor.blade
    fit = fit or dict(smoothing=(0.0, 0.0, 0.0))
    airfoils = [ccblade.Airfoil(b.alpha, cl, cd, cm, Re=b.Re, **fit) for cl, cd, cm in zip(b.cl, b.cd, b.cm)]
    rotor = ccblade.Rotor(b.r, b.chord, b.twist, airfoils, b.Rhub, b.Rtip, r.n_blades, precurve=b.precurve,
                          precurve_tip=b.precurve_tip, presweep=b.presweep, presweep_tip=b.presweep_tip, precone=r.precone,
                          tilt=r.tilt, hub_height=r.hub_height, shear=t.site.shear, rho=t.site.rho_air, n_sector=4)
    return rotor.evaluate(U, Omega, pitch, coefficients=True)


# ---- RAFT ----
@pytest.mark.parametrize("name, tower, top, hub", [
    # tower mass, height of the end of the shaft, and hub, all from RAFT
    ("OC3spar.yaml", 249645.56, 89.564, -4.981),
    ("VolturnUS-S.yaml", 1249911.76, 148.742, -11.965),
])
def test_same_as_raft(name, tower, top, hub):
    t = read(name)
    assert t.support == "floating"
    assert t.tower.mass() == pytest.approx(tower, rel=2e-3)
    assert t.tower.ends[1, 2] + t.nacelle.cg[2] == pytest.approx(top, abs=2e-3)
    assert -t.rotor.overhang == pytest.approx(hub, abs=2e-3)


@pytest.mark.parametrize("name, P, T, op", [("OC3spar.yaml", 3549168.8292, 583251.0863, (11.46, 0.0)),
                                            ("VolturnUS-S.yaml", 12466949.3051, 1938888.9349, (7.1619770025839795, 1.4337209302325582))])
def test_rotor_of_raft_exactly(monkeypatch, name, P, T, op):
    """RAFT's angles of attack, smoothing and stations, which end at the last row of the geometry instead of the tip."""
    grid = np.concatenate((np.linspace(-180, -30, 51), np.linspace(-30, 30, 100), np.linspace(30, 180, 51)))
    monkeypatch.setattr(common, "ALPHA", np.unique(grid))
    t = read(name)
    b, table = t.rotor.blade, np.array(yaml.safe_load((EXAMPLES / name).read_text())["turbine"]["blade"]["geometry"])
    b.r = b.Rhub + (np.arange(20) + 0.5) / 20 * (table[-1, 0] - b.Rhub)
    b.chord, b.twist, b.precurve, b.presweep = (np.interp(b.r, table[:, 0], y) for y in table[:, 1:].T)
    out = operate(t, 10.0, *op, fit="smooth")
    assert out.P == pytest.approx(P, rel=1e-6)
    assert out["T"] == pytest.approx(T, rel=1e-6)


def test_raft_members(raft15):
    by_name = {m.name: m for m in raft15.members}
    assert len(raft15.part("platform")) == 10
    np.testing.assert_allclose(np.hypot(*by_name["outer_column1"].ends[0, :2]), 51.75, atol=1e-9)
    pontoon = by_name["pontoon1"]
    assert not pontoon.circular and pontoon.outer.shape == pontoon.Cd.shape == (len(pontoon.s), 2)
    fill = [f for m in raft15.members for f in m.ballast]
    assert fill and all(0 <= a < b <= 1 and rho > 1000 for a, b, rho in fill)
    assert not any(m.panels for m in raft15.members)  # potModMaster 1: strip theory only


def test_raft_other_values(raft15):
    assert raft15.site.depth == 200 and raft15.site.shear == 0.12
    c, w = raft15.cases[0], raft15.cases[0].waves[0]
    assert (c.wind_speed, c.turbulence, c.status) == (12, 0.01, "operating")
    assert (w.height, w.period, w.spectrum, w.gamma) == (8.5, 13.1, "JONSWAP", None)
    np.testing.assert_allclose(raft15.frequencies, 0.005 * np.arange(1, 81))
    assert raft15.control.float_kp == -9.35 and raft15.control.pitch_angle[0] == pytest.approx(3.4491, abs=1e-3)
    assert len(raft15.mooring.lines) == 3 and raft15.mooring.line_types["chain"]["stiffness"] == 3270e6
    assert raft15.rotor.inertia == 318628138.0


def spar():
    return yaml.safe_load((EXAMPLES / "OC3spar.yaml").read_text())


def test_raft_cases():
    d = spar()
    d["cases"]["keys"] = ["wind_speed", "turbulence", "wave_spectrum", "wave_height", "wave_period", "wave_heading"]
    d["cases"]["data"] = [[12, "IB_NTM", "JONSWAP", [2.0, 1.0], [9.0, 14.0], [0, 60]], [8, 0.1, "still", 0, 0, 0]]
    first, second = rawt.read(d).cases
    assert first.turbulence == "B" and second.waves == []
    assert [(w.height, w.period, w.heading) for w in first.waves] == [(2, 9, 0), (1, 14, 60)]


def test_raft_coefficients():
    d = spar()
    d["platform"]["members"][0].update(Cd=[0.7, 0.9], Ca=[1.0, 1.1, 1.2, 1.3])
    d["platform"]["potModMaster"] = 2
    m = rawt.read(d).part("platform")[0]
    np.testing.assert_array_equal(m.Cd[2], [0.7, 0.9])  # two directions
    np.testing.assert_array_equal(m.Ca[2], [1.2, 1.2])  # four positions
    assert m.panels


def test_raft_single_turbines_only():
    d = spar()
    d["array"] = dict(keys=["x"], data=[[0], [1000]])
    with pytest.raises(ValueError, match="single turbines"):
        rawt.read(d)
    d = spar()
    d["turbine"]["nrotors"] = 2
    with pytest.raises(ValueError, match="one rotor"):
        rawt.read(d)


# ---- windIO ----
def test_onshore():
    t = read("IEA-3.4-130-RWT.yaml", EXAMPLES / "onshore.yaml")
    assert t.support == "onshore" and t.site.depth is None and t.monopile is None
    assert t.tower.length == pytest.approx(107.56, abs=0.05)
    assert t.tower.rho[0] == pytest.approx(8500 * 1.07)
    assert t.rotor.blade.Rtip == pytest.approx(65.0, abs=0.01)
    # the ROSCO file of this turbine has the same gains in SI units
    c = t.control
    assert c.pitch_kp[0] == pytest.approx(-0.007060, rel=1e-6) and c.pitch_ki[0] == pytest.approx(-0.000743, rel=1e-6)
    assert c.torque_kp == pytest.approx(-961.51861, rel=1e-6) and c.torque_ki == pytest.approx(-122.25273, rel=1e-6)
    assert len(t.cases) == 3 and t.cases[2].status == "parked" and t.cases[0].turbulence == "A"
    assert t.nacelle.mass == pytest.approx(1.706e5, rel=1e-3) and t.frequencies[-1] == pytest.approx(1.0)
    out = operate(t, 8.0, 8.0 * 8.0175 / t.rotor.blade.Rtip * 30 / np.pi, 0.0)
    assert 0.44 < out.CP < 0.5


def test_monopile():
    t = read("IEA-15-240-RWT.yaml", EXAMPLES / "monopile.yaml")
    assert t.support == "monopile" and t.site.depth == 30 and t.site.soil_shear_modulus == 140e6
    pile = t.monopile
    assert (pile.ends[0, 2], pile.ends[1, 2]) == (-75, 15) and pile.diffraction
    np.testing.assert_allclose(pile.Cd, 0.8)
    np.testing.assert_allclose(t.tower.ends[0], pile.ends[1])
    assert t.transition_mass == 1e5
    assert t.cases[1].waves[0].heading == 30
    with pytest.raises(ValueError, match="water depth"):
        read("IEA-15-240-RWT.yaml")


def test_same_turbine_in_both_formats(raft15, windio15):
    """The design changed a little between the files; signs and units must agree."""
    a, b = raft15, windio15
    assert b.support == "floating" and len(b.mooring.lines) == 3
    assert b.rotor.blade.Rtip == pytest.approx(a.rotor.blade.Rtip, rel=1e-3)
    assert b.rotor.precone == a.rotor.precone == 4 and b.rotor.tilt == a.rotor.tilt == 6
    assert b.rotor.upwind and a.rotor.upwind
    assert b.rotor.overhang == pytest.approx(a.rotor.overhang, rel=0.01)
    x = np.linspace(20, 115, 9)
    for k, tol in (("chord", 0.15), ("twist", 1.5), ("precurve", 0.3)):
        np.testing.assert_allclose(*(np.interp(x, t.rotor.blade.r, getattr(t.rotor.blade, k)) for t in (a, b)), atol=tol)
    p, q = operate(a, 9.0, 6.4458, 0.0), operate(b, 9.0, 6.4458, 0.0)
    assert q.P == pytest.approx(p.P, rel=0.05) and q["T"] == pytest.approx(p["T"], rel=0.05)
    assert b.control.torque_kp == pytest.approx(a.control.torque_kp, rel=0.1)
    assert b.control.pitch_kp[0] == pytest.approx(a.control.pitch_kp[0], rel=0.3)
    for t in (a, b):
        assert min(m.ends[:, 2].min() for m in t.part("platform")) == -20
    fairleads = [sorted(np.hypot(*p["location"][:2]) for p in t.mooring.points if p["type"] == "vessel") for t in (a, b)]
    np.testing.assert_allclose(*fairleads, atol=6.5)  # on the axis of the columns, or on their outside


# ---- shared parts ----
def test_member_mass():
    n = np.ones(2)
    ends = np.array([[0, 0, 0], [0, 0, 10.0]])
    m = rawt.Member("cone", "tower", ends, np.array([0, 1.0]), np.array([4.0, 2.0]), np.array([0.05, 0.03]), 2e11 * n, 8e10 * n, 7850 * n,
                    np.ones((2, 2)), np.ones((2, 2)))
    s = np.linspace(0, 1, 20001)
    D, t = 4 - 2 * s, 0.05 - 0.02 * s
    assert m.mass() == pytest.approx(7850 * 10 * np.trapezoid(np.pi * t * (D - t), s), rel=1e-7)


def test_polars_at_airfoils():
    a = np.linspace(-180, 180, 73)

    def curve(k):
        return a, k * np.sin(2 * np.radians(a)), 0.01 * k + 0 * a, 0 * a

    tables = dict(thick=(0.4, np.array([1e6]), [curve(1.0)]), thin=(0.2, np.array([1e6, 1e7]), [curve(2.0), curve(3.0)]))
    alpha, Re, cl, cd, cm = blade_polars([0.0, 1.0], ["thick", "thin"], tables, np.array([0.0, 1.0]))
    assert cl.shape == (2, len(alpha), 2)
    np.testing.assert_allclose(cd[:, 0, :], [[0.01, 0.01], [0.02, 0.03]])


def test_frequencies():
    np.testing.assert_allclose(read_frequencies(dict(min=0.1, max=0.5)), [0.1, 0.2, 0.3, 0.4, 0.5])
    np.testing.assert_allclose(read_frequencies(dict(min=0.1, max=0.2, step=0.05)), [0.1, 0.15, 0.2])
    np.testing.assert_allclose(read_frequencies([0.1, 0.3]), [0.1, 0.3])


@pytest.mark.parametrize("options", [dict(sites={}), dict(site=dict(deep=3)), dict(cases=[dict(wind_speed=3, wind=2)])])
def test_wrong_options(options):
    with pytest.raises(ValueError, match="unknown"):
        read("OC3spar.yaml", options)


def test_wrong_file():
    with pytest.raises(ValueError, match="neither"):
        rawt.read(dict(name="x"))


def test_print(raft15):
    assert "floating" in str(raft15) and "991 t" in str(raft15)
