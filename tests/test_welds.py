"""Fatigue of welds with the S-N curves of DNVGL-RP-C203."""
import numpy as np
import pytest
from scipy.special import gamma, gammainc, gammaincc

from rawt import statistics, welds
from rawt.welds import Curve

MOMENTS = np.array([[2.0, 0.6, 0.3, 0.12], [1.0, 0.3, 0.2, 0.2], [0.5, 0.2, 0.15, 0.3]]).T * 1e14  # of a stress, Pa^2 Hz^n


def test_curves():
    """Strength for 2 and for 10 or 1 million cycles, and the tables below the knee."""
    for detail, category in (("B1", 160), ("C", 125), ("C1", 112), ("D", 90), ("E", 80), ("F", 71), ("W3", 36)):  # MPa, EN 1993-1-9
        c = Curve.dnv(detail)
        assert abs((c.a1 / 2e6) ** (1 / c.m1) / 1e6 / category - 1) < 0.02
    for detail, row in welds.TABLE.items():
        for where, cycles in (("air", 1e7), ("seawater", 1e6)):
            c = Curve.dnv(detail, where)
            np.testing.assert_allclose([c.a1 / c.knee**c.m1, c.a2 / c.knee**c.m2], cycles)
            assert abs(np.log10(c.a2) - 30 - row[2]) < 0.004
        c = Curve.dnv(detail, "corrosion")
        assert c.a1 == c.a2 and c.m1 == c.m2 == 3
    np.testing.assert_allclose(Curve.dnv("D").size_factor(np.array([0.02, 0.05])), [1, 2**0.2])
    with pytest.raises(ValueError):
        Curve.dnv("D", "water")


def test_narrow_band():
    """The closed form of DNV for a Rayleigh distribution, equation (F.12-7)."""
    c, f0 = Curve.dnv("D"), 0.3
    for std in (3e6, 1e7, 4e7):
        m = std**2 * f0 ** np.array(statistics.ORDERS)
        s, x = 2 * np.sqrt(2) * std, (c.knee / (2 * np.sqrt(2) * std)) ** 2
        high = s**c.m1 / c.a1 * gamma(1 + c.m1 / 2) * gammaincc(1 + c.m1 / 2, x)
        low = s**c.m2 / c.a2 * gamma(1 + c.m2 / 2) * gammainc(1 + c.m2 / 2, x)
        np.testing.assert_allclose(c.damage(m), f0 * (high + low), rtol=1e-10)


def test_damage_by_integration():
    """Dirlik's distribution with numbers, for stresses on both sides of the knee."""
    c = Curve.dnv("E", "seawater")
    for factor in (0.5, 3.0, 20.0):
        m = MOMENTS * factor
        peaks, D1, Q, D2, R, D3 = statistics._shape(m)
        z = np.linspace(0, 60, 600001)[:, None]
        p = D1 / Q * np.exp(-z / Q) + D2 * z / R**2 * np.exp(-(z**2) / (2 * R**2)) + D3 * z * np.exp(-(z**2) / 2)
        S = 2 * np.sqrt(m[0]) * z
        with np.errstate(divide="ignore"):
            y = p * np.where(S > c.knee, S**c.m1 / c.a1, S**c.m2 / c.a2)
        np.testing.assert_allclose(c.damage(m), peaks * np.trapezoid(y, z[:, 0], axis=0), rtol=1e-6)


def test_one_slope():
    """Without a second slope it is the same as the damage equivalent range."""
    c, T = Curve(1e36, 4.0, 1e36, 4.0, 5e7), 1e8
    expected = (T / 1e36) ** 0.25 * statistics.damage_equivalent(MOMENTS, 4.0)
    np.testing.assert_allclose(c.utilization(MOMENTS[:, None], [T]), expected, rtol=1e-10)


def test_utilization():
    c, seconds = Curve.dnv("D"), np.array([3e8, 2e8, 1e8])
    m = MOMENTS[:, :, None] * np.array([1e-3, 0.1, 1.0, 10.0, 1e3, 0.0])
    u, by_m, by_s = c.utilization(m, seconds, derivatives=True)
    assert u[-1] == 0 and not np.any(by_m[..., -1])
    np.testing.assert_allclose(seconds @ c.damage(m[..., :-1] / u[:-1] ** 2), 1.0, rtol=1e-10)
    np.testing.assert_allclose(c.utilization(4 * m, seconds), 2 * u, rtol=1e-10)  # proportional to the stress
    dm, ds = m * np.cos(np.arange(m.size)).reshape(m.shape), seconds * [0.3, -0.5, 1.0]
    h = 1e-5
    fd = (c.utilization(m + h * dm, seconds + h * ds) - c.utilization(m - h * dm, seconds - h * ds)) / (2 * h)
    np.testing.assert_allclose(np.sum(by_m * dm, axis=(0, 1)) + np.sum(by_s * ds[:, None], axis=0), fd, rtol=1e-7)


def test_stress_concentrations():
    """By hand for a wall of 40 mm next to one of 50 mm in a tube of 8 m, and for a kink of half a degree."""
    b = 1.5 - 1 / np.log10(200) + 3 / np.log10(200) ** 2
    share = 1 / (1 + 1.25**b)
    by_hand = 1 + 6 * 5 / 40 * share * np.exp(-1.82 * 40 / np.sqrt(8000 * 40) * share)
    np.testing.assert_allclose(welds.wall_factor(8.0, np.array([0.04, 0.05]), np.array([0.05, 0.04])), [by_hand, 1.0], rtol=0.002)
    np.testing.assert_allclose(welds.wall_factor(8.0, 0.04, 0.04), 1.0, rtol=0.01)
    np.testing.assert_allclose(welds.wall_factor(8.0, 0.04, 0.04, 0.1), 1 + 3 * 0.05, rtol=0.01)
    kink = np.tan(np.radians(0.5))
    np.testing.assert_allclose(welds.cone_factor(8.0, 0.04, 0.05, -kink), 1 + 0.6 * np.sqrt(8 * 0.09) / 0.04 * kink, rtol=0.001)
