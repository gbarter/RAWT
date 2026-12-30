"""Turbulent wind: spectrum and coherence of IEC 61400-1, and what the blades of a turning rotor see of it.

Only the longitudinal component is used.  The Kaimal model of the standard gives no coherence for the other two, so that they
nearly average out over a rotor.
"""

import numpy as np
from scipy.interpolate import CubicSpline

CLASSES = {"A+": 0.18, "A": 0.16, "B": 0.14, "C": 0.12}


def deviation(U, turbulence):
    """Standard deviation (m/s) of the longitudinal wind, for a turbulence intensity or a class (normal turbulence model)."""
    if isinstance(turbulence, str):
        if turbulence not in CLASSES:
            raise ValueError("unknown turbulence class {}: use {} or an intensity".format(turbulence, ", ".join(CLASSES)))
        return CLASSES[turbulence] * (0.75 * U + 5.6)
    return float(turbulence) * U


def scale(height):
    """Longitudinal turbulence scale parameter (m)."""
    return 0.7 * min(height, 60.0)


def kaimal(f, U, sigma, height):
    """One-sided spectrum ((m/s)^2/Hz) of the longitudinal component at frequencies f (Hz)."""
    x = 8.1 * scale(height) / U
    return 4 * sigma**2 * x / (1 + 6 * np.abs(f) * x) ** (5 / 3)


def coherence(f, distance, U, height):
    """Square root of the coherence: the correlation of the Fourier coefficients at two points."""
    return np.exp(-12 * distance * np.sqrt((f / U) ** 2 + (0.12 / (8.1 * scale(height))) ** 2))


def _coarse(top):
    return np.concatenate(([0.0], np.geomspace(1e-4, top, 90)))


class Interpolated:
    """A smooth function of frequency, from values at a few of them.  Even in f."""

    def __init__(self, f, values):
        self._s = CubicSpline(np.log(f + 1e-3), values, axis=0)

    def __call__(self, f):
        return self._s(np.log(np.abs(f) + 1e-3))


def disk_loads(f, gains, r, blades, turns, U, sigma, height, multiples=4, n_angles=64):
    """Spectrum of the loads at the hub from a turbulent field that the blades of a rotor pass through.

    The wind on a circle of radius r is a sum of harmonics around the circle, which are independent of each other.  A blade that
    turns through harmonic n sees it at a frequency shifted by n times the speed of the rotor.  After the sum over the blades, only shifts
    by multiples of the number of blades remain in the fixed frame.

    Parameters
    ----------
    f : (n_f,) Hz
    gains : complex (3, n_loads, n_r)
        load of one blade for a wind of 1 m/s at each radius (not per length), as a sum over j = -1, 0, 1 of gains[j + 1] exp(i j azimuth)
    turns : float
        speed of the rotor (Hz)
    multiples : int
        highest shift in multiples of the number of blades

    Returns
    -------
    S : complex (n_f, n_loads, n_loads), one-sided, S = E[F F^H]
    """
    r = np.asarray(r)
    a = 2 * np.pi * (np.arange(n_angles) + 0.5) / n_angles
    distance = np.sqrt(np.maximum(r[:, None, None] ** 2 + r[None, :, None] ** 2 - 2 * r[:, None, None] * r[None, :, None] * np.cos(a), 0))
    top = np.max(f) + multiples * blades * turns
    fc = _coarse(top)
    pairs = {(k, j): k * blades - j for k in range(-multiples, multiples + 1) for j in (-1, 0, 1)}
    orders = sorted({abs(n) for n in pairs.values()})
    cosines = np.cos(np.outer(a, orders)) / n_angles
    c = np.array([coherence(x, distance, U, height) @ cosines for x in fc])  # (f, r, r, order)
    S = np.zeros((len(f), gains.shape[1], gains.shape[1]), complex)
    for (k, j), n in pairs.items():
        g = gains[j + 1]
        if not np.any(g):
            continue
        shifted = np.abs(f - k * blades * turns)
        values = np.einsum("ar,frs,bs->fab", g, c[..., orders.index(abs(n))], g.conj(), optimize=True)
        S += Interpolated(fc, values)(shifted) * (blades**2 * kaimal(shifted, U, sigma, height))[:, None, None]
    return S


def line_loads(f, z, U, sigma, height):
    """Spectrum of the wind along a vertical line: (n_f, n_z, n_z).  Loads are products with the gains of each point."""
    d = np.abs(z[:, None] - z[None, :])
    fc = _coarse(np.max(f))
    c = Interpolated(fc, np.array([coherence(x, d, U, height) for x in fc]))(f)
    return c * kaimal(f, U, sigma, height)[:, None, None]
