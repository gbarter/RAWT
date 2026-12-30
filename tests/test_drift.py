"""Slow forces of the waves of second order."""

import json
import os

import numpy as np
import pytest

from rawt import sea
from rawt.drift import SeaForces, SlowForces
from rawt.turbine import Waves

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def wamit():
    """The forces on the VolturnUS-S from the reference turbine IEA-15-240-RWT."""
    with open(os.path.join(DATA, "wamit_volturnus_slow.json")) as f:
        data = json.load(f)
    n = len(data["omega"])
    x = 1e3 * np.array(data["table"]) @ np.kron(np.eye(3), [[1], [1j]])
    T = np.zeros((n, n, 1, 6), complex)
    i, j = np.tril_indices(n)
    T[j, i, 0, 0::2] = x.conj()
    T[i, j, 0, 0::2] = x
    return SlowForces(data["omega"], [0.0], T)


def test_statistics_against_a_random_sea():
    """Forces summed over all pairs of waves in a time series have the mean and the spectrum of the formulas."""
    rng = np.random.default_rng(0)
    w = np.linspace(0.2, 2.0, 7)
    x = rng.normal(size=(7, 7, 6)) + 1j * rng.normal(size=(7, 7, 6))
    s = np.exp(-((w[:, None] - w) ** 2))[..., None]
    q = SlowForces(w, [0.0], (s * (x + np.conj(np.swapaxes(x, 0, 1))))[:, :, None])
    wave = Waves(4.0, 9.0)
    df, n = 1 / 600, 150
    f = df * np.arange(20, 20 + n)
    B = q._basis(np.clip(2 * np.pi * f, w[0], w[-1]))
    T = np.einsum("fa,abm,gb->fgm", B, q.table[:, :, 0], B)
    amplitude = np.sqrt(2 * sea.spectrum(f, wave) * df)
    F = []
    for _ in range(1500):
        a = amplitude / np.sqrt(2) * (rng.normal(size=n) + 1j * rng.normal(size=n))
        pair = a[:, None] * a.conj()
        F.append([np.trace(T[:, :, m] * pair).real for m in range(6)] + [2 * np.trace(T[:, :, m] * pair, -d) for d in (4, 12, 40) for m in range(6)])
    F = np.array(F)
    mean, S = q.mean(wave), q.spectrum(df * np.array([4, 12, 40, 200]), wave)
    np.testing.assert_allclose(F[:, :6].real.mean(0), mean, atol=0.08 * abs(mean).max())
    for k in range(3):
        y = F[:, 6 + 6 * k:12 + 6 * k]
        C = np.einsum("ra,rb->ab", y, y.conj()) / len(y) / 2 / df
        np.testing.assert_allclose(C, S[k], atol=0.12 * abs(S[k]).max())
    assert not S[3].any()


def test_reading_and_directions(tmp_path):
    q = wamit()
    path, scale = tmp_path / "platform.12d", 1000 * 9.81
    with open(path, "w") as f:
        for i, a in enumerate(q.omega):
            for j, b in enumerate(q.omega[: i + 1]):
                for m in range(6):
                    z = q.table[i, j, 0, m] / scale
                    f.write("{:.8f} {:.8f} 0.0 0.0 {} {:.8E} {:.8E} {:.8E} {:.8E}\n".format(2 * np.pi / a, 2 * np.pi / b, m + 1, abs(z), np.degrees(np.angle(z)), z.real, z.imag))
    r = SlowForces.read(str(path), 1000.0, 9.81)
    np.testing.assert_allclose(r.omega, q.omega, rtol=1e-6)
    np.testing.assert_allclose(r.table, q.table, atol=1e-6 * abs(q.table).max())
    waves = [Waves(3.0, 9.0), Waves(1.0, 12.0)]
    np.testing.assert_allclose(SeaForces([q, q], waves).mean, q.mean(waves[0]) + q.mean(waves[1]))
    with pytest.raises(ValueError, match="heading"):
        q.mean(Waves(3.0, 9.0, heading=30.0))
    with pytest.raises(ValueError, match="shape"):
        SlowForces([0.1, 0.2], [0.0], np.zeros((2, 2, 6)))
