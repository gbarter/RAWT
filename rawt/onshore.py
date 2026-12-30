"""Analysis of a turbine on land."""

import numpy as np

from . import statistics, wind
from .aero import RotorModel
from .response import Response, RotorDynamics, frequency_grid
from .tower import TowerModel

INPUTS = ("diameter", "thickness", "nacelle")
BENDING = ("mean", "std", "del", "max")


class Onshore:
    """Response of a turbine on land in its load cases.

    Parameters
    ----------
    turbine : rawt.Turbine
        with load cases, the mass of nacelle and rotor, and the inertia of the rotor
    damping : float
        of the structure, as a fraction of critical damping
    slope : float
        of the S-N curve, for damage equivalent loads
    duration : float
        time (s) for the largest values
    n_elements : int
        of the tower
    frequencies : array_like (Hz), optional
        by default those of the turbine, or `response.frequency_grid()`
    n_azimuth, tower_shadow, multiples
        see `aero.RotorModel`; and the number of multiples of the blade passing frequency for turbulence
    """

    def __init__(self, turbine, damping=0.01, slope=4.0, duration=600.0, n_elements=20, frequencies=None, n_azimuth=36, tower_shadow=True, multiples=3,
                 periodic=True):
        if turbine.support != "onshore":
            raise ValueError("this turbine is not on land: its support is {}".format(turbine.support))
        if not turbine.cases:
            raise ValueError("the turbine has no load cases")
        for c in turbine.cases:
            if c.yaw or c.wind_heading:
                raise ValueError("wind from the side is not implemented yet: yaw and wind_heading must be 0")
        self.turbine, self.damping, self.slope, self.duration = turbine, damping, slope, duration
        self.f = np.asarray(turbine.frequencies if frequencies is None and turbine.frequencies is not None else frequency_grid() if frequencies is None else frequencies, float)
        self.multiples, self.periodic = multiples, periodic
        self.rotor = RotorModel(turbine, n_azimuth, tower_shadow)
        self.operations = [self.rotor.operation(c.wind_speed, c.status) for c in turbine.cases]
        self.hub_loads = [self.rotor.hub_loads(op) for op in self.operations]
        self.sigma = [wind.deviation(c.wind_speed, c.turbulence) for c in turbine.cases]
        self.tower = TowerModel(turbine, [h.mean for h in self.hub_loads], [c.wind_speed for c in turbine.cases], n_elements)
        self._spectra = {}
        self._result = None

    @property
    def heights(self):
        """Heights (m) of the sections for bending moments."""
        return self.tower.z[:-1]

    def _case(self, q):
        op, h = self.operations[q], self.hub_loads[q]

        def spectrum(f):  # does not depend on the tower
            if q not in self._spectra:
                self._spectra[q] = self.rotor.wind_spectrum(f, h, self.sigma[q], self.multiples)
            return self._spectra[q]

        turns = op.Omega / 60 * self.turbine.rotor.n_blades * np.arange(1, len(h.harmonics) + 1)
        lines = h.harmonics if self.periodic else np.zeros_like(h.harmonics)
        return Response(self.tower, q, lambda w: RotorDynamics(self.turbine, h, self.tower.hub, w), self.f, spectrum if self.sigma[q] > 0 else None,
                        (lines, turns), self.sigma[q], self.damping)

    def set(self, diameter=None, thickness=None, nacelle=None):
        """Change the design: outer diameter and wall thickness (m) at the positions of the tower, and nacelle: mass, cg (3), inertia (6)."""
        T = self.tower
        T.set(T.outer if diameter is None else diameter, T.t if thickness is None else thickness, nacelle)
        self._result = None

    def run(self):
        """Results by name.  Arrays have a row for each load case.

        - moment_mean, moment_std, moment_del, moment_max (Nm): bending moments at `heights`, (case, height, 2), about y (fore-aft) and x
          (side-side).  moment_max is the expected largest size during `duration`.
        - motion_std (case, 7): see `Response.MOTIONS`, and acceleration_max (case, 2) at the top (m/s^2)
        - frequency (case, 4): of the tower (Hz)
        - mean: U, Omega, pitch, thrust, torque, power
        """
        if self._result is not None:
            return self._result
        out = {k: [] for k in ("moment_mean", "moment_std", "moment_del", "moment_max", "motion_std", "acceleration_max", "frequency")}
        self._parts = []
        for q in range(len(self.operations)):
            r = self._case(q)
            h, y = r.bending()
            m, s, v = r.moments_of(h)
            hm, ym = r.motions()
            mm, sm, vm = r.moments_of(hm)
            self._parts.append((r, (h, y, v, m), (hm, ym, vm, mm)))
            r.bending_spectrum, r.motion_spectrum = s, sm
            mean = self.tower.mean_moments(q)
            std = np.sqrt(np.maximum(m[0], 0)).reshape(-1, 2)
            out["moment_mean"].append(mean)
            out["moment_std"].append(std)
            out["moment_del"].append(statistics.damage_equivalent(m, self.slope).reshape(-1, 2))
            out["moment_max"].append(np.abs(mean) + std * statistics.peak_factor(m, self.duration).reshape(-1, 2))
            out["motion_std"].append(np.sqrt(np.maximum(mm[0], 0)))
            out["acceleration_max"].append((np.sqrt(np.maximum(mm[0], 0)) * statistics.peak_factor(mm, self.duration))[2:4])
            out["frequency"].append(r.frequencies[:4])
        res = {k: np.array(x) for k, x in out.items()}
        res["operation"] = self.operations
        self.responses = [p[0] for p in self._parts]
        self._result = res
        return res

    def derivatives(self, of=("moment_del", "moment_max", "motion_std"), cases=None):
        """Derivatives {(of, input): array (case, ..., input)} of results of `run`, with inputs diameter, thickness and nacelle."""
        res, T = self.run(), self.tower
        sizes = dict(diameter=len(T.outer), thickness=len(T.t), nacelle=10)
        J = {(o, i): np.zeros(res[o].shape + (n,)) for o in of for i, n in sizes.items()}
        for q in range(len(self.operations)) if cases is None else cases:
            r, (h, y, v, m), (hm, ym, vm, mm) = self._parts[q]

            def fill(o, index, weights, drag):
                d = np.zeros((T.n_cases, T.n))
                d[q] = drag
                for i, x in T.reverse(weights, d).items():
                    J[o, i][(q,) + index] = x

            for o in of:
                kind = o.split("_")[-1]
                if o == "moment_mean":
                    for e in range(T.n):
                        for j, (column, sign) in enumerate(((4, 1.0), (5, -1.0))):
                            w = np.zeros((T.n, 6))
                            w[e, column] = sign
                            fill(o, (e, j), {"case{}.section_forces".format(q): w}, 0.0)
                elif o == "frequency":
                    f = r.frequencies[:4]
                    for i in range(4):
                        p, x = r.Phi[:, i], 1 / (8 * np.pi**2 * f[i])
                        W = np.outer(p, p) * x
                        fill(o, (i,), {"case{}.stiffness".format(q): W, "case{}.mass_matrix".format(q): -W * (2 * np.pi * f[i]) ** 2}, 0.0)
                else:
                    moment = o.startswith("moment")
                    parts, M = ((h, y, v), m) if moment else ((hm, ym, vm), mm)
                    std = np.sqrt(np.maximum(M[0], 0))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        dstd = np.where(std > 0, 0.5 / std, 0.0)
                    seeds = np.zeros_like(M)
                    if kind == "std":
                        seeds[0] = dstd
                    elif kind == "del":
                        seeds = statistics.damage_equivalent(M, self.slope, derivatives=True)[1]
                    else:
                        g, dg = statistics.peak_factor(M, self.duration, derivatives=True)
                        seeds = std * dg
                        seeds[0] += g * dstd
                    if o == "acceleration_max":
                        keep = np.zeros(7, bool)
                        keep[2:4] = True
                        seeds = seeds * keep
                    mean = np.sign(res["moment_mean"][q]).ravel()
                    for k, (weights, drag) in enumerate(r.adjoint(*parts, seeds, moment)):
                        if not weights:
                            continue
                        if o == "moment_max":
                            w = np.zeros((T.n, 6))
                            w[k // 2, 4 + k % 2] = mean[k] * (1.0 if k % 2 == 0 else -1.0)
                            weights["case{}.section_forces".format(q)] = w
                        fill(o, (k // 2, k % 2) if moment else (k - 2,) if o == "acceleration_max" else (k,), weights, drag)
        return J
