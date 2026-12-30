"""OpenMDAO components."""

import numpy as np
import openmdao.api as om

from .onshore import Onshore

_UNITS = dict(moment="N*m", acceleration="m/s**2", frequency="Hz", motion=None)


class OnshoreResponse(om.ExplicitComponent):
    """Response of a turbine on land in its load cases, as a function of the tower and the mass on top of it.

    Inputs are the outer diameter and wall thickness (m) at the positions of the tower in the turbine file, and the mass, center of mass and
    inertia of nacelle and rotor.  Outputs are results of `Onshore.run`, with their exact derivatives.  The rotor, its loads and the height of
    the tower are fixed.
    """

    def initialize(self):
        self.options.declare("turbine", desc="rawt.Turbine")
        self.options.declare("outputs", default=("moment_del", "moment_max", "frequency"), desc="names of results")
        self.options.declare("settings", default={}, types=dict, desc="arguments of Onshore")

    def setup(self):
        self.analysis = a = Onshore(self.options["turbine"], **self.options["settings"])
        T, m = a.tower, a.tower.model
        self.add_input("diameter", T.outer, units="m")
        self.add_input("thickness", T.t, units="m")
        x = m.get("point_mass").ravel()
        self.add_input("nacelle_mass", x[0], units="kg")
        self.add_input("nacelle_cg", x[1:4], units="m")
        self.add_input("nacelle_inertia", x[4:], units="kg*m**2")
        res = a.run()
        for o in self.options["outputs"]:
            self.add_output(o, res[o], units=_UNITS[o.split("_")[0]])
        self.declare_partials("*", "*")
        # cases do not depend on each other, but share all inputs: the partials are dense

    def _set(self, inputs):
        n = np.concatenate([inputs["nacelle_" + k].ravel() for k in ("mass", "cg", "inertia")])
        self.analysis.set(inputs["diameter"], inputs["thickness"], n)

    def compute(self, inputs, outputs):
        self._set(inputs)
        res = self.analysis.run()
        for o in self.options["outputs"]:
            outputs[o] = res[o]

    def compute_partials(self, inputs, partials):
        T, x = self.analysis.tower, inputs
        if not (np.array_equal(T.outer, x["diameter"]) and np.array_equal(T.t, x["thickness"])):
            self._set(inputs)
        J = self.analysis.derivatives(self.options["outputs"])
        for o in self.options["outputs"]:
            for i in ("diameter", "thickness"):
                partials[o, i] = J[o, i].reshape(-1, J[o, i].shape[-1])
            d = J[o, "nacelle"].reshape(-1, 10)
            partials[o, "nacelle_mass"], partials[o, "nacelle_cg"], partials[o, "nacelle_inertia"] = d[:, :1], d[:, 1:4], d[:, 4:]


class TowerMass(om.ExplicitComponent):
    """Mass (kg) of the tower."""

    def initialize(self):
        self.options.declare("turbine", desc="rawt.Turbine")

    def setup(self):
        m = self.options["turbine"].tower
        self.add_input("diameter", m.outer, units="m")
        self.add_input("thickness", m.t, units="m")
        self.add_output("tower_mass", m.mass(), units="kg")
        self.declare_partials("*", "*")
        s = m.s
        mid = np.zeros((len(s) - 1, len(s)))
        i = np.arange(len(s) - 1)
        mid[i, i] = mid[i, i + 1] = 0.5
        w = np.diff(s) * m.length * (mid @ m.rho) / 6
        # Simpson's rule for the area, which is exact
        self._points = [(np.eye(len(s))[:-1], w), (np.eye(len(s))[1:], w), (mid, 4 * w)]

    def compute(self, inputs, outputs):
        D, t = inputs["diameter"], inputs["thickness"]
        outputs["tower_mass"] = sum(np.sum(w * np.pi * (P @ t) * (P @ D - P @ t)) for P, w in self._points)

    def compute_partials(self, inputs, partials):
        D, t = inputs["diameter"], inputs["thickness"]
        partials["tower_mass", "diameter"] = sum((w * np.pi * (P @ t)) @ P for P, w in self._points)
        partials["tower_mass", "thickness"] = sum((w * np.pi * (P @ D - 2 * (P @ t))) @ P for P, w in self._points)


class TowerStress(om.ExplicitComponent):
    """Bending stress in the wall at the sections of the tower, from moments of `OnshoreResponse`.

    - stress_max (case, height) from the largest moments fore-aft and side-side, which are taken to act together
    - stress_range (height, 2): stress range of constant amplitude with the damage of all cases together, each case weighted with the
      fraction of time given by the option `probability`
    """

    def initialize(self):
        self.options.declare("tower", desc="the TowerModel, `OnshoreResponse.analysis.tower` or `Onshore.tower`")
        self.options.declare("probability", desc="fraction of time in each load case")
        self.options.declare("slope", default=4.0, desc="of the S-N curve; must be that of the damage equivalent moments")

    def setup(self):
        T, p = self.options["tower"], np.asarray(self.options["probability"], float)
        n, q = T.n, len(p)
        if q != T.n_cases:
            raise ValueError("probability must have a value for each of the {} load cases".format(T.n_cases))
        self.add_input("diameter", T.outer, units="m")
        self.add_input("thickness", T.t, units="m")
        self.add_input("moment_max", np.ones((q, n, 2)), units="N*m")
        self.add_input("moment_del", np.ones((q, n, 2)), units="N*m")
        self.add_output("stress_max", np.ones((q, n)), units="Pa")
        self.add_output("stress_range", np.ones((n, 2)), units="Pa")
        self.declare_partials("*", ["diameter", "thickness"])
        i = np.arange(2 * q * n)
        self.declare_partials("stress_max", "moment_max", rows=i // 2, cols=i)
        self.declare_partials("stress_range", "moment_del", rows=i % (2 * n), cols=i)

    def _modulus(self, D, t):
        d = D - 2 * t
        W = np.pi / 32 * (D**4 - d**4) / D
        return W, np.pi / 32 * (3 * D**2 + d**4 / D**2 - 4 * d**3 / D), np.pi / 4 * d**3 / D

    def _range(self, M):
        """Moment with the damage of all cases, and its derivatives with respect to those of the cases."""
        p, k = np.asarray(self.options["probability"], float)[:, None, None], self.options["slope"]
        total = np.sum(p * M**k, 0) ** (1 / k)
        return total, p * M ** (k - 1) * np.where(total > 0, total, 1.0) ** (1 - k)

    def compute(self, inputs, outputs):
        P = self.options["tower"].P0
        W = self._modulus(P @ inputs["diameter"], P @ inputs["thickness"])[0]
        outputs["stress_max"] = np.hypot(*np.moveaxis(inputs["moment_max"], 2, 0)) / W
        outputs["stress_range"] = self._range(inputs["moment_del"])[0] / W[:, None]

    def compute_partials(self, inputs, partials):
        P, M = self.options["tower"].P0, inputs["moment_max"]
        W, W_D, W_t = self._modulus(P @ inputs["diameter"], P @ inputs["thickness"])
        both = np.hypot(M[..., 0], M[..., 1])
        total, d = self._range(inputs["moment_del"])
        for name, slope in (("diameter", W_D), ("thickness", W_t)):
            S = (-slope / W**2)[:, None] * P
            partials["stress_max", name] = (both[..., None] * S).reshape(-1, P.shape[1])
            partials["stress_range", name] = (total[..., None] * S[:, None, :]).reshape(-1, P.shape[1])
        partials["stress_max", "moment_max"] = (M / (np.where(both > 0, both, 1.0) * W)[..., None]).ravel()
        partials["stress_range", "moment_del"] = (d / W[:, None]).ravel()
