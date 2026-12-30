"""Beam model of a tower on land with the mass of the nacelle and rotor on top."""

import numpy as np

from .aero import cross_matrix

PROPERTIES = 9  # A, Asy, Asz, J, Iy, Iz, E, G, rho


def tube_section(D, t, E, G, rho):
    """Properties of thin or thick tubes in the order of gradframe.  Also for complex numbers."""
    ro, ri = D / 2, D / 2 - t
    A, I = np.pi * (ro**2 - ri**2), np.pi / 4 * (ro**4 - ri**4)
    r = ri / ro
    As = A / (0.54414 + 2.97294 * r - 1.51899 * r**2)
    one = np.ones_like(A)
    return np.stack([A, As, As, 2 * I, I, I, E * one, G * one, rho * one], axis=-1)


def interpolation(s, x):
    """Matrix of linear interpolation from positions s, which may repeat at steps, to x."""
    P = np.zeros((len(x), len(s)))
    for i, y in enumerate(x):
        j = int(np.clip(np.searchsorted(s, y, side="right") - 1, 0, len(s) - 2))
        while j > 0 and s[j + 1] == s[j]:
            j -= 1
        a = (y - s[j]) / (s[j + 1] - s[j])
        P[i, j], P[i, j + 1] = 1 - a, a
    return P


class TowerModel:
    """Finite element model with one static load case for each operating condition.

    Parameters
    ----------
    turbine : rawt.Turbine
    loads : list of (6,) arrays
        mean loads at the hub in each condition
    wind : list of float
        wind speed at hub height for the drag of the tower
    n_elements : int
        at least; there are nodes at all positions where properties are given
    """

    def __init__(self, turbine, loads, wind, n_elements=20):
        import gradframe

        if turbine.tower is None or turbine.nacelle is None or turbine.rotor is None:
            raise ValueError("the model needs a tower, a rotor and the mass of the nacelle and rotor (option rna)")
        self.turbine, m, site = turbine, turbine.tower, turbine.site
        self.member = m
        fixed = np.unique(m.s)
        parts = np.maximum(1, np.ceil(np.diff(fixed) * n_elements - 1e-9).astype(int))
        s = np.concatenate([np.linspace(a, b, k + 1)[:-1] for a, b, k in zip(fixed[:-1], fixed[1:], parts)] + [[fixed[-1]]])
        self.s, mid = s, 0.5 * (s[1:] + s[:-1])
        self.n = len(mid)
        self.P = interpolation(m.s, mid)  # from given positions to elements
        # at the lower end of each element, for stresses
        self.P0 = interpolation(m.s, s[:-1])
        xyz = m.ends[0] + np.outer(s, m.ends[1] - m.ends[0])
        self.z, self.length = xyz[:, 2], np.diff(s) * m.length
        self.E, self.G, self.rho = self.P @ m.E, self.P @ m.G, self.P @ m.rho
        self.Cd = self.P @ m.Cd[:, 0]
        r = turbine.rotor
        self.arm = np.array([-r.overhang if r.upwind else r.overhang, 0.0, r.hub_height - self.z[-1]])
        self.hub = np.block([[np.eye(3), np.zeros((3, 3))], [cross_matrix(self.arm), np.eye(3)]])  # loads at the hub -> at the top
        height = np.maximum(0.5 * (self.z[1:] + self.z[:-1]) - self.z[0], 1e-3) / (r.hub_height - self.z[0])
        self.U = np.outer(np.asarray(wind, float), height**site.shear)  # (case, element)
        f = gradframe.Frame.line(xyz)
        f.set_sections(**dict(zip(("A", "Asy", "Asz", "J", "Iy", "Iz", "E", "G", "rho"), self.section(m.outer, m.t).T)))
        if site.foundation is None:
            f.fix(0)
        else:
            f.add_node_matrix(0, K=site.foundation)
        a = turbine.nacelle
        f.add_mass(self.n, a.mass, a.cg, a.inertia)
        for q, load in enumerate(loads):
            c = f.add_case(gravity=(0, 0, -site.gravity), geometric=True)
            top = self.hub @ load
            c.add_node_force(self.n, top[:3], top[3:])
            for e in range(self.n):
                c.add_dist_load(e, np.zeros(3))
        self.model = f.build(stations=(0.0,))
        self.n_cases = len(loads)
        self.free = np.flatnonzero(~self.model.fixed.ravel())
        self.set(m.outer, m.t)

    def section(self, outer, t):
        return tube_section(self.P @ outer, self.P @ t, self.E, self.G, self.rho)

    def drag(self):
        """Change of the drag of each element (N/m) per m/s of wind: (case, element)."""
        return self.turbine.site.rho_air * self.Cd * self.D * self.U

    def set(self, outer, t, nacelle=None):
        """Change the design: diameter and wall thickness at the positions of the member, and the 10 values of the nacelle."""
        self.outer, self.t = np.array(outer, float), np.array(t, float)
        self.D = self.P @ self.outer
        self.model.set("section", self.section(self.outer, self.t))
        if nacelle is not None:
            self.model.set("point_mass", np.reshape(nacelle, (1, 10)))
        d = self.drag()
        for q in range(self.n_cases):
            w = self.model.get("case{}.dist_load".format(q))
            w[:, 2] = w[:, 5] = 0.5 * d[q] * self.U[q]
            self.model.set("case{}.dist_load".format(q), w)

    def mean_moments(self, case):
        """Static bending moments (Nm) about y and x at the lower end of each element: (element, 2)."""
        f = self.model.static(case).section_forces[:, 0]
        return np.stack((f[:, 4], -f[:, 5]), axis=1)

    def frequencies(self, n=6, case=0):
        return self.model.modes(n, case=case)

    def reverse(self, weights, drag=None):
        """Derivatives with respect to diameter, thickness and nacelle, from weights of results of gradframe.

        drag: (case, element) weights of `drag()`, for effects outside of gradframe.
        """
        names = ["section", "point_mass"] + ["case{}.dist_load".format(q) for q in range(self.n_cases)]
        g = self.model.reverse(weights, names) if weights else {k: np.zeros(self.model.inputs[k]) for k in names}
        D, t = self.D, self.P @ self.t
        by_D = tube_section(D + 1e-30j, t + 0j, self.E, self.G, self.rho).imag / 1e-30
        by_t = tube_section(D + 0j, t + 1e-30j, self.E, self.G, self.rho).imag / 1e-30
        dD, dt = np.sum(g["section"] * by_D, axis=1), np.sum(g["section"] * by_t, axis=1)
        slope = self.turbine.site.rho_air * self.Cd * self.U  # of drag() with diameter
        for q in range(self.n_cases):
            w = g["case{}.dist_load".format(q)]
            dD = dD + (w[:, 2] + w[:, 5]) * 0.5 * slope[q] * self.U[q]
        if drag is not None:
            dD = dD + np.sum(drag * slope, axis=0)
        return {"diameter": dD @ self.P, "thickness": dt @ self.P, "nacelle": g["point_mass"].ravel()}
