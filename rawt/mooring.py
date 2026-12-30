"""Mooring lines at rest: elastic catenaries, with a part on the sea floor if they are long enough, and without friction there.

Lines go from an anchor to a point on the platform.  A line is described by its horizontal span and its rise from anchor to fairlead, and by
the horizontal and vertical force at the fairlead.  The equations are those of Jonkman (2007), as in MAP and MoorPy.
"""

import numpy as np

from .aero import cross_matrix


def rotation(v):
    """Rotation matrix for a rotation vector.  Also for complex numbers."""
    a2 = v @ v
    c = cross_matrix(v)
    if abs(a2) < 1e-8:
        a, b = 1 - a2 / 6 + a2**2 / 120, 0.5 - a2 / 24 + a2**2 / 720
    else:
        w = np.sqrt(a2)
        a, b = np.sin(w) / w, (1 - np.cos(w)) / a2
    return np.eye(3) + a * c + b * c @ c


def profile(H, V, L, w, EA):
    """Span and rise of a line for the forces at its upper end, and their derivatives with respect to (H, V, L, w, EA)."""
    asinh, root = np.arcsinh, lambda y: np.sqrt(1 + y**2)
    a = V / H
    if np.real(V) >= np.real(w * L):  # all of the line hangs
        b = (V - w * L) / H
        x = H / w * (asinh(a) - asinh(b)) + H * L / EA
        z = H / w * (root(a) - root(b)) + (V * L - 0.5 * w * L**2) / EA
        ra, rb = root(a), root(b)
        xH = (asinh(a) - asinh(b)) / w - (a / ra - b / rb) / w + L / EA
        xV = (1 / ra - 1 / rb) / w + 0 * a
        xL = 1 / rb + H / EA
        xw = -H / w**2 * (asinh(a) - asinh(b)) + L / (w * rb)
        xE = -H * L / EA**2
        zH = (ra - rb) / w - (a**2 / ra - b**2 / rb) / w
        zV = (a / ra - b / rb) / w + L / EA
        zL = b / rb + (V - w * L) / EA
        zw = -H / w**2 * (ra - rb) + L * b / (w * rb) - 0.5 * L**2 / EA
        zE = -(V * L - 0.5 * w * L**2) / EA**2
    else:  # the lower part lies on the sea floor
        ra = root(a)
        x = L - V / w + H / w * asinh(a) + H * L / EA
        z = H / w * (ra - 1) + V**2 / (2 * EA * w)
        xH = asinh(a) / w - a / (ra * w) + L / EA
        xV = -1 / w + 1 / (ra * w)
        xL = 1 + H / EA
        xw = V / w**2 - H / w**2 * asinh(a)
        xE = -H * L / EA**2
        zH = (ra - 1) / w - a**2 / (ra * w)
        zV = a / (ra * w) + V / (EA * w)
        zL = 0 * a
        zw = -H / w**2 * (ra - 1) - V**2 / (2 * EA * w**2)
        zE = -(V**2) / (2 * EA**2 * w)
    return np.array([x, z]), np.array([[xH, xV, xL, xw, xE], [zH, zV, zL, zw, zE]])


def catenary(span, rise, L, w, EA, start=None):
    """Forces (H, V) at the upper end for a given span and rise, by Newton's method."""
    span, rise, L, w, EA = (float(np.real(y)) for y in (span, rise, L, w, EA))
    if w <= 0 or span <= 0 or rise <= 0:
        raise ValueError("lines must be heavier than water, and go upwards from the anchor")
    if start is None:
        reach = np.hypot(span, rise)
        c = 0.25 if L <= reach else np.sqrt(3 * ((L**2 - rise**2) / span**2 - 1))
        H = abs(w * span / (2 * c))
        if L >= span + rise:
            raise ValueError("a mooring line of {:.1f} m is slack: it hangs straight down from the platform, with a span of {:.1f} m and a rise of {:.1f} m".format(L, span, rise))
        start = np.array([H, 0.5 * w * (rise / np.tanh(c) + L)])
    f = np.array(start, float)
    target = np.array([span, rise])
    error = lambda g: np.abs(profile(*g, L, w, EA)[0] - target).max()
    e = error(f)
    for _ in range(200):
        y, J = profile(*f, L, w, EA)
        step = np.linalg.solve(J[:, :2], target - y)
        size = 1.0
        while True:
            g = f + size * step
            if g[0] > 0 and g[1] > 0:
                new = error(g)
                if new < e * (1 - 1e-4 * size) or new < 1e-9 * L:
                    break
            size *= 0.5
            if size < 1e-10:
                if e < 1e-7 * L:
                    return f
                raise RuntimeError("no equilibrium found for a mooring line of {:.1f} m over {:.1f} m".format(L, np.hypot(span, rise)))
        f, e = g, new
        if e < 1e-12 * L:
            break
    return f


class MooringLines:
    """All lines between anchors and the platform.

    The design vector has for each line the anchor (3), the fairlead (3), its length, its mass per length in air, its diameter and its stiffness EA.
    """

    PER_LINE = 10

    def __init__(self, turbine):
        m, self.site = turbine.mooring, turbine.site
        points = {p["name"]: p for p in m.points}
        rows, self.names = [], []
        for line in m.lines:
            a, b = (points[k] for k in line["ends"])
            if a["type"] == "vessel":
                a, b = b, a
            if a["type"] not in ("fixed", "fix") or b["type"] != "vessel":
                raise ValueError("line {}: only lines that go from an anchor to the platform are implemented".format(line["name"]))
            k = m.line_types[line["type"]]
            anchor = np.array(a["location"], float)
            if abs(anchor[2] + self.site.depth) > 1e-3:
                anchor[2] = -self.site.depth
            rows.append(np.concatenate((anchor, b["location"], [line["length"], k["mass_density"], k["diameter"], k["stiffness"]])))
            self.names.append(line["name"])
        self.x = np.concatenate(rows)
        self._last = {}

    def set(self, x):
        self.x = np.array(x, float)
        self._last = {}

    def _line(self, i, x, X, exact=True):
        """Force and moment of a line on the platform at its origin, forces (H, V), and derivatives with respect to X if `exact`."""
        d = x[10 * i:10 * i + 10]
        s = self.site
        anchor, arm = d[:3], rotation(X[3:]) @ d[3:6]
        L, EA = d[6], d[9]
        w = (d[7] - s.rho_water * np.pi / 4 * d[8] ** 2) * s.gravity
        r = X[:3] + arm - anchor
        span = np.sqrt(r[0] ** 2 + r[1] ** 2)
        start = self._last.get(i)
        try:
            f = catenary(span, r[2], L, w, EA, start)
        except RuntimeError:
            f = catenary(span, r[2], L, w, EA)
        self._last[i] = f
        y, J = profile(*f, *(complex(v).real for v in (L, w, EA)))
        S = np.linalg.inv(J[:, :2])  # (H, V) by span and rise
        if np.iscomplexobj(r) or np.iscomplexobj(d):  # one Newton step from the exact solution gives the imaginary part
            change = np.array([np.imag(span), np.imag(r[2])]) - J[:, 2:] @ np.imag([L, w, EA])
            f = f + 1j * (S @ change)
        e = r[:2] / span
        F = np.array([-f[0] * e[0], -f[0] * e[1], -f[1]])
        return F, arm, f, S, e, span

    def force(self, X, x=None):
        """Force and moment (6,) of all lines on the platform about its origin, which has moved by X (rotation vector)."""
        x = self.x if x is None else x
        X = np.asarray(X)
        out = np.zeros(6, np.result_type(x, X))
        for i in range(len(self.names)):
            F, arm, *_ = self._line(i, x, X)
            out += np.concatenate((F, np.cross(arm, F)))
        return out

    def stiffness(self, X, x=None):
        """Stiffness (6, 6) for small motions from position X: translations, and rotations about the global axes."""
        x = self.x if x is None else x
        X = np.asarray(X)
        K = np.zeros((6, 6), np.result_type(x, X))
        for i in range(len(self.names)):
            F, arm, f, S, e, span = self._line(i, x, X)
            if np.iscomplexobj(K):  # the derivatives at the complex point
                d = x[10 * i:10 * i + 10]
                w = (d[7] - self.site.rho_water * np.pi / 4 * d[8] ** 2) * self.site.gravity
                S = np.linalg.inv(profile(*f, d[6], w, d[9])[1][:, :2])
            E = np.outer(e, e)
            k = np.zeros((3, 3), K.dtype)
            k[:2, :2] = S[0, 0] * E + f[0] / span * (np.eye(2) - E)
            k[:2, 2], k[2, :2], k[2, 2] = S[0, 1] * e, S[1, 0] * e, S[1, 1]
            G = np.hstack((np.eye(3), -cross_matrix(arm)))  # motion of the fairlead
            K += G.T @ k @ G
            K[3:, 3:] -= cross_matrix(F) @ cross_matrix(arm)  # the arm turns
        return K

    def tensions(self, X, x=None):
        """Tension (N) at the fairlead of each line."""
        x = self.x if x is None else x
        f = np.array([self._line(i, x, np.asarray(X))[2] for i in range(len(self.names))])
        return np.sqrt(f[:, 0] ** 2 + f[:, 1] ** 2)
