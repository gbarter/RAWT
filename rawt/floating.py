"""Analysis of a floating turbine: a rigid platform with moorings, and the flexible tower on it."""

import warnings
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from . import sea
from .aero import cross_matrix
from .fixed import Fixed
from .mooring import MooringLines, rotation
from .platform import Platform, PlatformMember, point_mass
from .response import Response

DEG = np.pi / 180


def floating_grid(low=5e-4, step=4e-4, middle=0.06, coarse=1.2e-3, fine=1.2, high=5.0, growth=1.02):
    """Frequencies (Hz): closest where the platform moves on its moorings, then as for turbines on land."""
    f = np.concatenate((np.arange(low, middle, step), np.arange(middle, fine, coarse)))
    more, y = [], f[-1]
    while y < high:
        coarse *= growth
        y += coarse
        more.append(y)
    return np.concatenate((f, more))


class FloatingResponse(Response):
    """`Response` of a tower on a platform.  `state` has the parts of `Floating` for this condition."""

    def __init__(self, state, *arguments):
        self.state = state
        super().__init__(*arguments)

    def _water_loads(self, A, P, R):
        s, T, w = self.state, self.tower, self.w
        place = {int(i): k for k, i in enumerate(self.I)}
        self.foot = foot = np.array([place[i] for i in range(6)])
        To = self.To = np.eye(6)
        To[:3, 3:] = -cross_matrix(-T.model.get("xyz")[0])  # motion of the origin from that of the foot
        ff = np.ix_(range(len(w)), foot, foot)
        A[ff] += To.T @ s["stiffness"] @ To
        strips, waves, n = s["strips"], self.sea.waves, len(s["strips"])
        first = 6 + len(T.dry)
        U = np.zeros((len(w), n, 3, len(waves)), complex)  # velocity of the water along the axes of the strips
        if len(waves):
            coefficient = np.ones((len(w), n), complex)
            c = s["diffraction"]
            coefficient[:, c] = 0.5 * sea.diffraction(self.sea.k[:, None] * strips.radius[c])
            for j, wave in enumerate(waves):
                site = T.turbine.site
                y = sea.kinematics(w, self.sea.k, strips.r, wave.heading * DEG, site.depth, site.rho_water, site.gravity)
                u, p = y[..., :3], y[..., 3]
                F = 1j * w[:, None, None] * (coefficient[..., None] * np.einsum("nij,wnj->wni", strips.sides, u) + np.einsum("nij,wnj->wni", strips.ends, u))
                F = F + p[..., None] * strips.face
                P[:, foot, first + j] += np.concatenate((F.sum(axis=1), np.cross(strips.r, F).sum(axis=1)), axis=1) @ To
                U[..., j] = np.einsum("nai,wni->wna", strips.axes, u)
        # motion of the origin without drag, and its change by forces there
        H = R @ np.linalg.inv(np.eye(len(A[0])) + A @ R)
        Hff = To @ H[ff] @ To.T
        x0 = To @ (H[:, foot] @ P)
        G = np.concatenate((strips.axes, np.cross(strips.r[:, None, :], strips.axes)), axis=2)  # velocity along the axes from that of the origin
        iw = 1j * w[:, None, None]
        half = strips.drag
        cross = np.sqrt(half[:, 0] * half[:, 1])
        b, Bs = np.zeros((n, 4)), np.zeros((n, 3, 3))
        weight, S = self.weight, self.S
        for step in range(200):
            Bo = np.einsum("nai,nab,nbj->ij", G, Bs, G)
            Fd = np.einsum("nai,nab,wnbj->wij", G, Bs, U)
            x = x0.copy()
            x[:, :, first:] += Hff @ Fd
            x = np.linalg.solve(np.eye(6) + iw * Hff @ Bo, x)
            # covariance of the relative velocity at each strip
            y = x[:, :, :first]
            Cx = np.einsum("w,wia,wab,wjb->ij", weight * w**2, y, S[:, :first, :first], y.conj(), optimize=True).real
            C = np.einsum("nai,ij,nbj->nab", G, Cx, G)
            for j in range(len(waves)):
                v = U[..., j] - 1j * w[:, None, None] * np.einsum("nai,wi->wna", G, x[:, :, first + j])
                C += np.einsum("w,wna,wnb->nab", weight * S[:, first + j, first + j].real, v, v.conj(), optimize=True).real
            new = np.concatenate((sea.drag_damping(np.stack((C[:, 0, 0], C[:, 1, 1], C[:, 0, 1]), axis=1)), np.sqrt(8 / np.pi * np.maximum(C[:, 2, 2:], 0))), axis=1)
            change = np.abs(new - b).max()
            if change <= 1e-10 * np.abs(new).max():
                break
            b = 0.5 * (b + new) if step > 30 else new  # slow or no convergence: smaller steps
            Bs[:, 0, 0], Bs[:, 1, 1], Bs[:, 2, 2] = half[:, 0] * b[:, 0], half[:, 1] * b[:, 1], half[:, 2] * b[:, 3]
            Bs[:, 0, 1] = Bs[:, 1, 0] = cross * b[:, 2]
        else:
            warnings.warn("the drag of the water did not converge")
        self.drag_iterations, self.drag, self.velocity_covariance = step, Bo, C
        A[ff] += iw * (To.T @ Bo @ To)
        P[:, foot, first:] += To.T @ Fd

    def platform(self):
        """Transfer functions and adjoint vectors of the motions of the platform at the origin (m, rad)."""
        c = self.To @ self.Phi_I[self.foot]
        return self._outputs(np.broadcast_to(c, (len(self.w),) + c.shape).astype(complex))


class Floating(Fixed):
    """Response of a floating turbine in its load cases.

    The platform is rigid.  Its loads in waves come from strip theory: Morison's equation, the pressure on the ends of the members, and the correction of
    MacCamy and Fuchs for members with the option `diffraction`.  Drag is linearized with the motion in all waves and wind.  The moorings are elastic catenaries
    without dynamics, linearized at the mean position.  The mean position includes large offsets on the moorings; the drift by waves is left out.

    Parameters are those of `Fixed`, and

    damping : float
        of the tower, as a fraction of critical damping.  It does not act on the slow motions of the platform, below 0.07 Hz
    spacing : float
        largest length (m) of strips of the members

    Ballast without a density is sea water, of the amount that keeps the platform at its draft: `fill` is the filled fraction of its space.
    """

    supports = ("floating",)

    def __init__(self, turbine, damping=0.01, frequencies=None, spacing=2.5, **options):
        self.spacing = spacing
        damping = damping if np.ndim(damping) else [(0.07, 0.0), (0.15, damping)]
        if frequencies is None:
            frequencies = floating_grid()
        super().__init__(turbine, damping=damping, frequencies=frequencies, **options)

    def _attach(self):
        t = self.turbine
        if np.linalg.norm(t.tower.ends[0, :2]) > 1e-6:
            warnings.warn("the tower does not stand at the origin")
        self.lines = MooringLines(t) if t.mooring else None
        self.fill = None
        self.members = t.part("platform")
        if any(b[2] is None for m in self.members for b in m.ballast):
            self._trim()
        self.platform = Platform(t, self.spacing, self.members)
        self.tower.more_interface = np.arange(2, 6)  # together with x and y, all motions of the foot
        self.diffraction = np.concatenate([np.full(n, m.member.diffraction and m.member.circular) for n, m in zip(self.platform.counts, self.platform.members)])
        self.balance()

    def _trim(self):
        """Fill all spaces for variable ballast with sea water to the same fraction of their height, so that the platform keeps its draft."""
        t, site = self.turbine, self.turbine.site

        def members(fill):
            return [replace(m, ballast=[(a, a + fill * (b - a), site.rho_water) if rho is None else (a, b, rho) for a, b, rho in m.ballast]) for m in self.members]

        x = self.tower.model.get("point_mass")
        above = self.tower.model.mass - x[-1, 0]
        pull = self.lines.force(np.zeros(6))[2] / site.gravity if self.lines else 0.0
        P = Platform(t, self.spacing, self.members, check=False)
        need = lambda fill: sum(PlatformMember(m, site).mass() for m in members(fill)) + above - pull - site.rho_water * P.volume[0]
        low, high = need(1e-9), need(1.0)
        if low > 0 or high < 0:
            raise ValueError("the platform does not float at its draft with any amount of variable ballast: it is {:.0f} t too {}".format(
                abs(low if low > 0 else high) / 1e3, "heavy" if low > 0 else "light"))
        self.fill = brentq(need, 1e-9, 1.0, xtol=1e-13)
        self.members = members(self.fill)

    def balance(self):
        """Find the mean position in each condition."""
        T, P, site = self.tower, self.platform, self.turbine.site
        at = T.model.get("xyz")[0]
        x = T.model.get("point_mass")
        x[-1] = point_mass(P.moments)
        x[-1, 1:4] -= at
        T.model.set("point_mass", x)
        still = np.zeros(6)
        K0 = self.lines.stiffness(still) if self.lines else np.zeros((6, 6))
        K0 = 0.5 * (K0 + K0.T)
        K = P.buoyancy_stiffness() + K0 + (0.0 if self.turbine.platform_stiffness is None else self.turbine.platform_stiffness)
        x = T.model.get("node_matrix")
        x[-1, 3:39], x[-1, 39:] = K.ravel(), P.added_mass.ravel()
        T.model.set("node_matrix", x)
        up = site.rho_water * site.gravity * P.volume
        fixed = np.array([0, 0, up[0], up[2], -up[1], 0])
        self.mean, self.states = [], []
        for q in range(T.n_cases):
            Y = np.zeros(6)
            for _ in range(50):
                F = fixed + (self.lines.force(Y) + K0 @ Y if self.lines else 0.0)
                for name, value in (("arm_force", F[:3]), ("node_force", F[3:])):
                    name = "case{}.{}".format(q, name)
                    x = T.model.get(name)
                    x[0, 3:] = value
                    T.model.set(name, x)
                u = T.model.static(q).disp[0]
                X = np.concatenate((u[:3] + (rotation(u[3:]) - np.eye(3)) @ -at, u[3:]))
                Km = self.lines.stiffness(Y) if self.lines else K0
                if np.abs(X - Y).max() < 1e-9:
                    break
                # flexibility at the origin
                S = T.model.matrices(q).stiffness
                To = np.eye(6)
                To[:3, 3:] = -cross_matrix(-at)
                load = np.zeros((len(S), 6))
                load[:6] = To.T
                S = To @ np.linalg.solve(S, load)[:6]
                step = np.linalg.solve(np.eye(6) - S @ (K0 - Km), X - Y)
                Y = Y + step * min(1.0, 30.0 / max(np.abs(step[:3]).max(), 1e-9), 0.2 / max(np.abs(step[3:]).max(), 1e-9))
            else:
                raise RuntimeError("no mean position found for load case {}".format(q))
            if abs(X[2]) > 0.5 and q == 0:
                warnings.warn("the platform rests {:.2f} m from its position in the input; its loads in waves are those of the input".format(X[2]))
            self.mean.append(X)
            self.states.append(dict(stiffness=Km - K0, strips=P.strips, diffraction=self.diffraction))

    def set(self, **values):
        raise NotImplementedError("changes of the design are not implemented yet for floating turbines: make a new Floating")

    def derivatives(self, *arguments, **options):
        raise NotImplementedError("derivatives are not implemented yet for floating turbines")

    def _response(self, q, *arguments):
        return FloatingResponse(self.states[q], *arguments)

    def run(self):
        """Results of `Fixed.run`, and those of the platform at the origin: surge, sway, heave (m), roll, pitch, yaw (rad) for each case.

        - platform_mean, platform_std
        - tension_mean: at the fairlead of each mooring line (N)
        """
        if self._result is not None:
            return self._result
        res = super().run()
        res["platform_mean"] = np.array(self.mean)
        std = []
        for r in self.responses:
            m, s, _ = r.moments_of(r.platform()[0])
            r.platform_spectrum = s
            std.append(np.sqrt(np.maximum(m[0], 0)))
        res["platform_std"] = np.array(std)
        if self.lines:
            res["tension_mean"] = np.array([self.lines.tensions(X) for X in self.mean])
        return res
