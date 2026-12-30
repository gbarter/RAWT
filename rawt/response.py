"""Linear response of a tower with a rotor on top to random and periodic loads, with adjoint derivatives.

The equations of the tower are solved in its own vibration modes, all of them, so that this is not an approximation.  Motions at a few degrees
of freedom cause further forces: aerodynamic damping, gyroscopic moments, and the control of the rotor.  They are added afterwards.
"""

import warnings

import numpy as np
from scipy.linalg import eigh

from . import statistics, wind
from .aero import cross_matrix
from .control import Controller


def frequency_grid(low=1.5e-3, fine=1.2, high=5.0, step=1.2e-3, growth=1.02):
    """Frequencies (Hz): even up to `fine`, where the lightly damped modes of towers are, and wider above."""
    f = [low + step * np.arange(int(np.ceil((fine - low) / step)) + 1)]
    x, y = [], f[0][-1]
    while y < high:
        step *= growth
        y += step
        x.append(y)
    return np.concatenate(f + [x])


def trapezoid(f):
    d = np.diff(f)
    return 0.5 * (np.concatenate((d, [0])) + np.concatenate(([0], d)))


class RotorDynamics:
    """Forces at the top of the tower from its motion, with the speed of the rotor and the controller eliminated.

    Rows are frequencies w (rad/s).  `impedance` (n, 6, 6): force that resists the motion of the top.  `transfer` (n, 6, 6): from the
    loads of the wind at the hub to the forces at the top.
    """

    def __init__(self, turbine, hub_loads, hub, w, free_speed=True):
        r, op = turbine.rotor, hub_loads.operation
        s = 1j * w[:, None, None]
        axis = hub_loads.axis
        turns = op.Omega > 0
        J = (r.inertia or 0.0) if turns else 0.0
        if turns and free_speed and not r.inertia:
            raise ValueError("the inertia of the rotor about its shaft is needed: option rotor: {inertia: ...} (kg m^2)")
        C = -hub @ hub_loads.velocity @ hub.T
        C[3:, 3:] -= cross_matrix(axis) * J * op.Omega * np.pi / 30  # gyroscopic moment: rotation of the top x spin
        # the thrust turns with the nacelle, and the wind comes from another direction
        F = hub @ hub_loads.mean
        K = np.zeros((6, 6))
        K[:3, 3:] = cross_matrix(F[:3])
        K[:, 3:] += hub @ hub_loads.wind @ -cross_matrix([op.U, 0, 0])
        self.impedance = s * C + K
        self.transfer = np.broadcast_to(hub, (len(w), 6, 6)).astype(complex)
        self.speed_motion = np.zeros((len(w), 6), complex)  # speed of the rotor per motion of the top, and per load at the hub
        self.speed_load = np.zeros((len(w), 6), complex)
        self.pitch = np.zeros(len(w), complex)  # per speed
        self.torque = np.zeros(len(w), complex)
        if not (turns and free_speed):
            return
        c = Controller(turbine.control, r, op.Omega * np.pi / 30, np.radians(op.pitch), hub_loads.torque, op.full_load)
        self.pitch, self.torque = c(w)
        q = np.concatenate((np.zeros(3), axis))  # torque of a load at the hub
        # by the speed of the rotor
        inertia = np.zeros((len(w), 6), complex)
        inertia[:, 3:] = (1j * w * J)[:, None] * axis
        by_speed = inertia - (hub_loads.speed + self.pitch[:, None] * hub_loads.pitch) @ hub.T  # resisting force at the top
        # the generator turns within the nacelle: its inertia resists changes of speed, but not motions of the tower
        own = 1j * w * (J + r.generator_inertia) - q @ hub_loads.speed - self.pitch * (q @ hub_loads.pitch) + self.torque
        motion = -(w**2 * J)[:, None] * np.concatenate((np.zeros(3), axis)) - 1j * w[:, None] * (q @ hub_loads.velocity @ hub.T)
        self.speed_motion, self.speed_load = -motion / own[:, None], q / own[:, None]
        self.impedance = self.impedance + by_speed[:, :, None] * self.speed_motion[:, None, :]
        self.transfer = self.transfer - by_speed[:, :, None] * self.speed_load[:, None, :]


class Response:
    """Response in one condition.

    Parameters
    ----------
    tower : TowerModel
    case : int
        number of the condition in the tower model
    dynamics : callable
        gives `RotorDynamics` for angular frequencies
    f : (n,) Hz
    hub_spectrum : callable
        spectrum of the loads at the hub for frequencies (n, 6, 6), or None
    harmonics : (k, 6) complex and their frequencies (k,) (Hz)
        periodic loads at the hub
    sigma : float
        standard deviation of the wind, for the drag of the tower
    damping : float
        of the structure, as a fraction of critical damping
    """

    ANGLES = ("fore-aft", "side-side")

    def __init__(self, tower, case, dynamics, f, hub_spectrum, harmonics, sigma, damping):
        self.tower, self.case, self.dynamics, self.damping, self.sigma = tower, case, dynamics, damping, sigma
        lines, at = harmonics
        use = [i for i in range(len(at)) if at[i] > 0 and np.any(lines[i])]
        self.f = np.concatenate((f, [at[i] for i in use]))
        self.weight = np.concatenate((trapezoid(f), np.ones(len(use))))
        self.w = 2 * np.pi * self.f
        self.rotor = dynamics(self.w)
        n, nt = len(f), tower.n
        U, height = tower.U[case], tower.turbine.rotor.hub_height
        S = np.zeros((len(self.f), 6 + nt, 6 + nt), complex)
        if hub_spectrum is not None:
            S[:n, :6, :6] = hub_spectrum(f)
        if sigma > 0:  # the wind at the elements of the tower; it is taken as independent of that at the rotor
            S[:n, 6:, 6:] = wind.line_loads(f, 0.5 * (tower.z[1:] + tower.z[:-1]) - tower.z[0], np.max(U), sigma, height)
        for k, i in enumerate(use):
            S[n + k, :6, :6] = 0.5 * np.outer(lines[i], lines[i].conj())
        self.S = S
        self.solve()

    # ---- solution ----
    def solve(self):
        T, w = self.tower, self.w
        a = T.model.matrices(self.case)
        self._KM = a
        free, N = T.free, 6 * (T.n + 1)
        K, M = a.stiffness[np.ix_(free, free)], a.mass_matrix[np.ix_(free, free)]
        lam, Phi = eigh(0.5 * (K + K.T), 0.5 * (M + M.T))
        self.Phi = np.zeros((N, len(free)))
        self.Phi[free] = Phi
        if lam[0] <= 0:
            raise RuntimeError("the tower is not stable under its mean loads")
        self.frequencies = np.sqrt(lam) / (2 * np.pi)
        h = 1 + 2j * self.damping
        self.D = 1 / (lam * h - w[:, None] ** 2)
        skew = 0.5 * (a.stiffness - a.stiffness.T)
        top = np.arange(N - 6, N)
        # where motion causes further forces: the top, then x and y at the other nodes
        inner = np.array([6 * i + j for j in (0, 1) for i in range(0 if 0 in free else 1, T.n)], int)
        self.I = np.concatenate((top, inner))
        rest = skew.copy()
        rest[np.ix_(self.I, self.I)] = 0
        if np.abs(rest).max() > 1e-9 * np.abs(a.stiffness).max():
            raise RuntimeError("the stiffness matrix is not symmetric away from the top of the tower")
        nI, nw = len(self.I), len(w)
        A = np.zeros((nw, nI, nI), complex) + skew[np.ix_(self.I, self.I)]
        A[:, :6, :6] += self.rotor.impedance
        # drag of the tower: elements to their nodes
        d = T.drag()[self.case] * T.length
        self._ux = np.array([np.flatnonzero(self.I == 6 * i)[0] if 6 * i in self.I else -1 for i in range(T.n + 1)])
        self._uy = np.array([np.flatnonzero(self.I == 6 * i + 1)[0] if 6 * i + 1 in self.I else -1 for i in range(T.n + 1)])
        share = np.zeros((nI, T.n))  # nodes from elements
        for e in range(T.n):
            for i in (e, e + 1):
                if self._ux[i] >= 0:
                    share[self._ux[i], e] += 0.5
        self._share_x = share
        self._share_y = np.zeros_like(share)
        for e in range(T.n):
            for i in (e, e + 1):
                if self._uy[i] >= 0:
                    self._share_y[self._uy[i], e] += 0.5
        k = np.arange(nI)
        A[:, k, k] += 1j * w[:, None] * (share @ d + 0.5 * self._share_y @ d)
        P = np.zeros((nw, nI, 6 + T.n), complex)
        P[:, :6, :6] = self.rotor.transfer
        P[:, :, 6:] = share * d
        self.A, self.P = A, P
        self.Phi_I = self.Phi[self.I]
        m = self.Phi.shape[1]
        R = (self.D @ (self.Phi_I[:, None, :] * self.Phi_I[None, :, :]).reshape(-1, m).T).reshape(nw, nI, nI)
        self.N = np.linalg.inv(np.eye(nI) + A @ R)
        self.Y = self.D[:, :, None] * (self.Phi_I.T @ (self.N @ P))  # modal response to unit loads: (w, mode, load)
        self._check()

    def _check(self):
        """Warn if the frequencies are too far apart for the resonances."""
        f, n = self.f, np.argmax(np.diff(self.f) <= 0) + 1 if np.any(np.diff(self.f) <= 0) else len(self.f)
        for x in self.frequencies:
            if f[0] < x < f[n - 1] and np.interp(x, f[: n - 1], np.diff(f[:n])) > 2 * self.damping * x * 1.01:
                warnings.warn("the frequencies are too far apart for the resonance at {:.3f} Hz".format(x))
                return

    def _outputs(self, c_modal, direct=None):
        """Transfer functions h (w, output, load) and adjoint vectors y (w, output, mode) for results c^T Phi (w, output, mode)."""
        l = c_modal * self.D[:, None, :]
        y = l - (l @ self.Phi_I.T @ self.N @ self.A) @ self.Phi_I * self.D[:, None, :]
        h = y @ self.Phi_I.T @ self.P
        return (h if direct is None else h + direct), y

    # ---- results ----
    def moments_of(self, h):
        """Spectral moments (4, output) of results with transfer functions h."""
        v = np.einsum("wab,wob->woa", self.S, h.conj(), optimize=True)  # S h^H
        s = np.sum(h * v, axis=2).real
        return np.array([(self.weight * self.f**k) @ s for k in statistics.ORDERS]), s, v

    def _rows(self):
        """Element, and row of its matrices, of the bending moments: about y and x at the lower end."""
        n = self.tower.n
        return np.repeat(np.arange(n), 2), np.tile([4, 3], n)

    def bending(self):
        """Transfer functions and adjoint vectors of the bending moments at the lower end of the elements, y and x in turn."""
        e, row = self._rows()
        K, M = self._KM.element_stiffness[e, row], self._KM.element_mass_matrix[e, row]  # (output, 12)
        at = 6 * e[:, None] + np.arange(12)
        cK, cM = np.einsum("oi,oim->om", K, self.Phi[at]), np.einsum("oi,oim->om", M, self.Phi[at])
        c = cK * (1 + 2j * self.damping) - self.w[:, None, None] ** 2 * cM
        return self._outputs(c)

    MOTIONS = ("displacement x", "displacement y", "acceleration x", "acceleration y", "rotor speed", "pitch", "torque")

    def motions(self):
        """The same for motions at the top (m, m/s^2) and of the rotor (rad/s, rad, Nm of the generator, on the side of the rotor)."""
        nw, r = len(self.w), self.rotor
        c, d = np.zeros((nw, 7, 6), complex), np.zeros((nw, 7, self.S.shape[1]), complex)
        c[:, [0, 1], [0, 1]] = 1.0
        c[:, [2, 3], [0, 1]] = -self.w[:, None] ** 2
        for i, g in ((4, np.ones(nw)), (5, r.pitch), (6, r.torque)):
            c[:, i], d[:, i, :6] = r.speed_motion * g[:, None], r.speed_load * g[:, None]
        return self._outputs(c @ self.Phi_I[:6], d)

    # ---- derivatives ----
    def adjoint(self, h, y, v, seeds, bending):
        """Weights of the matrices for derivatives of sum of seeds (4, output) times spectral moments, for each output.

        Yields (weights for gradframe, weights of the drag of the elements) for each output.
        """
        T, w, name = self.tower, self.w, "case{}.".format(self.case)
        damp = 1 + 2j * self.damping
        q = 2 * self.weight[:, None] * (self.f[:, None] ** np.array(statistics.ORDERS) @ seeds)  # (w, output)
        x = np.einsum("wml,wol->wom", self.Y, v, optimize=True)  # modal response
        e, row = self._rows()
        for o in range(h.shape[1]):
            if not np.any(seeds[:, o]):
                yield {}, np.zeros(T.n)
                continue
            qy = q[:, o, None] * y[:, o]
            once, twice = qy.T @ x[:, o], (w[:, None] ** 2 * qy).T @ x[:, o]
            sym, plain = -(damp * once).real, -once.real
            WK = self.Phi @ (0.5 * (sym + sym.T) + 0.5 * (plain - plain.T)) @ self.Phi.T
            WM = self.Phi @ twice.real @ self.Phi.T
            weights = {name + "stiffness": WK, name + "mass_matrix": 0.5 * (WM + WM.T)}
            if bending:
                at = 6 * e[o] + np.arange(12)
                qx = (q[:, o] @ x[:, o]), ((q[:, o] * w**2) @ x[:, o])
                We, Wm = np.zeros((T.n, 12, 12)), np.zeros((T.n, 12, 12))
                We[e[o], row[o]] = self.Phi[at] @ (damp * qx[0]).real
                Wm[e[o], row[o]] = -self.Phi[at] @ qx[1].real
                weights[name + "element_stiffness"], weights[name + "element_mass_matrix"] = We, Wm
            # drag of the tower: damping, and load of the wind
            left, right = y[:, o] @ self.Phi_I.T, x[:, o] @ self.Phi_I.T
            node = -np.einsum("w,wi,wi->i", 1j * w * q[:, o], left, right).real
            g = node @ (self._share_x + 0.5 * self._share_y)
            g = g + np.einsum("w,wi,ie,we->e", q[:, o], left, self._share_x, v[:, o, 6:], optimize=True).real
            yield weights, g * T.length
