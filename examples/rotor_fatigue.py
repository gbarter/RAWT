"""Fatigue of the blades, the main shaft and its bearings, and the gearbox of the IEA 3.4 MW turbine on land, and its derivatives.

Loads and stiffness of the blades are those of the turbine.  Shaft, bearings and strengths are assumed, to show how to describe them: the results say nothing about
the real parts.  With WISDEM, `rawt.wisdem` finds the factors of blades and bedplate from its models.
"""
import os

import numpy as np

import rawt
from rawt.fatigue import Bearing, Detail, Gearbox, RotorFatigue, shaft_factors, two_bearings
from rawt.fixed import Onshore
from rawt.response import frequency_grid
from rawt.turbine import Case
from rawt.wisdem import strain_factors

SECTIONS = (0.0, 0.5)  # root and half of the length of the blade
SPEEDS, STEP, MEAN = np.arange(5.0, 22.0, 4.0), 4.0, 7.5  # wind (m/s); the mean is that of class III
BEARINGS = 2.0, 3.5  # distance from the hub (m)
DIAMETER, BORE = 1.2, 0.3  # of the shaft (m)
RESISTANCE = 10 ** (16.320 / 5) * 1e6 / 1.15  # DNV-RP-C203, curve C in air: log10 N = 16.320 - 5 log10 S (MPa)
STRAIN = 0.020 / 2.0, 0.015 / 2.0  # tension and compression that break the spar cap at once, over a safety factor


def analysis():
    here = os.path.dirname(os.path.abspath(__file__))
    turbine = rawt.read(os.path.join(here, "IEA-3.4-130-RWT.yaml"), os.path.join(here, "onshore.yaml"))
    below = lambda U: 1 - np.exp(-np.pi / 4 * (U / MEAN) ** 2)  # Rayleigh distribution
    turbine.cases = [Case(U, turbulence="A", probability=below(U + STEP / 2) - below(U - STEP / 2)) for U in SPEEDS]
    # shaft and bearings need more multiples of the blade passing frequency than the tower, and so close frequencies up to its higher modes
    return Onshore(turbine, damping=0.0052, n_elements=10, blade_shapes=4, multiples=8, frequencies=frequency_grid(fine=3.5))


def parts(turbine):
    """What to calculate: loads of the blades, strain of a spar cap, and stress in the shaft at the first bearing."""
    root = np.zeros((2, len(SECTIONS), 3))
    root[0, 0, 0] = root[1, 0, 1] = 1.0  # moments about x (edgewise) and y (flapwise)
    s, blade = turbine.rotor.blade.structure, turbine.rotor.blade
    flap, edge = (np.interp(SECTIONS[1], s.grid, y) for y in (s.flap_stiffness, s.edge_stiffness))
    half = 0.5 * 0.25 * np.interp(SECTIONS[1], (blade.r - blade.Rhub) / (blade.Rtip - blade.Rhub), blade.chord)  # thickness 25% of the chord
    cap = np.zeros((2, len(SECTIONS), 3))
    cap[:, 1] = strain_factors(np.array([-half, half]), 0.0, np.inf, flap, edge, 0.0)  # upwind and downwind side; without the strain by the axial force
    area, modulus = np.pi / 4 * (DIAMETER**2 - BORE**2), np.pi / 32 * (DIAMETER**4 - BORE**4) / DIAMETER
    shaft = shaft_factors(BEARINGS[0], area, modulus, angles=np.linspace(0, np.pi, 4, endpoint=False))
    return [Detail("root", "blade", root, slope=10.0), Detail("cap", "blade", cap, slope=10.0, strength=STRAIN), Detail("shaft", "shaft", shaft, slope=5.0, resistance=RESISTANCE)]


def problem():
    a = analysis()
    first, second = two_bearings(*BEARINGS)
    bearings = [Bearing("bearing 1", first, rating=1.2e7), Bearing("bearing 2", second, rating=8e6)]
    return RotorFatigue(a, parts(a.turbine), bearings, Gearbox(), sections=SECTIONS, axes="section")


if __name__ == "__main__":
    f = problem()
    r = f.run()
    print("wind (m/s)                                  ", SPEEDS)
    print("damage equivalent root moment, edgewise (MNm)", (r["root", "del"][:, 0] / 1e6).round(2))
    print("                               flapwise (MNm)", (r["root", "del"][:, 1] / 1e6).round(2))
    print("in 20 years: damage of the spar cap {:.2g} upwind, {:.2g} downwind; of the shaft {:.2g}".format(*r["cap", "damage"], r["shaft", "damage"].max()))
    print("life of the bearings {:.0f} and {:.0f} years; equivalent torque of the gearbox {:.2f} MNm".format(
        r["bearing 1", "life"].item(), r["bearing 2", "life"].item(), r["gearbox", "equivalent"].item() / 1e6))
    J = f.derivatives([("cap", "damage"), ("shaft", "damage")])
    change = lambda name, x: 0.01 * J[(name, "damage"), x][0] @ f.design[x] / r[name, "damage"][0]
    for x in ("chord", "mass", "flap_stiffness"):
        print("1% more {:<15}: damage of the spar cap {:+.1%}, of the shaft {:+.1%} (with the same strain and stress factors)".format(x, change("cap", x), change("shaft", x)))
