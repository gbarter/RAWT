"""Lightest steel structure of the VolturnUS-S platform and its tower for the IEA 15 MW turbine.

The distance and diameter of the outer columns, the height of the solid ballast in them, and the wall thickness of the tower change.  Sea water in the
pontoons keeps the draft.  Limits are on the mean pitch, the motion in pitch, the filled fraction of the pontoons, and fatigue and largest stress of the
tower.  The wall thickness of the platform is fixed, since its own strength is not covered, and three load cases are too few for a real design.
"""
import os

import numpy as np
import openmdao.api as om

import rawt
from rawt.floating import Floating, floating_grid
from rawt.omdao import PlatformMass, TowerStress, TubeMass, TurbineResponse
from rawt.turbine import Case, Waves

SLOPE = 5.0  # of the S-N curve for more than 1e7 cycles
YEARS = 25.0
# DNV-RP-C203, curve D in air: log10 N = 15.606 - 5 log10 S (MPa), here for one cycle per second
FATIGUE_LIMIT = (10**15.606 / (YEARS * 365.25 * 24 * 3600)) ** (1 / SLOPE) * 1e6 / 1.15
STRESS_LIMIT = 355e6 / 1.1 / 1.35


class Layout(om.ExplicitComponent):
    """Members and fairleads from the distance R and diameter d of the outer columns."""

    def initialize(self):
        self.options.declare("analysis")

    def setup(self):
        a = self.options["analysis"]
        x = self.start = a.design
        t = a.turbine
        self.columns = [m for m in t.part("platform") if m.name.startswith("outer_column")]
        self.between = [m for m in t.part("platform") if m.name.startswith(("pontoon", "upper_support"))]
        self.add_input("R", np.hypot(*self.columns[0].ends[0, :2]), units="m")
        self.add_input("d", self.columns[0].outer[0], units="m")
        self.add_input("ballast_height", self.columns[0].ballast[0][1])  # fraction of the length of the column
        self.add_input("wall", x["thickness"][::2], units="m")
        for m in self.columns:
            for k in ("ends", "outer"):
                self.add_output("{}_{}".format(m.name, k), x["{}_{}".format(m.name, k)], units="m")
            self.add_output(m.name + "_ballast", x[m.name + "_ballast"])
        for m in self.between:
            self.add_output(m.name + "_ends", x[m.name + "_ends"], units="m")
        self.add_output("mooring_fairlead", x["mooring_fairlead"], units="m")
        self.add_output("thickness", x["thickness"], units="m")  # each section of the tower has the same wall at both ends
        self.declare_partials("*", "*", method="cs")

    def compute(self, inputs, outputs):
        R, d = inputs["R"][0], inputs["d"][0]
        away = lambda m: m.ends[1, :2] / np.hypot(*m.ends[1, :2])
        for m in self.columns:
            ends = m.ends.astype(outputs["thickness"].dtype)
            ends[:, :2] = R * away(m)
            outputs[m.name + "_ends"], outputs[m.name + "_outer"] = ends.ravel(), d
            outputs[m.name + "_ballast"][0] = inputs["ballast_height"][0]
        for m in self.between:
            ends = m.ends.astype(outputs["thickness"].dtype)
            ends[1, :2] = (R - d / 2) * away(m)
            outputs[m.name + "_ends"] = ends.ravel()
        lines = self.start["mooring_fairlead"].reshape(-1, 3).astype(outputs["thickness"].dtype)
        lines[:, :2] *= ((R + d / 2) / np.hypot(*lines[:, :2].real.T))[:, None]
        outputs["mooring_fairlead"] = lines.ravel()
        outputs["thickness"] = np.repeat(inputs["wall"], 2)


def turbine():
    here = os.path.dirname(os.path.abspath(__file__))
    t = rawt.read(os.path.join(here, "VolturnUS-S.yaml"))
    for m in t.part("platform"):
        if m.name.startswith("pontoon"):
            m.ballast = [(0.0, 1.0, None)]  # as much sea water as needed
        elif m.name.startswith("outer_column"):
            m.ballast = [(0.0, 0.045, 5000.0)]
    t.cases = [Case(8.0, turbulence="B", waves=[Waves(1.5, 7.5)]), Case(12.0, turbulence="B", waves=[Waves(2.5, 8.0)]),
               Case(40.0, turbulence=0.11, status="parked", waves=[Waves(10.0, 14.0)])]
    return t


def problem(**more):
    t = turbine()
    settings = dict(slope=SLOPE, n_elements=6, n_azimuth=12, spacing=5.0, frequencies=floating_grid(step=8e-4, coarse=3e-3, growth=1.04), **more)
    analysis = Floating(t, **settings)
    p = om.Problem(reports=False)
    m = p.model
    m.add_subsystem("layout", Layout(analysis=analysis), promotes=["*"])
    m.add_subsystem("steel", PlatformMass(turbine=t), promotes=["*"])
    m.add_subsystem("mass", TubeMass(turbine=t), promotes=["*"])
    m.add_subsystem("total", om.ExecComp("steel_mass = tower_mass + platform_mass", units="kg"), promotes=["*"])
    response = TurbineResponse(turbine=t, outputs=("moment_del", "moment_max", "platform_mean", "platform_std", "fill"), settings=settings)
    m.add_subsystem("response", response, promotes=["*"])
    m.add_subsystem("stress", TowerStress(tower=analysis.tower, probability=[0.6, 0.4, 0.0], slope=SLOPE), promotes=["*"])
    m.set_input_defaults("diameter", t.tower.outer, units="m")
    m.add_design_var("R", lower=40.0, upper=65.0, ref=50.0)
    m.add_design_var("d", lower=10.0, upper=16.0, ref=12.0)
    m.add_design_var("ballast_height", lower=0.005, upper=0.15, ref=0.05)
    m.add_design_var("wall", lower=0.015, upper=0.12, ref=0.05)
    m.add_objective("steel_mass", ref=1e6)
    pitch = om.slicer[:, 4]
    m.add_constraint("platform_mean", indices=pitch, upper=np.radians(5.0), ref=0.1)
    m.add_constraint("platform_std", indices=pitch, upper=np.radians(1.5), ref=0.03)
    m.add_constraint("fill", indices=[0], lower=0.2, upper=0.98)
    m.add_constraint("stress_range", upper=FATIGUE_LIMIT, ref=FATIGUE_LIMIT)
    m.add_constraint("stress_max", upper=STRESS_LIMIT, ref=STRESS_LIMIT)
    p.driver = om.ScipyOptimizeDriver(optimizer="SLSQP", tol=1e-5, maxiter=40)
    return p


if __name__ == "__main__":
    p = problem()
    p.setup()
    p.run_model()

    def show():
        print("steel: platform {:.0f} t, tower {:.0f} t; R {:.2f} m, d {:.2f} m, solid ballast {:.2f} m, pontoons {:.0f}% full; pitch: mean {:.2f}, std {:.2f} deg; "
              "fatigue {:.2f}, stress {:.2f} of the limit".format(
                  p["platform_mass"][0] / 1e3, p["tower_mass"][0] / 1e3, p["R"][0], p["d"][0], 35 * p["ballast_height"][0], 100 * p["fill"][0],
                  np.degrees(p["platform_mean"][:, 4].max()), np.degrees(p["platform_std"][:, 4].max()), p["stress_range"].max() / FATIGUE_LIMIT,
                  p["stress_max"].max() / STRESS_LIMIT))

    show()
    p.run_driver()
    show()
    print("tower thickness (mm)", (1e3 * p["wall"]).round(1))
