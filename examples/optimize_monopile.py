"""Lightest monopile and tower for the IEA 15 MW turbine in 30 m of water, with limits on fatigue, largest stress and frequency.

The pile has the same diameter everywhere, and the tower starts with it.  The length of the pile is fixed, buckling is only covered by the limit of
diameter over thickness, and four load cases are too few for a real design.
"""
import os

import numpy as np
import openmdao.api as om

import rawt
from rawt.omdao import TurbineResponse, TowerStress, TubeMass

SLOPE = 5.0  # of the S-N curve for more than 1e6 cycles
YEARS = 25.0
# DNV-RP-C203, curve D in sea water with cathodic protection: log10 N = 15.606 - 5 log10 S (MPa), here for one cycle per second
FATIGUE_LIMIT = (10**15.606 / (YEARS * 365.25 * 24 * 3600)) ** (1 / SLOPE) * 1e6 / 1.15
STRESS_LIMIT = 355e6 / 1.1 / 1.35


def problem(n_elements=8, n_azimuth=24):
    here = os.path.dirname(os.path.abspath(__file__))
    turbine = rawt.read(os.path.join(here, "IEA-15-240-RWT.yaml"), os.path.join(here, "monopile.yaml"))
    tower, pile = turbine.tower, turbine.monopile
    settings = dict(slope=SLOPE, n_elements=n_elements, n_azimuth=n_azimuth, damping=0.012)
    p = om.Problem(reports=False)
    m = p.model
    m.add_subsystem("size", om.ExecComp("pile_diameter = size * ones({})".format(len(pile.outer)), size=dict(val=pile.outer[0], units="m"),
                                       pile_diameter=dict(val=pile.outer, units="m")), promotes=["*"])
    m.add_subsystem("mass", TubeMass(turbine=turbine), promotes=["*"])
    m.add_subsystem("pile", TubeMass(turbine=turbine, part="monopile"), promotes=["*"])
    m.add_subsystem("total", om.ExecComp("total_mass = tower_mass + pile_mass", units="kg"), promotes=["*"])
    response = TurbineResponse(turbine=turbine, outputs=("moment_del", "moment_max", "frequency"), settings=settings)
    m.add_subsystem("response", response, promotes=["*"])
    model = rawt.fixed.Monopile(turbine, **settings).tower
    m.add_subsystem("stress", TowerStress(tower=model, probability=[0.5, 0.35, 0.1, 0.05], slope=SLOPE), promotes=["*"])
    for name, k, member in (("tower_ratio", "", tower), ("pile_ratio", "pile_", pile)):
        m.add_subsystem(name + "s", om.ExecComp("{0} = {1}diameter / {1}thickness".format(name, k), has_diag_partials=True, **{
            name: np.ones(len(member.t)), k + "diameter": dict(val=member.outer, units="m"), k + "thickness": dict(val=member.t, units="m")}), promotes=["*"])
        m.add_constraint(name, upper=200.0, ref=200.0)
    m.add_subsystem("foot", om.ExecComp("step = diameter - size", step=dict(units="m"), diameter=dict(units="m"), size=dict(units="m")),
                    promotes_inputs=["size"])
    m.connect("diameter", "foot.diameter", src_indices=[0])
    given = m.add_subsystem("given", om.IndepVarComp(), promotes=["*"])
    given.add_output("diameter", tower.outer, units="m")
    given.add_output("thickness", tower.t, units="m")
    given.add_output("pile_thickness", pile.t, units="m")
    given.add_output("size", pile.outer[0], units="m")
    m.set_order(["given", "size", "mass", "pile", "total", "response", "stress", "tower_ratios", "pile_ratios", "foot"])
    m.add_design_var("diameter", lower=5.0, upper=11.0, ref=8.0)
    m.add_design_var("thickness", lower=0.015, upper=0.12, ref=0.04)
    m.add_design_var("size", lower=7.0, upper=11.0, ref=10.0)
    m.add_design_var("pile_thickness", lower=0.03, upper=0.15, ref=0.06)
    m.add_objective("total_mass", ref=1e6)
    m.add_constraint("foot.step", equals=0.0, linear=True)
    m.add_constraint("stress_range", upper=FATIGUE_LIMIT, ref=FATIGUE_LIMIT)
    m.add_constraint("stress_max", upper=STRESS_LIMIT, ref=STRESS_LIMIT)
    m.add_constraint("frequency", indices=om.slicer[:, 0], lower=0.15, ref=0.15)
    p.driver = om.ScipyOptimizeDriver(optimizer="SLSQP", tol=1e-5, maxiter=40)
    return p


if __name__ == "__main__":
    p = problem()
    p.setup()
    p.run_model()
    show = lambda: print("tower {:.0f} t, pile {:.0f} t, frequency {:.3f} Hz, fatigue {:.2f}, stress {:.2f} of the limit".format(
        p["tower_mass"][0] / 1e3, p["pile_mass"][0] / 1e3, p["frequency"][0, 0], p["stress_range"].max() / FATIGUE_LIMIT, p["stress_max"].max() / STRESS_LIMIT))
    show()
    p.run_driver()
    show()
    print("tower diameter (m)", p["diameter"].round(3), "\ntower thickness (mm)", (1e3 * p["thickness"]).round(1))
    print("pile diameter (m)", p["size"].round(3), "\npile thickness (mm)", (1e3 * p["pile_thickness"]).round(1))
