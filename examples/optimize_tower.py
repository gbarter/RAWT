"""Lightest tower for the IEA 3.4 MW turbine on land, with limits on fatigue, largest stress and frequency.

The foundation is rigid, buckling is only covered by the limit of diameter over thickness, and four load cases are too few for a real design.
"""
import os

import numpy as np
import openmdao.api as om

import rawt
from rawt.omdao import OnshoreResponse, TowerMass, TowerStress

SLOPE = 5.0  # of the S-N curve for more than 1e7 cycles
YEARS = 20.0
# DNV-RP-C203, curve D in air: log10 N = 15.606 - 5 log10 S (MPa), here for one cycle per second
FATIGUE_LIMIT = (10**15.606 / (YEARS * 365.25 * 24 * 3600)) ** (1 / SLOPE) * 1e6 / 1.15
STRESS_LIMIT = 355e6 / 1.1 / 1.35


def problem(n_elements=10):
    here = os.path.dirname(os.path.abspath(__file__))
    turbine = rawt.read(os.path.join(here, "IEA-3.4-130-RWT.yaml"), os.path.join(here, "onshore.yaml"))
    p = om.Problem(reports=False)
    m = p.model
    response = OnshoreResponse(turbine=turbine, outputs=("moment_del", "moment_max", "frequency"), settings=dict(slope=SLOPE, n_elements=n_elements))
    m.add_subsystem("mass", TowerMass(turbine=turbine), promotes=["*"])
    m.add_subsystem("response", response, promotes=["*"])
    tower = turbine.tower
    model = rawt.onshore.Onshore(turbine, n_elements=n_elements).tower
    m.add_subsystem("stress", TowerStress(tower=model, probability=[0.6, 0.3, 0.08, 0.02], slope=SLOPE), promotes=["*"])
    m.add_subsystem("slenderness", om.ExecComp("ratio = diameter / thickness", ratio=np.ones(len(tower.t)), diameter=dict(val=tower.outer, units="m"),
                                              thickness=dict(val=tower.t, units="m"), has_diag_partials=True), promotes=["*"])
    m.set_input_defaults("diameter", tower.outer, units="m")
    m.set_input_defaults("thickness", tower.t, units="m")
    m.add_design_var("diameter", lower=2.5, upper=tower.outer.max(), ref=5.0)  # the largest that can be transported stays as it is
    m.add_design_var("thickness", lower=0.008, upper=0.08, ref=0.02)
    m.add_objective("tower_mass", ref=1e5)
    m.add_constraint("stress_range", upper=FATIGUE_LIMIT, ref=FATIGUE_LIMIT)
    m.add_constraint("stress_max", upper=STRESS_LIMIT, ref=STRESS_LIMIT)
    m.add_constraint("frequency", indices=om.slicer[:, 0], lower=0.33, ref=0.3)
    m.add_constraint("ratio", upper=250.0, ref=250.0)
    p.driver = om.ScipyOptimizeDriver(optimizer="SLSQP", tol=1e-5, maxiter=40)
    return p


if __name__ == "__main__":
    p = problem()
    p.setup()
    p.run_model()
    show = lambda: print("mass {:.1f} t, frequency {:.3f} Hz, fatigue {:.2f}, stress {:.2f} of the limit".format(
        p["tower_mass"][0] / 1e3, p["frequency"][0, 0], p["stress_range"].max() / FATIGUE_LIMIT, p["stress_max"].max() / STRESS_LIMIT))
    show()
    p.run_driver()
    show()
    print("diameter (m)", p["diameter"].round(3), "\nthickness (mm)", (1e3 * p["thickness"]).round(1))
