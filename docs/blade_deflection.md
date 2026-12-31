# Deflected shape of the blades

Question: can CCBlade and a beam model (gradframe) take turns to find the shape of the loaded blades, and does that help RAWT or WISDEM?

`rawt.deflection` does it. CCBlade gives the loads on the present shape, a beam gives the shape under these loads, and so on until nothing changes, usually after 7 to 20 rounds and in less than 0.1 s.

```python
from rawt.aero import RotorModel
from rawt.deflection import BentBlade

m = RotorModel(turbine)                          # with elastic_properties of the blade in the windIO file
s = BentBlade(m).solve(10.0, 7.11, 0.0)          # wind, rpm, pitch
s.tip, s.twist, s.thrust, s.torque, s.root_moment
```

The beam in this module adds up finite rotations of a cantilever. gradframe with geometric stiffness, in the same loop, gives the same thrust within 2% and the same tip within 0.2 m, also for large blades, so WISDEM can use what it has.
There are no derivatives yet.

## Check with BeamDyn

IEA 15 MW, steady wind, fixed speed and pitch, OpenFAST 5.0.1. Change of the thrust and torque compared with rigid blades, and the tip downwind (at 14 m/s in the axes of the pitched blade):

| Wind (m/s) | Thrust, BeamDyn | RAWT | Torque, BeamDyn | RAWT | Tip (m), BeamDyn | RAWT |
|---|---|---|---|---|---|---|
| 6 | -4.7% | -4.7% | 4.7% | 5.6% | 6.9 | 6.7 |
| 8 | -6.0% | -5.8% | 0.0% | 0.6% | 9.8 | 9.5 |
| 10 | -10.8% | -10.6% | -3.0% | -2.6% | 13.4 | 13.1 |
| 14 | -36% | -34% | -40% | -37% | 2.4 | 2.9 |

`tests/test_deflection.py` checks these. Two things are easy to get wrong. The aerodynamic center lies beside the axis of the blade by 0.15 to 0.4 m; without this offset the twist of the tip at 8 m/s is 4.1 instead of 2.3 degrees. And without unsteady airfoils
the blades vibrate in BeamDyn from 10 m/s, so that its averages mean nothing.

## What it changes

Steady operation with the pitch angle that gives rated power, shape in balance compared with rigid blades. Bending alone changes little; the twist, which lowers the angle of attack, matters for large blades.

| | IEA 3.4 MW | IEA 15 MW | IEA 22 MW |
|---|---|---|---|
| Energy in a year | 0.3% | -0.3% | 0.5% |
| Thrust just below rated wind speed | 2% | -12% | -14% |
| Flapwise moment at the root, there | -4% | -19% | -23% |
| Pitch angle at 20 m/s (deg) | -1.1 | -2.6 | -2.0 |
| Tip deflection near rated wind speed: loads on the straight blade (m) | 7.1 | 17.7 | 27.4 |
| the same in balance (m) | 7.2 | 14.2 | 22.2 |

The energy is with the tip speed ratio of the straight blades and without any change of the twist of the design.

## Does it help WISDEM?

Yes, for large blades. RotorSE computes the loads on the straight blade and the deflection from them once. The row "loads on the straight blade" repeats this with gradframe, not with RotorSE itself. For the 15 and 22 MW turbines it gives about 25% more tip deflection than the shape in
balance, and the root moment is about 25 to 30% too high near rated wind speed. Both limit the design of the blade. For the 3.4 MW blade it makes almost no difference.

- Torsion makes the difference, so the torsional stiffness and the positions of shear center, mass center and aerodynamic center have to be right. Those of WISDEM's PreComp are not. It puts the shear center at the tension center, up to 0.55 m from the published one for the
  15 MW blade, and its torsional stiffness is up to 60% too low in the outer half. With these values the iteration gives the wrong twist: -1.4 instead of 3.5 degrees at 10 m/s, and a tip deflection of 16.2 instead of 13.1 m. The other stiffnesses agree with the published
  ones mostly within about 15%.
- The shear flow in the skins and webs of the same layup gives both much better: 5.5 degrees and 11.4 m for the 15 MW blade, and for the 3.4 MW blade 0.0 degrees and 6.7 m, where the published values give -0.4 degrees and 7.0 m. Twist remains sensitive: 0.1 m in the
  position of the shear center matter.
- `Px_af` and the other loads, `r`, `precurve`, `presweep` and `theta` are already variables in RotorSE. A solver around CCBlade and gradframe with exact derivatives of both gives the derivatives of the result by the implicit function theorem.
- The energy hardly changes, so the power curve can keep the straight blades, at least at first.

## Does it help the fatigue in RAWT?

Not clearly, so it is not in the fatigue analysis. RAWT's blades bend already. Their mean shape changes the response to gusts by at most 3% without twist. For twist that follows the gusts, the same turbulent wind went through OpenFAST with ElastoDyn (no twist) and with BeamDyn,
three seeds of 300 s for each speed and with the controller. BeamDyn divided by ElastoDyn, standard deviation / damage equivalent load (exponent 10 for the blade, 4 for the tower):

| | Flapwise moment at the root | Fore-aft moment of the tower |
|---|---|---|
| 3.4 MW, 8 m/s | 1.01 / 1.00 | 1.02 / 1.03 |
| 3.4 MW, 14 m/s | 1.02 / 1.00 | 0.99 / 1.04 |
| 3.4 MW, 20 m/s | 0.99 / 0.97 | 0.96 / 1.00 |
| 15 MW, 8 m/s | 0.85 / 0.89 | 0.86 / 0.91 |
| 15 MW, 14 m/s, seeds 1 and 3 | 1.00 / 1.07 | 1.14 / 1.20 |

- At fixed speed and pitch, twist should raise the response of the 3.4 MW blade by 4 to 16%. With the controller it does not: a blade that twists reacts more to pitch, and the speed varies 15 to 18% less at 14 and 20 m/s.
- For the 15 MW turbine twist lowers the loads at 8 m/s by 9 to 15%, so ElastoDyn is on the safe side there. At 14 m/s it raises the fatigue of the tower by 11 and 29% in the two seeds.
  The reason is not known, and 20 m/s was not evaluated.
- Seed 2 of the 15 MW turbine at 14 m/s has strong vibrations between 250 and 350 s, which raise its flapwise fatigue by 41% and that of the tower to 2.5 times. It is not known whether they are real.
- It does not explain the flapwise loads of the 3.4 MW turbine at 8 m/s that are too high in RAWT (`validation.md`): there, twist changes nothing.
