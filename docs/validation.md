# Validation

## Turbine on land: IEA 3.4 MW

Reference: OpenFAST 5.0.1 with ROSCO, six turbulence seeds of 600 s for each wind speed (TurbSim, Kaimal spectrum, IEC class A, shear exponent
0.2), after 100 s of start-up. Two models: *rigid*, with rigid blades and quasi-steady aerodynamics, which has the same physics as RAWT; and *full*,
with flexible blades, dynamic inflow and unsteady airfoils. The numbers are in `tests/data/openfast_iea34.json`, and
`tests/test_response.py` checks RAWT against them.

RAWT divided by OpenFAST, bending moments at the ground:

| Wind (m/s) | Model | Direction | Mean | Std. deviation | Damage equivalent | Largest |
|---|---|---|---|---|---|---|
| 8 | rigid | fore-aft | 1.13 | 1.06 | 1.06 | 1.24 |
| 8 | rigid | side-side | 1.10 | 0.86 | 0.82 | 0.93 |
| 14 | rigid | fore-aft | 1.02 | 0.97 | 1.03 | 0.99 |
| 14 | rigid | side-side | 1.02 | 1.08 | 1.10 | 1.11 |
| 20 | rigid | fore-aft | 1.04 | 0.96 | 0.97 | 0.97 |
| 20 | rigid | side-side | 0.99 | 0.95 | 0.96 | 1.03 |
| 8 | full | fore-aft | 1.08 | 1.05 | 1.09 | 1.24 |
| 8 | full | side-side | 1.15 | 0.93 | 0.90 | 1.00 |
| 14 | full | fore-aft | 1.06 | 0.88 | 0.94 | 0.96 |
| 14 | full | side-side | 1.02 | 0.96 | 0.97 | 1.04 |
| 20 | full | fore-aft | 1.09 | 0.89 | 0.89 | 0.92 |
| 20 | full | side-side | 0.95 | 0.82 | 0.81 | 0.91 |

The statistical error of the reference is 1 to 3% fore-aft and up to 12% for side-side fatigue at 8 m/s.

Fatigue values of 2026-12-30 replace those of the first version, which were 2 to 7% too low for OpenFAST: the count of cycles had missed peaks at which the
rounded output has two equal values.

What the comparison showed:

- **Damping.** The damping ratio of ElastoDyn refers to the frequency of the tower *without* the nacelle and rotor (`CTSS = 0.01 TwrSSDmp KTSS / (pi FreqTSS(:,1))`).
  For the assembled turbine the ratio is smaller by the ratio of the frequencies: here the input of 1% is 0.52%. RAWT takes the ratio of the assembled
  turbine. With 1% in RAWT the side-side standard deviation came out 6 to 27% too small.
- **Lateral and vertical turbulence** hardly matter: without them, OpenFAST's side-side results changed by less than the statistical error.
- **Close to rated wind speed** a linear model overestimates the largest loads (24% at 8 m/s), because the real thrust stops growing at rated power. The mean is
  too large for the same reason.
- **Flexible blades** increase the accelerations at the top of the tower by 25 to 30% at 14 and 20 m/s, which RAWT does not reproduce yet.
