# Validation

The tables are with the average of the rotor loads over the distribution of the wind (`average_wind`) and the correction for the skewed wake (`skewed_wake`), both on by default since 2026-12-31.
Where the text gives ratios that are not in a table, they are from before, and differ by a few percent. *Blades and drivetrain* explains both.

## Turbine on land: IEA 3.4 MW

Reference: OpenFAST 5.0.1 with ROSCO, six turbulence seeds of 600 s for each wind speed (TurbSim, Kaimal spectrum, IEC class A, shear exponent
0.2), after 100 s of start-up. Two models: *rigid*, with rigid blades and quasi-steady aerodynamics, which has the same physics as RAWT; and *full*,
with flexible blades, dynamic inflow and unsteady airfoils. The numbers are in `tests/data/openfast_iea34.json`, and
`tests/test_response.py` checks RAWT against them.

RAWT divided by OpenFAST, bending moments at the ground, with the filter of the speed of the reference (first order, 1.68 rad/s):

| Wind (m/s) | Model | Direction | Mean | Std. deviation | Damage equivalent | Largest |
|---|---|---|---|---|---|---|
| 8 | rigid | fore-aft | 1.09 | 0.93 | 1.00 | 1.14 |
| 8 | rigid | side-side | 1.05 | 1.07 | 1.03 | 1.13 |
| 14 | rigid | fore-aft | 1.02 | 0.99 | 1.05 | 1.00 |
| 14 | rigid | side-side | 1.05 | 1.13 | 1.17 | 1.15 |
| 20 | rigid | fore-aft | 1.02 | 0.98 | 0.98 | 0.97 |
| 20 | rigid | side-side | 1.03 | 1.01 | 1.05 | 1.11 |
| 8 | full | fore-aft | 1.04 | 0.92 | 1.03 | 1.14 |
| 8 | full | side-side | 1.10 | 1.15 | 1.13 | 1.21 |
| 14 | full | fore-aft | 1.06 | 0.90 | 0.95 | 0.97 |
| 14 | full | side-side | 1.04 | 1.00 | 1.03 | 1.08 |
| 20 | full | fore-aft | 1.07 | 0.90 | 0.89 | 0.92 |
| 20 | full | side-side | 0.98 | 0.87 | 0.89 | 0.97 |

The statistical error of the reference is 1 to 3% fore-aft and up to 12% for side-side fatigue at 8 m/s.

Fatigue values of 2026-12-30 replace those of the first version, which were 2 to 7% too low for OpenFAST: the count of cycles had missed peaks at which the
rounded output has two equal values.

What the comparison showed:

- **Damping.** The damping ratio of ElastoDyn refers to the frequency of the tower *without* the nacelle and rotor (`CTSS = 0.01 TwrSSDmp KTSS / (pi FreqTSS(:,1))`).
  For the assembled turbine the ratio is smaller by the ratio of the frequencies: here the input of 1% is 0.52%. RAWT takes the ratio of the assembled
  turbine. With 1% in RAWT the side-side standard deviation came out 6 to 27% too small.
- **Lateral and vertical turbulence** hardly matter: without them, OpenFAST's side-side results changed by less than the statistical error.
- **Changes of the rotor's speed matter for side-side loads.** At 8 m/s the speed varies by 13%, so that the blade passing frequency (0.45 Hz) often meets the tower mode (0.41 Hz). With constant
  speed RAWT was 13% too low for the side-side standard deviation and 17% for fatigue at 8 m/s (rigid model). `wind.SpeedChanges` spreads the loads at multiples of the speed over the frequencies; the spread agrees
  with that computed from the speed signals of OpenFAST, except that these are not normally distributed: at 8 m/s the most frequent speeds are lower than the mean. RAWT is now on the high side for
  side-side loads against the rigid model, by 1 to 17%, and against the full model by 15% at 8 m/s, but 13% on the low side at 20 m/s. That is worse than with constant speed at 14 m/s, where twist of the tower adds to it, see *Blades and drivetrain*. `speed_changes=False` switches this off.
- **Close to rated wind speed** a linear model overestimates the largest loads (20% at 8 m/s), because the real thrust stops growing at rated power. The average over the wind lowers
  fatigue there from 1.14 to 1.03 (rigid) and from 1.17 to 1.06 (full). The two states of the turbine, see *Close to rated wind speed*, which has 4% of the time above rated here, make
  this 1.00 and 1.03, and the largest loads 14% too large.
- **Flexible blades** increase the accelerations at the top of the tower by 25 to 30% at 14 and 20 m/s. This table is for rigid blades in RAWT; with `blade_shapes=4` it reproduces them, see *Blades and drivetrain*.

## Monopile: IEA 15 MW

Reference: OpenFAST 5.0.1 with ROSCO, six seeds of 600 s for each condition, after 100 s of start-up. Wind of IEC class B with shear exponent 0.12,
waves with the wind: Hs 1.3 m / Tp 7.5 s at 8 m/s, 2.3 / 8.1 at 14 m/s, 3.6 / 9.3 at 20 m/s, and between the first two at 10 to 12 m/s. *Waves* is a parked turbine in Hs 6 m / Tp 11 s
without wind; *rigid* and *full* are as above. The pile is clamped at the sea floor, so the soil springs are not part of this comparison. The numbers are in
`tests/data/openfast_iea15_monopile.json`, and `tests/test_monopile.py` checks RAWT against them.

RAWT divided by OpenFAST, bending moments, with the damping described below and the filter of the speed of the reference (second order, 1.0 rad/s):

| Wind (m/s) | Model | Place | Direction | Mean | Std. deviation | Damage equivalent | Largest |
|---|---|---|---|---|---|---|---|
| 0 | waves | sea floor | fore-aft | 1.00 | 0.96 | 0.95 | 0.97 |
| 0 | waves | tower foot | fore-aft | 1.00 | 0.90 | 0.92 | 1.05 |
| 8 | rigid | sea floor | fore-aft | 1.00 | 0.83 | 0.98 | 0.96 |
| 8 | rigid | sea floor | side-side | 1.05 | 0.83 | 0.78 | 0.88 |
| 8 | rigid | tower foot | fore-aft | 1.00 | 0.83 | 0.97 | 0.97 |
| 8 | rigid | tower foot | side-side | 1.05 | 0.86 | 0.92 | 0.97 |
| 10 | rigid | sea floor | fore-aft | 1.03 | 0.86 | 0.91 | 1.04 |
| 10 | rigid | sea floor | side-side | 1.04 | 0.86 | 0.89 | 0.97 |
| 10 | rigid | tower foot | fore-aft | 1.04 | 0.85 | 0.87 | 1.04 |
| 10 | rigid | tower foot | side-side | 1.04 | 0.80 | 0.88 | 0.96 |
| 11 | rigid | sea floor | fore-aft | 1.04 | 0.93 | 0.92 | 1.02 |
| 11 | rigid | sea floor | side-side | 1.02 | 0.88 | 0.94 | 0.97 |
| 11 | rigid | tower foot | fore-aft | 1.04 | 0.93 | 0.91 | 1.01 |
| 11 | rigid | tower foot | side-side | 1.02 | 0.76 | 0.83 | 0.92 |
| 12 | rigid | sea floor | fore-aft | 1.03 | 0.95 | 0.92 | 0.96 |
| 12 | rigid | sea floor | side-side | 1.02 | 0.97 | 1.01 | 1.01 |
| 12 | rigid | tower foot | fore-aft | 1.03 | 0.94 | 0.91 | 0.95 |
| 12 | rigid | tower foot | side-side | 1.02 | 0.87 | 0.92 | 0.96 |
| 14 | rigid | sea floor | fore-aft | 1.04 | 0.97 | 0.93 | 0.97 |
| 14 | rigid | sea floor | side-side | 1.04 | 1.01 | 1.02 | 1.06 |
| 14 | rigid | tower foot | fore-aft | 1.04 | 0.97 | 0.96 | 0.97 |
| 14 | rigid | tower foot | side-side | 1.04 | 0.94 | 0.99 | 1.06 |
| 20 | rigid | sea floor | fore-aft | 1.05 | 0.96 | 0.92 | 0.97 |
| 20 | rigid | sea floor | side-side | 1.04 | 0.95 | 0.94 | 1.01 |
| 20 | rigid | tower foot | fore-aft | 1.05 | 0.95 | 0.96 | 0.92 |
| 20 | rigid | tower foot | side-side | 1.04 | 0.92 | 0.94 | 0.99 |
| 8 | full | sea floor | fore-aft | 0.98 | 0.76 | 0.91 | 0.93 |
| 8 | full | sea floor | side-side | 1.15 | 0.96 | 0.82 | 0.94 |
| 8 | full | tower foot | fore-aft | 0.97 | 0.76 | 0.87 | 0.93 |
| 8 | full | tower foot | side-side | 1.13 | 1.05 | 1.11 | 1.09 |
| 10 | full | sea floor | fore-aft | 1.02 | 0.83 | 0.90 | 1.05 |
| 10 | full | sea floor | side-side | 1.18 | 0.89 | 0.86 | 1.07 |
| 10 | full | tower foot | fore-aft | 1.02 | 0.82 | 0.84 | 1.05 |
| 10 | full | tower foot | side-side | 1.14 | 0.87 | 0.96 | 1.06 |
| 11 | full | sea floor | fore-aft | 1.03 | 0.92 | 0.87 | 1.01 |
| 11 | full | sea floor | side-side | 1.12 | 0.86 | 0.87 | 0.98 |
| 11 | full | tower foot | fore-aft | 1.03 | 0.92 | 0.85 | 1.00 |
| 11 | full | tower foot | side-side | 1.09 | 0.78 | 0.87 | 1.00 |
| 12 | full | sea floor | fore-aft | 1.03 | 0.94 | 0.89 | 1.00 |
| 12 | full | sea floor | side-side | 1.11 | 0.93 | 0.90 | 1.01 |
| 12 | full | tower foot | fore-aft | 1.04 | 0.93 | 0.84 | 0.97 |
| 12 | full | tower foot | side-side | 1.09 | 0.89 | 0.92 | 1.03 |
| 14 | full | sea floor | fore-aft | 1.04 | 0.94 | 0.91 | 0.97 |
| 14 | full | sea floor | side-side | 1.07 | 0.92 | 0.89 | 1.02 |
| 14 | full | tower foot | fore-aft | 1.05 | 0.93 | 0.89 | 0.97 |
| 14 | full | tower foot | side-side | 1.06 | 0.90 | 0.93 | 1.02 |
| 20 | full | sea floor | fore-aft | 1.06 | 0.94 | 0.91 | 0.93 |
| 20 | full | sea floor | side-side | 1.01 | 0.87 | 0.84 | 0.92 |
| 20 | full | tower foot | fore-aft | 1.07 | 0.91 | 0.92 | 0.88 |
| 20 | full | tower foot | side-side | 1.01 | 0.85 | 0.88 | 0.93 |

The statistical error of the reference is 1 to 8%.

What the comparison showed:

- **Damping of the higher modes matters for side-side fatigue.** ElastoDyn applies the damping to its tower modes: the input of 6% gives 0.78% in the first modes of
  tower and pile, but about 3.8% in the second ones (0.8 to 1 Hz). With 0.78% for all modes in RAWT, side-side fatigue at the sea floor at 14 m/s was 32% higher
  than in the rigid model of OpenFAST. RAWT therefore takes a damping ratio that depends on frequency; this table is with
  `damping=[(0.3, 0.0078), (0.6, 0.038)]`. Which damping a real structure has at these frequencies is another question, and the result depends on it.
- **Second modes.** They are at 0.79 and 0.88 Hz in RAWT and 0.89 and 0.97 Hz in OpenFAST, because ElastoDyn has only two assumed shapes for the tower in each direction.
  RAWT gives 0.90 and 0.98 Hz when it is restricted to the same shapes.
- **Side-side at 8 m/s** was 23% too low for the standard deviation and 30% for fatigue at the sea floor (rigid model). With constant speed the loads at the hub agree with OpenFAST, so the reason is that
  the speed changes: see above. With this, and with the filter of the measured speed in ROSCO, 17% and 22% remain at the sea floor, and 14% and 8% at the foot of the tower. The average over the wind makes this 3 to 4% worse. ROSCO does not let the
  rotor turn slower than 5 rpm, which a linear model does not know.
- **Fore-aft at 8 m/s:** the standard deviation is 17% (rigid) to 24% (full) too low, but fatigue only 2 to 13%, which
  points to the slow changes of the wind.
- **The filter of the measured speed matters fore-aft.** With it the standard deviation and fatigue at 14 and 20 m/s are 2 to 8% too low for the rigid model, instead of 7 to 13%, and 6 to 10% for the full one.
- **Flexible blades** increase the side-side accelerations at the top of the tower by 35 to 53%, which RAWT reproduces with `blade_shapes=4, multiples=8`, see *Blades and drivetrain*.

### Close to rated wind speed

Rated wind speed is 10.6 m/s. There the turbine changes between torque control and pitch control. In OpenFAST the pitch angle is above its minimum during 35%, 73% and 94% of the time at 10, 11 and 12 m/s.
A linear model at 11 m/s has the pitch control all the time, also with a pitch angle far below the minimum, and gave 1.6 times the fatigue of OpenFAST at the sea floor.

RAWT therefore takes a mix of two states, if each of them has more than 1% of the time (`Fixed._split_case`):

- The mean wind at the rotor is normally distributed, and the part of the time above rated follows from that: 24%, 64% and 90%.
- Each state has the mean wind during its part of the time, and its own linear model.
- The mean wind in a state varies less than over the whole time. The slow changes that lead to the other state are taken out of the spectrum, such that the variance is that of the cut normal distribution.
- The swings between the means of the two states are added, with the spectrum of what was taken out.

No number in this is fitted. Fatigue at the sea floor (MNm, rigid model, slope 4):

| Wind (m/s) | OpenFAST | One linear model | Two states |
|---|---|---|---|
| 10 | 82 | 91 | 75 |
| 11 | 87 | 141 | 80 |
| 12 | 89 | 85 | 82 |

The standard deviation of the pitch angle is 1.9, 2.9 and 2.8 degrees, against 2.1, 2.9 and 2.6 in OpenFAST. At 10 and 11 m/s the side-side standard deviation at the foot of the tower is 20 to 24% too low, as at 8 m/s.
The largest loads are those of the state where they are larger. Floating turbines are not split: their platform moves with the change of the state, which has not been studied.

## Blades and drivetrain: IEA 3.4 MW on land and IEA 15 MW on a monopile

Reference: the same turbines and conditions as above, six seeds each, with rigid blades and with flexible blades (*flex*), both with steady aerodynamics, and *full*, with flexible blades, dynamic inflow and unsteady airfoils.
The numbers are in `tests/data/openfast_blades.json`, and `tests/test_fatigue.py` checks RAWT against them.

RAWT divided by OpenFAST *flex*, with `blade_shapes=4, multiples=8`: standard deviation / damage equivalent load (exponent 10 for the blades, 4 for the rest; displacements of the tip: standard deviation only).

| Load | Land, 8 m/s | Land, 14 m/s | Land, 20 m/s | Monopile, 8 m/s | Monopile, 14 m/s | Monopile, 20 m/s |
|---|---|---|---|---|---|---|
| Blade root, edgewise | 1.01 / 1.01 | 1.01 / 1.00 | 1.02 / 0.99 | 1.00 / 0.99 | 1.01 / 1.00 | 1.00 / 0.98 |
| Blade root, flapwise | 1.05 / 1.26 | 0.97 / 1.01 | 0.99 / 1.02 | 0.89 / 1.05 | 0.99 / 1.07 | 0.97 / 1.01 |
| Blade at 31%, edgewise | 1.01 / 1.00 | 1.02 / 1.03 | 1.02 / 0.98 | 1.00 / 0.96 | 1.01 / 1.00 | 1.00 / 0.96 |
| Blade at 31%, flapwise | 1.09 / 1.31 | 0.94 / 1.00 | 0.98 / 1.05 | 0.92 / 1.08 | 0.98 / 1.09 | 0.94 / 0.99 |
| Blade at 61%, edgewise | 1.03 / 1.03 | 1.02 / 1.02 | 1.02 / 0.99 | 1.01 / 0.98 | 1.04 / 1.05 | 1.04 / 1.03 |
| Blade at 61%, flapwise | 1.11 / 1.30 | 0.92 / 0.99 | 0.96 / 1.03 | 0.93 / 1.07 | 0.98 / 1.08 | 0.91 / 0.95 |
| Thrust | 0.97 / 1.11 | 0.92 / 1.03 | 0.98 / 0.99 | 0.82 / 0.96 | 0.94 / 0.98 | 0.91 / 0.95 |
| Shaft, side force | 0.88 / 0.97 | 1.17 / 1.40 | 1.06 / 1.18 | 0.91 / 0.84 | 0.97 / 0.94 | 0.95 / 0.92 |
| Shaft, vertical force | 0.93 / 0.88 | 0.97 / 0.99 | 0.97 / 1.00 | 1.01 / 1.03 | 1.08 / 1.17 | 1.04 / 1.12 |
| Torque | 0.89 / 1.11 | 0.83 / 0.90 | 0.92 / 0.94 | 0.83 / 0.91 | 1.12 / 1.14 | 0.86 / 0.91 |
| Hub, tilt moment | 1.01 / 1.10 | 1.01 / 1.11 | 1.05 / 1.10 | 1.06 / 1.16 | 0.97 / 1.09 | 1.00 / 1.06 |
| Hub, yaw moment | 1.06 / 1.12 | 0.96 / 1.06 | 0.97 / 1.06 | 0.95 / 1.13 | 0.94 / 1.09 | 1.02 / 1.08 |
| Shaft, bending in the turning frame | 1.05 / 1.04 | 0.99 / 0.96 | 0.98 / 0.95 | 1.02 / 1.00 | 0.99 / 0.96 | 1.00 / 0.97 |
| Tip, out of plane | 1.07 | 0.92 | 0.98 | 0.89 | 0.97 | 0.93 |
| Tip, in plane | 0.94 | 1.00 | 1.00 | 0.92 | 0.99 | 0.95 |

What the comparison showed:

- **Blades at 14 and 20 m/s:** standard deviations and fatigue are within 10%, for rigid and for flexible blades. Against *full* the ratios are 0.89 to 1.07.
- **Average over the wind.** At 8 m/s the blades of the turbine on land are close to stall, and gusts reach rated power. The change of the flapwise moment with the wind is then 29% smaller as an average over the wind at the blades than at the mean wind,
  and 1 to 5% smaller elsewhere. RAWT therefore uses averages (statistical linearization, as for the drag of water). Speed and pitch follow the wind only in part, as far as the response of rotor and controller itself
  says. Nothing in this is fitted to OpenFAST. The flapwise fatigue at the root went from 1.48 to 1.37, the tilt moment of the hub from 1.27 to 1.13, and the bending of the shaft from 1.22 to 1.04. `average_wind=False` switches it off.
  The average leaves out that the load of a section can jump when it stalls, which makes the change of the thrust 3 to 8% too large at 8 m/s and 2 to 4% at 14 m/s.
- **Skewed wake.** The wake of a tilted rotor leans, and the induced velocity is larger on that side. With the correction of AeroDyn, now also in CCBlade, the flapwise moment once per revolution in steady wind of 8 m/s, with rigid blades, is
  354 kNm in RAWT and 342 in OpenFAST; without it 457 and 432. In turbulence it changes fatigue by only 1 to 2%. An earlier version of this document named the missing correction as the reason for the excess at 8 m/s; that was wrong.
- **Turbine on land at 8 m/s:** flapwise fatigue is still 26 to 31% too high (37 to 43% before the two states close to rated wind speed). Stall and rated power limit the load in OpenFAST, whose slow part reaches only about two standard deviations; RAWT assumes a normal distribution.
  This is on the safe side here, but with an exponent of 10 it is 20 to 40 times the damage at this wind speed.
- **Multiples of the blade passing frequency.** The default of three is enough for blades and towers, but not for shaft forces, torque and the acceleration of the nacelle, which have parts above the third multiple. For the monopile
  turbine at 14 m/s the fatigue ratio of the torque is 0.35 with three and 1.14 with eight, and that of the side force 0.56 and 0.94. The torque varies by only 0.2% of its mean here, so its errors matter little for the gearbox.
- **Side force on the shaft on land** is up to 40% higher than in OpenFAST for fatigue with eight multiples, at 14 m/s. The reason is twist of the tower, at 1.1 to 2.2 Hz, which ElastoDyn does not have: with a tower that cannot twist the ratio in RAWT is 1.00
  (1.02 instead of 1.78 with rigid blades). A real tower twists, so RAWT keeps it. For the monopile, whose pile twists in OpenFAST too, the results agree with twist.
- **Inertia of the rotor.** The torque of the shaft depends on the difference of large numbers. With blades from the windIO file, whose mass is about 5% less than in the model for OpenFAST, the torque of the 15 MW turbine varied five times too much at first.
  RAWT now gives the hub what the blades do not have of the inertia of the rotor (option `rotor: {inertia: ...}`).
- **Shapes.** Four for each blade are enough: six or eight change the results by at most 1.5%.
- **Regular and random loads together** (`statistics.damage_equivalent_mixed`) agree with counted cycles of simulated signals within 8%. Dirlik's formula alone is up to 55% too high for them.

### Flexible blades and the tower

`blade_shapes=4` with three multiples, against *flex*. The default is rigid blades, which take a quarter of the time or less.

| Turbine | Direction | Fatigue, rigid blades in RAWT (8, 14, 20 m/s) | Fatigue, flexible blades in RAWT |
|---|---|---|---|
| Land, ground | fore-aft | 1.02, 1.03, 0.95 | 1.00, 1.04, 0.96 |
| Land, ground | side-side | 0.98, 1.12, 0.96 | 0.98, 1.04, 0.92 |
| Monopile, tower foot | fore-aft | 0.99, 0.92, 0.96 | 0.97, 0.94, 0.94 |
| Monopile, tower foot | side-side | 1.16, 1.05, 0.94 | 1.05, 0.99, 0.91 |

Standard deviation of the acceleration at the top of the tower, against *flex*:

| Turbine | Direction | Rigid blades, 3 multiples | Flexible, 3 multiples | Flexible, 8 multiples |
|---|---|---|---|---|
| Monopile | fore-aft | 0.99, 1.04, 1.01 | 0.98, 0.96, 0.97 | 1.03, 1.03, 1.04 |
| Monopile | side-side | 0.64, 0.63, 0.65 | 0.43, 0.44, 0.50 | 0.87, 0.91, 0.90 |
| Land | fore-aft | 0.82, 0.85, 0.83 | 0.89, 0.98, 0.96 | |
| Land | side-side | 1.05, 1.05, 0.94 | 1.05, 1.02, 0.94 | |

Most of the side-side acceleration of the monopile turbine is at 2 to 3 Hz, above the third multiple. Below 1.3 Hz the model with flexible blades is within 8% with three multiples, and that with rigid blades 24 to 40% too high,
so that its better total comes from two errors that cancel in part.

## Floating platforms: OC3 spar and VolturnUS-S

Reference: RAFT with strip theory and strips of 1 m. Its tower is rigid, so RAWT's was made 20 times stiffer. Waves only: JONSWAP with peak factor 1, Hs 6 m, Tp 10 s. The density
of the solid ballast was changed by 0.4% (OC3) and 3% (VolturnUS-S) so that the platforms float at the draft of the input. `tests/test_floating.py` checks these numbers.

| Platform | Result | RAFT | RAWT |
|---|---|---|---|
| OC3 spar | surge (m), std. deviation | 0.6900 | 0.6886 |
| | heave (m) | 0.1294 | 0.1294 |
| | pitch (deg) | 0.3654 | 0.3644 |
| | frequencies (Hz): surge, heave, pitch, yaw | 0.0080, 0.0325, 0.0336, 0.1537 | 0.0080, 0.0325, 0.0336, 0.1537 |
| VolturnUS-S | surge (m), std. deviation | 0.4741 | 0.4716 |
| | heave (m) | 0.3900 | 0.3916 |
| | pitch (deg) | 0.1801 | 0.1756 |
| | frequencies (Hz): surge, yaw, pitch, heave | 0.0072, 0.0112, 0.0395, 0.0606 | 0.0072, 0.0112, 0.0395, 0.0606 |

Mooring forces and tensions at rest agree with MoorPy to six digits.

What the comparison showed:

- **Draft.** RAFT computes the loads of the waves at the mean position, RAWT (like OpenFAST by default) at that of the input. Without the change of ballast the OC3 spar
  rests 0.67 m deeper, and its motions in RAFT are 2 to 3% smaller. RAWT warns if the mean heave is more than 0.5 m.
- **Ends of pontoons.** RAWT leaves out the added mass and drag of faces that touch another member. In RAFT the added masses of both ends of a rectangular member cancel
  each other because of a missing absolute value, and their drag counts. This is the likely reason for the difference in pitch of the VolturnUS-S.

## VolturnUS-S in OpenFAST

Reference: OpenFAST 5.0.1 with ROSCO, the model of the IEA 15 MW turbine on the VolturnUS-S platform: MoorDyn, first-order loads from WAMIT, flexible blades, dynamic
inflow and unsteady airfoils. TurbSim wind of class B, JONSWAP waves (Hs 1.3, 2.3 and 3.6 m at 8, 14 and 20 m/s; 6 m with waves only). Four seeds, three at 20 m/s, of 1200 s
after 300 s (waves only: 2000 s); fatigue and largest values are averages over pieces of 600 s. `tests/test_floating.py` checks these numbers.

RAWT got these inputs from the OpenFAST model, because the example file differs from it: mass, center of mass and volume of the platform; the tower (1467 t instead of 1250 t);
the drag, which in the OpenFAST model is quadratic in the platform's own velocity (diagonal of `AddBQuad`, here `turbine.platform_drag`) instead of Morison's equation, the drag of the tower in the wind
(coefficient 0.5, but 0 in the example file), and drag and added mass of the mooring lines; the damping of the tower, see below; and the gains and filters of the controller. In this table the tower of RAWT also has no twist and no shear deformation, as in
ElastoDyn; what this changes is explained below.

| Result | OpenFAST | Strips | Panels |
|---|---|---|---|
| period of heave (s) | 20.7 | 16.7 | 20.4 |
| period of pitch (s) | 28.9 | 27.1 | 28.5 |
| tower frequency, fore-aft (Hz) | 0.49 | 0.52 | 0.49 |

Ratios of RAWT to OpenFAST, strips / panels:

| Wind (m/s) | surge, std. | heave, std. | pitch, std. | fore-aft moment, std. | fore-aft fatigue | fore-aft, largest | side-side, std. | side-side fatigue |
|---|---|---|---|---|---|---|---|---|
| waves only | 0.98 / 1.00 | 0.82 / 1.02 | 0.54 / 1.00 | 0.68 / 0.99 | 0.75 / 0.99 | 0.84 / 1.02 | | |
| 8 | 0.93 / 0.93 | 0.81 / 0.93 | 0.99 / 0.99 | 1.01 / 1.01 | 1.07 / 1.08 | 1.15 / 1.14 | 1.07 / 1.09 | 1.03 / 1.07 |
| 14 | 1.09 / 1.09 | 0.85 / 1.02 | 0.90 / 0.92 | 0.94 / 0.99 | 1.02 / 1.10 | 1.03 / 1.06 | 1.02 / 1.03 | 0.98 / 1.01 |
| 20 | 1.17 / 1.17 | 0.78 / 0.96 | 0.93 / 0.96 | 0.93 / 1.07 | 0.95 / 1.10 | 0.94 / 1.02 | 0.93 / 0.94 | 0.89 / 0.93 |

The moments are those at the foot of the tower. The statistical error of the reference is 4 to 9% for surge and pitch, 1 to 7% fore-aft, and 6 to 14% side-side.
The mean surge agrees within 0.8 m, the mean pitch within 0.06 degrees, and the mean heave within 0.05 m.
The standard deviation of the speed of the rotor is 0.98, 0.97 and 1.04 times that of OpenFAST at 8, 14 and 20 m/s.

**Close to rated wind speed** the turbine changes between torque and pitch control, as on a monopile, but the platform moves too slowly to follow. Two separate states with their own mean
positions would be wrong. `response.MixedDynamics` has the loads of both states at once: each with its share of the time and its own changes of the wind, and the jump between their mean thrusts. The
damping by the motion is the average of both.

Above rated power the torque is at its limit, but in OpenFAST it falls below 99% of it during 52%, 31% and 9% of the time at 11, 12 and 14 m/s. ROSCO's torque control takes over when the
speed of the rotor is below what it aims for, and its smoother of the setpoint puts that close to rated speed if the pitch angle is close to its lower limit. Torque and pitch then both act
on the speed, which moves the pitch angle less and damps the platform. `control.Controller` has this as a part of the gain of the torque control, and `Fixed._torque_share` finds the
part from the turbulence and the distance to the limit: 0.49, 0.38 and 0.25 in the state above rated at 10, 11 and 12 m/s, and 0.10 at 14 m/s. In OpenFAST it is about 0.48, 0.30, 0.24 and 0.09.
Nothing is fitted. Ratios of RAWT (strips) to OpenFAST with three seeds, with one linear model → with both states → also with the torque control:

| Wind (m/s) | surge, std. | pitch, std. | fore-aft moment, std. | fore-aft fatigue | fore-aft, largest |
|---|---|---|---|---|---|
| 10 | 1.39 → 1.22 → 1.06 | 1.69 → 1.28 → 1.07 | 1.77 → 1.30 → 1.12 | 1.48 → 1.29 → 1.17 | 1.38 → 1.17 → 1.13 |
| 11 | 2.28 → 1.31 → 0.97 | 3.67 → 1.55 → 0.97 | 3.40 → 1.49 → 1.01 | 2.86 → 1.42 → 1.09 | 1.86 → 1.30 → 1.13 |
| 12 | 1.42 → 1.16 → 0.93 | 1.93 → 1.39 → 0.98 | 1.87 → 1.38 → 1.02 | 1.72 → 1.36 → 1.11 | 1.51 → 1.30 → 1.15 |

With panels, fatigue is 1.22, 1.15 and 1.18 times that of OpenFAST. The mean surge and pitch agree within 8%. The standard deviation of the speed of the rotor is 7 to 26% too low. The turbines on land
and on the monopile change by 2% or less at the tower, since there is little motion to damp.

Tension of the mooring lines at the platform, from other runs of the same model (three seeds, two at 20 m/s, and four with waves only), for the line against the wind, strips / panels:

| Wind (m/s) | OpenFAST: mean, std., largest (MN) | mean | std. | largest |
|---|---|---|---|---|
| waves only | 2.42, 0.05, 2.56 | 0.99 / 0.99 | 1.12 / 1.07 | 1.00 / 1.00 |
| 8 | 3.50, 0.34, 4.32 | 1.00 / 1.00 | 0.93 / 0.92 | 1.01 / 1.01 |
| 14 | 3.50, 0.26, 4.22 | 1.00 / 1.00 | 1.08 / 1.08 | 1.03 / 1.04 |
| 20 | 3.19, 0.12, 3.57 | 0.98 / 0.98 | 1.25 / 1.27 | 1.02 / 1.02 |

The largest tension of the other two lines agrees within 3% too. The large deviation at 20 m/s is that of the surge. Slack lines and snap loads are outside of a linear model, and no storm has been compared.

What the comparison showed:

- **Strips or panels.** Strip theory is good for the slow motions in wind: its pitch and surge are as close as those of the panel method. In the band of the waves it is not good enough
  for this platform with its large pontoons: pitch in waves is 46% too low, the tower moment 32% too low, and the period of heave 4 s too short. The panel method removes these differences. For
  the OC3 spar the two methods agree within 3% in surge and pitch.
- **Slow surge.** Against rigid blades, with twelve seeds for each speed, the ratio is 1.00, 1.06 and 1.24 at 8, 14 and 20 m/s, with errors of 0.03, 0.05 and 0.04. So the excess at 14 m/s in the table is mostly chance,
  but at 20 m/s it is real. The slow wind of the TurbSim files, averaged over the rotor, explains 4% of it. The excess is in the resonance: from 0.0075 to 0.009 Hz the
  surge for the same wind is 1.4 times that of OpenFAST at 14 and 20 m/s, and from 0.009 to 0.012 Hz only 0.8 times. The peak of RAWT is narrower, and its frequency 1 to 3% lower than in free decays in OpenFAST (0.0089 against 0.0091 Hz at 14 m/s,
  0.0083 against 0.0086 at 20 m/s). A probable reason, not tested, is that the stiffness of the moorings changes during slow surge (97 kN/m at 12 m, 121 at 18 m), which a linear model does not know.
- **Drag of the tower** moves the platform by 1.2 m at 20 m/s. Without it the mean surge was 1.1 m too small there and the mean moment 13% too low.
- **The drag of the mooring lines matters.** Without it surge at 14 m/s is 24% larger in OpenFAST (three seeds, with an error of 11%) and 15% in RAWT. In waves of 6 m, see below, it lowers surge by 11% and pitch by about 30% in both codes.
- **Drag by relative velocity is much larger in waves.** Morison's equation with coefficients that give the same quadratic drag in surge has 11 to 16% less surge and pitch in waves of 6 m, because the water moves too.
  This is a difference between the inputs, not between the codes, and Morison's equation is the more physical of the two.
- **Fore-aft loads are on the high side** with the panel method, by 8 to 15% for fatigue in wind.
- **Twist of the tower raises side-side fatigue.** The tower of ElastoDyn cannot twist. In RAWT it does by default, like a real tower: the yaw moment of the rotor in turbulence twists it, and the
  nacelle, whose center of mass lies beside the axis, then pushes the tower sideways. With the torsional stiffness that belongs to the bending stiffness of this tower, side-side fatigue at the foot
  is 1.69, 1.36 and 1.22 times that of OpenFAST at 8, 14 and 20 m/s, instead of 1.08, 1.11 and 1.00 without twist (panels; both with the controller of the example file, and without drag and dynamics of the lines). OpenFAST with a tower of ElastoDyn on a floating platform is therefore
  not on the safe side for this load. The yaw moment itself agrees within about 10% with OpenFAST for the turbine on land at 14 and 20 m/s. For the monopile,
  where the pile of SubDyn does twist in OpenFAST, RAWT agrees in all bands of frequency at 14 and 20 m/s only with twist.
- **Dynamics of the mooring lines damp the tower.** ElastoDyn's damping of 1% refers to the frequency of each assumed shape for the tower alone, here 1.25 and 4.0 Hz. For the turbine on the platform that is only 0.4% in the side-side mode at
  0.52 Hz. Free decays in OpenFAST with rigid blades have about 1%, and most of the difference comes from inertia and drag of the mooring lines. `rawt.lines` computes both. With the lines in it, and the damping of ElastoDyn as it is, the
  tower mode is at 0.52 Hz as in OpenFAST, instead of 0.53. Without them side-side fatigue at 8 m/s would be 20% higher. `line_dynamics=False` leaves them out.
- **Rigid blades.** Against OpenFAST with rigid blades, without dynamic inflow and unsteady airfoils, with twelve seeds, the ratios of the side-side fatigue are 0.81, 0.98 and 0.96 (error 0.02 to 0.03), and those fore-aft 1.07, 1.03 and 0.99.
- **Side-side at 8 m/s** remains 11% too low for the standard deviation and 19% for fatigue against rigid blades. The roll of the platform (0.035 Hz) contributes 10.2 MNm in OpenFAST, with an error of 0.8, and 8.5 in RAWT; the tower mode
  (0.44 to 0.6 Hz) 5.8 (error 0.3) and 4.9.
  The method for fatigue is not the reason: the cycles counted in OpenFAST's signals give 0.99 (error 0.03) times the fatigue of steady random signals with the same spectrum, although the vibration of the tower changes with
  the speed of the rotor.
- **The controller decides the speed of the rotor.** The pitch gains of the example file (from RAFT) are about 20% (proportional) and 40% (integral) lower than those of the OpenFAST model, and the file has no
  filters. With them the speed varied 1.5 times as much as in OpenFAST with rigid blades at 14 and 20 m/s. The gains alone do not help: ROSCO also filters the motion of the nacelle (low-pass at 0.213 rad/s, high-pass at 0.0104 rad/s), and
  without that filter the feedback excites the pitch mode of the platform, in OpenFAST too. With the gains and the filters the bands of frequency agree, also in the pitch of the blades and in the
  fore-aft mode of the tower, whose moment was only half of that in OpenFAST before. Use the filters of the controller for floating turbines: `control` in the README.

### Slow wave forces of second order

Waves of 6 m and 10 s without wind, with the difference frequencies of second order in both codes. RAWT has them from the WAMIT table that OpenFAST used, or computes them
(`slow_forces=True`) without any data from WAMIT. `tests/test_floating.py` checks these numbers.

| Result | OpenFAST | RAWT, first order only | RAWT, table of WAMIT | RAWT, computed |
|---|---|---|---|---|
| mean surge (m) | 2.28 | 0.43 | 2.35 | 2.29 |
| surge, std. (m) | 1.28 | 0.47 | 1.30 | 1.30 |
| heave, std. (m) | 0.52 | 0.48 | 0.54 | 0.53 |
| pitch, std. (deg) | 0.62 | 0.33 | 0.62 | 0.62 |
| fore-aft moment at the foot of the tower, std. (MNm) | 72 | 66 | 72 | 72 |
| fore-aft fatigue (MNm) | 139 | 130 | 137 | 137 |

- Slow forces decide the surge, the mean offset and the pitch in high waves, and hardly change the fatigue of the tower.
- Newman's approximation alone, which only needs the mean drift, is good for surge but not for pitch, which is almost as small as without slow forces.
- Slender-body theory alone misses most of the drift in surge, which comes from scattered waves. With the added mass of the input its slow pitch is 0.30 instead of 0.48 degrees; with that of
  the panel method it is 0.48 to 0.49 (with Morison's drag). So RAWT combines both: strips scaled to the panels, and the drift in surge and sway from the waves far away.
- Without drag of the mooring lines, surge is 1.43 m in OpenFAST and 1.46 m in RAWT, and pitch 0.88 and 0.92 degrees.
- The largest values are those of a normal distribution. Slow drift has a longer tail, so extreme offsets are too low.
