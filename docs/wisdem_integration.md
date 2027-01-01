# Using RAWT with WISDEM

Questions and answers from 2026-12-30, before any integration work; blades and drivetrain updated on 2026-12-31. WISDEM means its branch `analytic-derivatives`. Since then turbines on land and on monopiles have been connected on WISDEM's branch `rawt`, with fatigue of blades, main shaft and bedplate; its documentation describes the result, and the sections here are the background. Accuracy is from `validation.md`.

## 1. What can RAWT be used for?

| Objective | RAWT today |
|---|---|
| Fatigue | Its main strength: tower, monopile, tower on a floating platform, blades and drivetrain (section 6). Not for members of a platform or mooring lines. |
| Dynamic performance | Natural frequencies, acceleration at the top of the tower, motion of the platform, variation of rotor speed and pitch. |
| Power and energy | Only steady power at one wind speed. RotorSE already has that and the annual energy. |
| Ultimate loads | Partly: the expected largest value in 10 minutes of turbulence and waves. No gusts, faults, shutdowns or breaking waves. |

Against OpenFAST the largest loads are mostly within 15%, also near rated wind speed on fixed foundations. Extreme turbulence, and storm wind on a parked rotor, have not been compared.

## 2. Which load cases?

Design load cases (DLC) of IEC 61400-1 and 61400-3.

| Objective | Load case | Possible now? |
|---|---|---|
| Fatigue | 1.2: normal turbulence, 10 to 12 wind speeds from cut-in to cut-out, weighted by probability | Yes |
| | 6.4: parked or idling | Parked only |
| Performance | The cases of 1.2 | Yes |
| Ultimate | 1.1: normal turbulence, extrapolated to 50 years | Extrapolation is missing |
| | 1.3: extreme turbulence, above all near rated and cut-out | Yes, with the turbulence intensity as a number |
| | 1.6: severe waves in operation | Yes, with linear waves |
| | 6.1: storm of 50 years, parked | Without yaw error and currents |
| | 1.4, 1.5, 2.x to 5.x: gusts, faults, start and shutdown | No: OpenFAST, or static gust loads |

Three to five wind speeds and one or two extreme cases may be enough inside an optimization, with the full set for the final design. RAWT does not apply safety factors.

## 3. Can it run for one component?

No. The fatigue of the tower depends on rotor, controller, nacelle and support, so RAWT needs a tower, a rotor and the mass properties of the nacelle. One component can be *designed* at a time, with the others fixed:

- Tower, monopile, platform and moorings: yes, with analytic derivatives.
- Nacelle: its mass, center of mass and inertia, and the stress factors of shaft and bedplate.
- Blades: chord, twist, mass and stiffness, for the fatigue of blades and drivetrain, with the tower fixed.

## 4. Part of each WISDEM module, or a module of its own?

Recommendation: an optional module of its own. Inside each component module, the model of the whole turbine would be solved several times, and the copies could disagree.

1. The present modules find geometry, stiffness and mass.
2. One RAWT module runs the coupled load cases once.
3. The component modules check strength and fatigue with these loads.

WISDEM already separates properties and performance (`TowerSEProp` and `TowerSEPerf`, and the same for monopile and floating platform). It has a formula for the fatigue of tower stations (`commonse/utilization_constraints.py: fatigue`), which nothing calls. The static load cases should stay, because they cover gusts. Members of the platform would need new load outputs from RAWT.

## 5. What does it cost?

Measured on one computer with 14 cores: IEA 3.4 MW on land, IEA 15 MW on monopile and VolturnUS-S. WISDEM has one static load case, and is without WOMBAT and, on land, LandBOSSE. RAWT has six load cases and 20 elements in the tower, and rigid blades; for blades and drivetrain see section 6.

| | WISDEM, run | WISDEM, partials | RAWT, run | RAWT, partials | RAWT / WISDEM |
|---|---|---|---|---|---|
| Land | 0.2 s | 0.8 s | 1.5 s | 2.7 s | 4 |
| Monopile | 0.4 s | 0.8 s | 8.8 s | 24 s | 27 |
| Floating, strips | 0.5 s | 1.1 s | 12 s | 40 s | 30 |
| Floating, panels | 0.5 s | 1.1 s | 15 s | 143 s | 100 |

The time of WISDEM leaves out the assembly of total derivatives, so the ratios are upper values. Thirty iterations would add about 2, 16, 26 and 80 minutes.

Ways to save time:

- 10 instead of 20 elements: 10 instead of 32 s for each iteration with the monopile, 40 instead of 53 s with the floating platform. The comparisons with OpenFAST on land and with the monopile already use 10; for the floating platform the accuracy has not been checked.
- One process for each load case: 19 instead of 32 s, and 16 instead of 53 s.
- Derivatives only at the heights that matter (now all of them, 624 to 1368 values). Not measured.
- Fewer load cases inside the optimization. The time is roughly proportional to their number.
- Strip theory, except for the shape of the hull and for final checks.
- Optimize with the static cases first, and switch RAWT on for the last steps.

## 6. Fatigue of blades and drivetrain

Written on 2026-12-31, before the integration. Accuracy is in `validation.md`, *Blades and drivetrain*.

| Part | What RAWT finds | What it needs from WISDEM |
|---|---|---|
| Blade root and sections | Moments, with weight, turbulence and motion; damage equivalent loads | Mass and stiffness along the blade, chord, twist |
| Spar caps and trailing edge | Damage, with mean stress | Section properties and points of the component `strains` (`rawt.wisdem.strain_factors`), or a `..._load2stress` output (`blade_factors`) |
| Main shaft | Damage, for angles around the shaft | Area and section modulus (`lss_axial_load2stress`), distance from hub to bearing |
| Bedplate | Damage at the places of WISDEM | `rawt.wisdem.bedplate_factors` runs WISDEM's own frames once with unit loads |
| Main bearings | Life after ISO 281 | Distances and load ratings. WISDEM has no ratings: they are a new input |
| Gearbox | Equivalent torque, ISO 6336 | Only the rating of the gearbox. WISDEM has no model of the teeth |

The strain factors equal those of WISDEM. The bedplate stress agrees with WISDEM's within 0.05% for the 3.4 MW turbine, and 1 to 7% for the 15 MW turbine with 8 places around the tube. These checks need WISDEM and are not among the tests of RAWT.

### Settings and cost

- `blade_shapes=4` for blades, `multiples=8` as well for the drivetrain. A run with 10 wind speeds takes about 30 s with the default of three multiples. `examples/rotor_fatigue.py`, with 5 wind speeds, eight multiples and derivatives, takes 60 s.
- The tower part is the larger one. If only the blades change, RAWT can keep it and repeat the rotor part: 0.4 s for each load case, and 2.5 to 5 s with derivatives.

### Limits

- No starts, stops, emergency stops, faults or yaw error, which matter for drivetrains and partly for blades.
- Where gusts reach stall or rated power, flapwise fatigue loads can be too high, by 31% in the worst case (3.4 MW turbine at 8 m/s), since RAWT assumes a normal distribution. With an exponent of 10 the damage at that speed is then far too high.
- An error of 10% in the load is an error of 2.6 times in the damage with an exponent of 10, and 1.5 times with 4. Relative changes between designs are more reliable than the damage itself.
- Torsion, flutter, buckling and adhesive joints are not covered. Three blades only.
- Derivatives cover blade shape, mass, stiffness, pitch and the stress factors, with the tower and the mean loads on it constant. There are none of blade loads with respect to the tower. Their effect is small: a tower wall that is 10% thicker, or a nacelle that is 10% heavier, changes the fatigue of blades and shaft and the deflection of the tip by less than 0.3%.
- WISDEM does not use its S-N data (`wohler_exp`, `wohler_intercept`) now, so the values in turbine files have to be checked first.
- In WISDEM's model of the 3.4 MW turbine the second bearing is at the axis of the tower and takes all moments, so tilting moments cause no stress in the bedplate.

### Open questions for the integration

1. Where do load ratings of bearings and strengths with safety factors come from?
2. CCBlade now has a correction for the skewed wake (`skewed_wake`, off by default). Should RotorSE use it too? It would change its results.
3. RotorSE can find the blade's deflected shape in balance with its loads (option `aeroelastic_deflection`, in development on WISDEM's `analytic-derivatives` branch, off by default). Should it become the default? For the design gust the tip deflection falls by 13% for the 15 MW and 8% for the 22 MW turbine and rises by 10% for the 3.4 MW one, see `blade_deflection.md`.
