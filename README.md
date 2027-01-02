# RAWT: Response Amplitudes for Wind Turbines

Frequency domain analysis of onshore, monopile and floating wind turbines with exact derivatives, built on OpenMDAO,
[gradframe](https://github.com/gbarter/gradframe) and CCBlade 2.

**In development.** Turbines on land and on monopiles work: response to turbulent wind and waves, with fatigue and extreme loads. Floating
turbines work with strip theory or a panel method and are compared with OpenFAST in `docs/validation.md`; see `PLAN.md` for what is missing.

## Turbines on land

```python
import rawt
from rawt.fixed import Onshore

a = Onshore(rawt.read("examples/IEA-3.4-130-RWT.yaml", "examples/onshore.yaml"))
r = a.run()                               # 0.3 s for each load case
r["moment_del"][0, 0]                     # damage equivalent moments at the ground, fore-aft and side-side (Nm), first load case
r["frequency"], r["motion_std"], r["moment_max"]
J = a.derivatives(["moment_del"])         # exact, with respect to diameter, thickness and nacelle
```

Included: turbulence with the spectrum and coherence of IEC 61400-1 as seen by turning blades, blade element momentum loads and
their derivatives (CCBlade), pitch and torque control with the filters of ROSCO, random changes of the rotor's speed, tower shadow and shear, gyroscopic loads, tower drag, geometric stiffness.
Blades are rigid by default; `Onshore(t, blade_shapes=4)` lets them bend, which matters for the acceleration of the nacelle, for blades and the drivetrain.
`workers=4` solves four load cases at the same time, in 40 to 60% of the time, with up to 2 GB for each. `like=a` takes the steady states of the rotor from another
analysis if nothing that they depend on has changed. Neither changes any result.
Not included: dynamic inflow, wind from the side, lateral and vertical turbulence, transients such as gusts and shutdowns.

`rawt.omdao` has OpenMDAO components, and `examples/optimize_tower.py` uses them to find the lightest tower with limits on fatigue, stress and
frequency, in under a minute.

### Fatigue of welds

`rawt.welds` has the S-N curves of DNVGL-RP-C203 with two slopes, for a random stress with the distribution of ranges by Dirlik, and stress concentrations at steps of the
wall and kinks of the surface:

```python
from rawt.welds import Curve

curve = Curve.dnv("D", "air")                                     # butt weld around a tube; or "seawater" with cathodic protection, or "corrosion"
stress = r["moment_spectral"][:, 0, 0].T / modulus**2             # moments of the spectrum of the stress at the ground, for each load case
curve.utilization(stress * curve.size_factor(wall)**2, seconds)   # stress over that for failure, with the seconds of each load case in the lifetime
```

## Turbines on monopiles

```python
from rawt.fixed import Monopile

a = Monopile(rawt.read("examples/IEA-15-240-RWT.yaml", "examples/monopile.yaml"))
r = a.run()                               # moments at a.heights, from the tip of the pile to the top of the tower
J = a.derivatives(["moment_del"])         # also with respect to pile_diameter and pile_thickness
```

In addition to the above: any number of long-crested seas with their own directions (JONSWAP or Pierson-Moskowitz), loads from Morison's equation with
the diffraction correction of MacCamy and Fuchs, drag linearized with the motion caused by all waves and the wind together, added mass, sea water inside the pile,
and soil as springs along the pile, with damping. The derivatives include the change of the linearized drag.
The damping ratio of the structure is one number, or a list of (Hz, ratio), such as `Monopile(t, damping=[(0.3, 0.01), (0.6, 0.03)])`.
Not included: currents, breaking and nonlinear waves, loads above the still water line, damping by radiated waves, scour and marine growth.

`examples/optimize_monopile.py` finds the lightest tower and pile together.

## Floating turbines

```python
from rawt.floating import Floating

a = Floating(rawt.read("examples/VolturnUS-S.yaml"))      # an input file of RAFT, or a windIO file with options
r = a.run()                                               # about 1 s for each load case
r["platform_mean"], r["platform_std"], r["tension_mean"], r["tension_max"]  # at the origin: surge, sway, heave (m), roll, pitch, yaw (rad)
r["moment_del"][0, 0]                                     # at the foot of the tower
```

A rigid platform carries the flexible tower. Included: the mean position on elastic catenary moorings with large offsets, hydrostatics, strip theory with the pressure on the
ends of the members, and for circular members the correction of MacCamy and Fuchs; drag linearized with the motion caused by all waves and wind; drag of the mooring lines, which are assumed to pass through positions of equilibrium
(`transverse_drag` and `tangential_drag` of the line types; `line_drag=False` leaves it out); inertia of the lines and waves along them, which damp the tower
(`transverse_added_mass` and `tangential_added_mass`; `line_dynamics=False` leaves them out); and the feedback of the nacelle
motion to the pitch angle (`RotorModel.floating_gain` has the tuning rule of ROSCO for it). There is a warning if the platform is unstable with its controller, since the results
then have no meaning. Ballast without a density is sea water that keeps the platform at its draft.
Strip theory is the default. With `Floating(turbine, panels=True)` the loads on the members come from the panel method of
[pyHAMS 2](https://github.com/NLRWindSystems/pyHAMS/tree/v2), including radiation damping and the interaction of the members, and strips only add the drag. It needs no
coefficients of added mass, and derivatives work the same way. `panels=["outer_column"]` does so for some members only.
Strips are enough for spars, for the slow motions in wind and for early design. Use panels for platforms with large pontoons, where strips miss the period of heave, the pitch and the
tower loads in waves (see `docs/validation.md`), and to optimize the shape of a hull.
In high waves the mean drift and the slow forces of second order decide the surge. `Floating(turbine, panels=True, slow_forces=True)` computes them, with derivatives, and
`slow_forces="platform.12d"` reads them from a table of WAMIT. For the VolturnUS-S one load case, with the preparation, takes 3 s with strips, 7 s with panels and 12 s with slow forces; `derivatives()` with its
default results takes 7, 32 and 56 s.
Not included yet: derivatives of the largest motions and line tensions, lines with several segments, flexible platforms and currents.
Loads in waves are those of the platform at the draft of the input, so check that the mean heave is small.

```python
a.design                                                  # tower, members of the platform (ends, outer, t, ballast) and moorings, by name
J = a.derivatives(["moment_del", "platform_std"])         # exact, including the change of the mean position, the drag and the variable ballast
J["platform_std", "outer_column1_outer"]                  # (case, motion, value of the input)
```

`examples/optimize_floating.py` moves and resizes the outer columns of the VolturnUS-S together with the walls of the tower, for the lowest mass of steel.
Two natural frequencies that are almost the same, such as surge and sway, have derivatives that change suddenly: use their sum or limits on both.

## Blades and drivetrain

```python
from rawt.fatigue import Bearing, Detail, Gearbox, RotorFatigue, shaft_factors, two_bearings

a = Onshore(turbine, blade_shapes=4, multiples=8)         # or Monopile, Floating; the blades bend in 4 shapes each
f = RotorFatigue(a, details, bearings, Gearbox(), sections=(0.0, 0.5))
r = f.run()
r["root", "del"], r["root", "damage"]                     # damage equivalent loads in each load case, and damage in the lifetime
r["root", "max"]                                          # largest load in 10 minutes in each load case, also for the deflection of a tip
r["bearing 1", "life"], r["gearbox", "equivalent"]        # years, Nm
J = f.derivatives([("root", "damage")])                   # exact, with respect to chord, twist, mass and stiffness of the blade, pitch and the factors
```

A `Detail` is a stress, or a load, as a sum of loads at the hub (bedplate), in the turning shaft or in sections of a blade. The factors come from a model of the part. `rawt.wisdem` makes them from results of WISDEM for spar caps, trailing edges
and the bedplate, and `shaft_factors` for a shaft. Included: weight of the blades, wind shear and tower shadow, which repeat with each revolution, together with turbulence and the motion of tower and controller; mean stress of laminates; life of
bearings (ISO 281) and an equivalent torque for gears (ISO 6336). `rawt.omdao.RotorFatigue` is the OpenMDAO component, and `examples/rotor_fatigue.py` an example, which takes about a minute.
Strengths and S-N curves are inputs that RAWT cannot check. Safety factors can be part of them, and `Detail.mean_factor` is a separate one for the mean strain.
The largest load is the mean, plus that of the random part, plus the amplitude of the part that repeats, as if they came together. It has not been compared with OpenFAST.
Not included: torsion of the blades, dynamic inflow, starts, stops, faults and yaw error. It needs three blades. The derivatives with respect to the blades keep the tower, and the mean thrust on it, constant.
Loads of the rotor are averages over the distribution of the wind at the blades (`average_wind=False`: at the mean wind only), with a correction for the skewed wake of a tilted rotor (`skewed_wake=False` leaves it out).
`rawt.deflection.BentBlade` finds the mean shape of the bent and twisted blades in balance with their loads, see `docs/blade_deflection.md`; the fatigue analysis does not use it.
Mass and stiffness of the blades come from the windIO file, or from the option `blade`; see `docs/validation.md` for comparisons with OpenFAST.

## Input

```python
import rawt

t = rawt.read("examples/OC3spar.yaml", dict(site=dict(depth=320.0)))        # RAFT input file, with another water depth
t = rawt.read("examples/IEA-3.4-130-RWT.yaml", "examples/onshore.yaml")     # windIO file and RAWT options
print(t)
t.rotor.blade.chord, t.tower.outer, t.control.pitch_kp, t.site.depth
```

Both formats give the same `rawt.Turbine`. Options are a file or a dictionary, and replace values of the turbine file. windIO
has no place for the site, load cases, frequencies, and the mass of the rotor and nacelle, so these come from the options:

```yaml
site: {shear: 0.2, rho_air: 1.225}
frequencies: {min: 0.002, max: 0.5}          # Hz
rna: {mass: 1.7e5, cg: [-1.6, 0.0, 1.2], inertia: [2.9e7, 1.8e7, 1.8e7, 0, 0, 0]}
rotor: {inertia: 2.87e7, generator_inertia: 9.9e6, efficiency: 0.94, hub_mass: 8239}     # both inertias about the rotor's shaft
blade: {grid: [...], mass: [...], flap_stiffness: [...], edge_stiffness: [...], twist: [...], damping: 0.03}     # if windIO has no elastic_properties, see examples/onshore.yaml
control:                                     # gains and filters of ROSCO; corners in rad/s
  constant_power: false
  speed_filter: 1.0                          # F_LPFCornerFreq; with speed_damping (F_LPFDamping) of second order, else of first order
  speed_damping: 0.7
  float_filter: 0.213                        # F_FlCornerFreq: motion of the nacelle of a floating turbine; also float_damping and
  float_high_pass: 0.0104                    # F_FlHighPassFreq
monopile: {Cd: 1.0, Ca: 1.0, diffraction: true, flooded: true}
cases:
  - {wind_speed: 10.0, turbulence: B, waves: {height: 1.5, period: 7.5, heading: 30.0}}     # a list for several seas
  - {wind_speed: 40.0, status: parked, turbulence: 0.11}
```

The site of a monopile also takes `depth`, `soil_shear_modulus` (Pa; without it the pile is clamped at the sea floor), `soil_poisson`, `soil_profile`
(uniform, parabolic or linear), `soil_factor` and `soil_damping`; see `rawt.turbine.Site`.

RAWT analyses single turbines. Files with several turbines or rotors are refused.

## Conventions

x points downwind, z up, and z = 0 is the ground or the still water. Angles are in degrees and other values in SI units.
Precone and tilt are positive for the usual upwind turbine, and negative precurve bends the blade upwind.

## Test

    pip install -e .[test]
    pytest
