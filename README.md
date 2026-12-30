# RAWT: Response Amplitudes for Wind Turbines

Frequency domain analysis of onshore, monopile and floating wind turbines with exact derivatives, built on OpenMDAO,
[gradframe](https://github.com/gbarter/gradframe) and CCBlade 2.

**In development.** So far the package reads turbine descriptions; see `PLAN.md` for what comes next.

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
rna: {mass: 1.7e5, cg: [-0.2, 0.0, 1.9], inertia: [1.3e7, 7.0e6, 7.5e6, 0, 0, 0]}
cases:
  - {wind_speed: 10.0, turbulence: B}
  - {wind_speed: 40.0, status: parked, turbulence: 0.11}
```

RAWT analyses single turbines. Files with several turbines or rotors are refused.

## Conventions

x points downwind, z up, and z = 0 is the ground or the still water. Angles are in degrees and other values in SI units.
Precone and tilt are positive for the usual upwind turbine, and negative precurve bends the blade upwind.

## Test

    pip install -e .[test]
    pytest
