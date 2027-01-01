# RAWT: Response Amplitudes for Wind Turbines

Review of RAFT and implementation plan. 2026-12-29.

## 1. Summary

RAWT will compute the motions, loads, fatigue and extremes of a wind turbine in the frequency domain, for onshore, monopile and floating supports, with exact derivatives of every output for gradient-based optimization in OpenMDAO.

Main recommendations:

1. **One flexible model for all supports.** Tower and substructure are one gradframe beam model. Onshore, monopile and floating differ only in what is attached to it: a foundation, soil springs, or hydrostatics and moorings.
2. **Python and OpenMDAO for everything except the panel method.** RAFT's time is spent in Python overhead, not in linear algebra. Vectorized numpy is fast enough (section 3).
3. **Adjoint derivatives, contracted over frequency.** The cost of a gradient then depends on the number of outputs, not on the number of design variables or frequencies (section 5).
4. **Rewrite pyHAMS in C++ as a separate package, but do not translate its Green functions.** Those files are LGPL. Capytaine 3 now has Apache-2.0 Green functions that we can build on (section 6).
5. **Build onshore first, then monopile, then floating.** Floating needs all of the parts of the other two. The panel method can be developed in parallel.

The decisions taken are in section 10.

## 2. Review of RAFT

Reviewed: the `analytic-derivatives` branch (4d8d895, about 14,800 lines of Python), its documentation and pyHAMS 1.3. Main reference: Hall et al. 2022, J. Phys. Conf. Ser. 2265 042020.

### 2.1 Theory

For each load case RAFT finds a mean position and then solves, for each frequency,

    [ -w² (M + A(w)) + i w B(w) + C ] X(w) = F(w)

| Part | How RAFT treats it |
|---|---|
| Mean state | Newton iteration on platform offsets with mean thrust, current and mooring loads |
| Structure | Rigid 6-DOF platform and tower; newer option with Timoshenko beams, joints and rigid links |
| Hydrodynamics | Morison strips with MacCamy-Fuchs correction, and/or potential flow from HAMS or WAMIT files |
| Viscous drag | Linearized with `sqrt(8/pi) * v_rms`, by fixed-point iteration with the response |
| Second order | Difference-frequency loads: slender-body QTFs or WAMIT `.12d` files |
| Moorings | MoorPy, quasi-static, linearized at the mean position |
| Rotor | CCBlade derivatives of thrust and torque, closed with the ROSCO pitch and torque gains. Gives frequency-dependent aerodynamic mass, damping and excitation |
| Wind | Kaimal spectrum, averaged over the rotor disk |
| Results | Mean, standard deviation, ±3σ extremes and spectra of motions, nacelle acceleration, tower base loads, mooring tensions, rotor speed, torque, power and pitch |

RAFT also covers several turbines in an array, FLORIS coupling and marine hydrokinetic (MHK) rotors.

This is a sound basis, and RAWT should keep the formulation of the hydrodynamics, drag linearization and closed-loop rotor.

### 2.2 What is missing for RAWT

- **No fixed support.** There is no foundation, soil or clamped base.
- **No fatigue.** No damage-equivalent loads (DELs), although they often drive towers and monopiles.
- **Rotor loads are fore-aft thrust only.** No tilt, yaw or side-side loads, no 1P/3P content, no tower shadow, and no aerodynamic loads from a parked rotor. Onshore and monopile designs need these.
- **No structural damping and no wind drag on the tower.** Both matter for fixed supports.
- **Loads only at the tower base,** not along the tower and substructure.
- **No derivatives.** The OpenMDAO wrapper is one large component that is finite differenced.
- **Drag linearization uses only the first sea state** and leaves out the motion caused by wind.

### 2.3 Defects found

`docs/raft_issues.md` describes all of them. Fixes are in the RAFT branches `bug-fixes`, `blade-stations` and `flexible-rotor-excitation`.

| Defect | Where | Status |
|---|---|---|
| The flexible VolturnUS-S example stops with an array shape error when the turbine is present (426 DOFs written into 6) | `raft_model.py:1258` in `dev` | Confirmed |
| Wind turbulence causes no motion: the solution for the rotor excitation is disabled (`dev` enables it again) | `raft_model.py:1254` in `main` | Confirmed |
| Outputs of flexible models slice the response with `id:id+6`, which is right only for node 0 | `saveTurbineOutputs` | Read |
| Hydrodynamic excitation of members is called without the site's density and gravity, so defaults are used | `calcHydroExcitation` | Read |
| Axial drag area of rectangular members uses one side length twice | `raft_member.py:1867`, `2070` | Read |
| Wave inertia of submerged rotors uses a loop index after its loop has ended | dynamics | Read |

The flexible path therefore cannot be used as a reference for RAWT. The rigid path can.

### 2.4 pyHAMS

- Constant-strength source panels, 6 radiation problems plus one diffraction problem for each heading, dense LU, OpenMP.
- Communicates only through files, and allows only one symmetry plane.
- No derivatives and no pressure sensitivities.
- About 10,000 lines of Fortran besides the bundled LAPACK. Of these, 3,700 lines are the Green functions.
- **Licence:** HAMS is Apache-2.0, but `FinGreen3D.f90`, `InfGreen_Appr.f90` and `WavDynSubs.f90` carry LGPL headers. A direct C++ translation would be a derived work under the LGPL.

## 3. Measurements

One thread on this computer unless stated.

| Case | Time |
|---|---|
| RAFT, strip theory, rigid, 80 frequencies, 2 load cases: OC3 spar / VolturnUS-S | 3.6 s / 3.4 s |
| Complex solves for 200 frequencies: 6 / 30 / 72 / 150 DOFs | 0.0001 / 0.001 / 0.009 / 0.056 s |
| Complex LU, one frequency: 1000 / 2000 / 4000 panels | 0.06 / 0.45 / 3.5 s |
| Extra right-hand sides (7) after the LU | 0.003 to 0.04 s |
| HAMS, 276 panels, 10 frequencies | 0.2 s |
| HAMS, 716 panels, 20 frequencies | 3.1 s (the same with 4 threads) |
| HAMS, RAFT's automatic VolturnUS-S mesh (10,912 panels), 1 frequency | not finished after 100 s |

What this means:

- About 80% of RAFT's time is Python overhead: deep copies of the whole platform and small functions called about 50,000 times. **The frequency response needs no C++.**
- The panel method does need C++, but mesh size matters more than language. LU cost grows with the cube of the panel count, so symmetry and good meshes come first.
- Adjoint solves reuse the LU and are almost free. The cost of BEM derivatives will be in differentiating the matrix assembly.

## 4. Theory for RAWT

### 4.1 Structure

- Tower, transition piece, pile or platform members: Timoshenko beams from gradframe, with rigid offsets, geometric stiffness and its existing foundation springs and 6x6 added matrices.
- Rotor-nacelle assembly: rigid body with its full inertia tensor, center of mass offset and gyroscopic terms, plus rotor speed as a degree of freedom.
- Expected size: 60 to 150 DOFs. Direct solves are affordable, so there is no modal reduction at first. That avoids derivatives of eigenvectors, which break down when fore-aft and side-side modes are nearly equal.
- Structural damping: Rayleigh or a given modal damping ratio.
- Blade flexibility: not in the first version. It lowers the tower frequencies of large turbines, so the first validation should measure its effect. If needed, add a few blade modes in multiblade coordinates.

### 4.2 Supports

| Support | Attached to the beam model | Mean state |
|---|---|---|
| Onshore | Clamped base, or 6x6 foundation stiffness and damping | Linear solve with P-delta |
| Monopile | Distributed soil springs (existing WISDEM inputs), soil damping, water added mass and drag along the pile | Linear solve with P-delta |
| Floating | Hydrostatics, moorings, strip theory and/or BEM | Newton iteration |

Monopile waves use Morison loads with the MacCamy-Fuchs correction. BEM is not needed for a cylinder.

### 4.3 Rotor and wind

- CCBlade 2 gives the mean loads and the change of the loads at each blade station with wind speed, rotor speed and pitch.
- The controller is closed around it as in RAFT: ROSCO pitch and torque PI gains, filters and floating feedback. A rule computes the gains from a target frequency and damping so that they follow the design.
- Turbulence: Kaimal (and optionally Mann) spectrum with coherence, expanded in azimuthal harmonics over the rotor. This gives thrust, tilt and yaw loads including the energy at 0P and multiples of 3P that a disk average loses.
- Deterministic excitation at 1P and 3P: mass imbalance, shear and tower shadow, added as harmonic lines.
- Parked and idling: the same linearization at the parked blade angle, which gives the aerodynamic loads and damping that RAFT omits.
- Wind drag along the tower, mean and fluctuating.

### 4.4 Waves and moorings

- JONSWAP/Pierson-Moskowitz, any number of headings and sea states, each an independent source of response.
- Drag linearization uses the variance from all sea states **and** wind.
- Moorings: mean position and stiffness from the WISDEM `Mooring` component that already has derivatives. Lumped-mass line dynamics later.
- Second-order difference-frequency loads: Newman's approximation first, slender-body QTFs later.

### 4.5 Results

- Mean, standard deviation, spectra, and expected extremes with a peak factor from the spectral moments instead of a fixed 3σ.
- DELs and fatigue damage from Dirlik's formula, which is smooth in the moments m0, m1, m2 and m4.
- Loads and stresses at every section, passed to the existing WISDEM Eurocode/API utilization checks.
- Lifetime sums over load cases with probabilities.
- Constraint margins: frequencies against 1P/3P, nacelle acceleration, platform pitch, line tension, rotor overspeed and pitch rate.

### 4.6 Limits to document

The model is linear about a mean state. It will not capture ringing, slamming or breaking waves, large transients (shutdowns, faults, gusts), strong yaw misalignment, or stall. Regions where the controller switches are less accurate. RAWT is for design iterations; final designs still need OpenFAST.

## 5. Derivatives

**Frequency contraction.** For a response statistic J with adjoint vectors λ, a change of the system matrix Z = -w²M + iwB + K gives

    dJ = -Re Σ_w λᴴ dZ X

The sums over frequency can be done once, giving one real weighting matrix each for K, M and B. The derivatives then need a single product of those matrices with dK/dx, dM/dx and dB/dx. Hundreds of frequencies cost the same as one.

| Coupling | Method |
|---|---|
| Mean position | Implicit component, Newton, analytic linearization |
| Drag linearization | Implicit component with the RMS velocity of each strip as state. The adjoint uses the same iteration, or GMRES |
| Frequency response | One batched factorization, reused for the adjoint |
| Statistics, DELs | Analytic partials |
| BEM coefficients | Adjoint inside the C++ package |

**Work needed in our other packages**

- *gradframe:* today it has only forward products. RAWT needs the reverse contraction of element matrices described above. It is an addition; existing calls do not change.
- *CCBlade 2:* load sensitivities become outputs, so their derivatives are second derivatives of the BEM solution. These need a new component. Its default airfoil curves are cubic splines over the angle of attack, whose second derivatives are continuous. RAWT uses them without smoothing (`smoothing=(0, 0, 0)`): with the default smoothing, power depends on the grid of the tables by up to 1.4%.

**Frequency grid.** This is the main numerical risk. A lightly damped tower mode (0.15 Hz, 0.5% damping) has a half-power bandwidth of 0.0015 Hz, and RAFT's typical 0.005 Hz spacing would miss the peak. As a design changes, the peak moves between grid points and the results become noisy. RAWT will use a fixed grid that is fine up to about 0.5 Hz, interpolate the slowly varying terms, and warn if a peak is not resolved. At 100 DOFs and 1,000 frequencies the solves should take roughly 0.1 s for each load case, scaled from the timings in section 3; assembly and derivatives come on top.

**Tests.** Every component checked against complex step or finite differences; totals checked for each support type.

## 6. Panel method in C++

**Recommendation:** a new major version of pyHAMS (as CCBlade 2 was for CCBlade), a separate package with C++17, Eigen, nanobind and meson-python. Python arrays in, arrays out, no files. WAMIT-format readers and writers remain as utilities.

**Green function.** Options:

| Option | For | Against |
|---|---|---|
| **Build on Capytaine 3's `libDelhommeau` (recommended)** | Apache-2.0, maintained and tested; its README lists NREL funding since 2022 | Tabulated, so derivatives need smooth interpolation; finite depth limited to kh ≥ 0.1 |
| Own implementation from the published papers | No obligations, free choice of method | Most work and most risk |
| Ask the authors of the HAMS routines for a permissive licence | Accurate, known results | Depends on others |
| Keep the LGPL files as a separate library | Quick | Fortran, no derivatives, licence obligations |

Capytaine's own copies of the HAMS routines (`FinGreen3D`, `LiangWuNoblesse`) are still LGPL and must be avoided. The kh limit (wave number times depth) corresponds to a period of about 110 s in 30 m of water and 140 s in 50 m. That is far longer than wind waves but overlaps the surge and sway periods of floating platforms, so the lowest frequencies need extrapolation or the zero-frequency limit.

**Derivatives.** Added mass, damping and excitation need only a few transposed solves with the existing LU, then one reverse sweep through the assembly with respect to the panel corner positions. MarineHydro.jl (MIT licence, Khanal et al. 2025) shows this works, and is a useful reference and check.

**Mesh.** Derivatives need a mesh whose topology stays fixed while members change size. The package will therefore include a parametric mesher for circular and rectangular members with two symmetry planes. Intersections between members are the hard part: first version caps members at the intersection as RAFT does, or omits the overlap; exact intersections later.

**Efficiency.** Target 500 to 2,000 panels and 15 to 30 frequencies, interpolated to the response grid. With two symmetry planes, each LU handles a quarter of the panels.

**Also needed:** removal of irregular frequencies, finite and infinite depth, generalized modes for flexible hulls (later), several bodies (later).

**Checks:** the WAMIT-format reference results in pyHAMS, Hulme's hemisphere, the analytical cylinder, Capytaine and MarineHydro.jl.

## 7. Software design

    rawt/
      inputs/      windIO and options -> arrays; RAFT yaml -> the same arrays
      structure/   beam model, RNA, foundation, soil
      hydro/       waves, strip theory, hydrostatics, BEM interface, second order
      aero/        rotor linearization, turbulence, controller, tower drag
      mooring/     adapter to the WISDEM mooring component
      solve/       mean state, drag linearization, frequency response
      results/     statistics, extremes, fatigue, constraints
      groups.py    OnshoreRAWT, MonopileRAWT, FloatingRAWT
    test/  docs/  examples/

- OpenMDAO components call plain numpy functions, so the theory can be tested and used without OpenMDAO.
- Load cases are vectorized or run in parallel groups.
- Can run alone from a windIO or RAFT file, or as a subsystem of WISDEM and WEIS.
- Dependencies: numpy, scipy, OpenMDAO, gradframe, CCBlade 2. MoorPy and the panel method only for floating.
- Apache-2.0, a pure Python package, numpydoc documentation with a theory chapter, CI on Linux, macOS and Windows.

**When to move Python code to C++:** only if profiling shows a loop that numpy cannot vectorize and that takes more than about a third of an optimization step. The QTF double sum is the likeliest candidate.

## 8. Validation

| Support | Models | Compared with |
|---|---|---|
| Onshore | IEA 3.4 MW | OpenFAST 5.0.1, WISDEM frequencies |
| Monopile | IEA 10, 15 and 22 MW | OpenFAST 5.0.1 |
| Floating | OC3 spar, OC4 semi, VolturnUS-S, IEA 22 MW semi | RAFT (rigid), OpenFAST 5.0.1 |

Steps: natural frequencies; free decay; response to regular waves; steady wind; turbulence only; waves only; combined. Compare standard deviations, DELs and extremes over several seeds.

Proposed acceptance, to be revised after the onshore stage: frequencies within 2%, standard deviations within 10%, DELs within 15% in normal operation away from rated wind speed.

## 9. Stages

Each stage ends with working examples, checked derivatives, validation and documentation.

**Status:** stage 0 is written: `rawt.read` for windIO and RAFT files, `Model.reverse` and `Model.matrices` in gradframe, and
`Rotor.sensitivities` with its OpenMDAO component in CCBlade. The versions in WISDEM are the same.
Stage 1 is written for tower design: `rawt.fixed`, OpenMDAO components, `examples/optimize_tower.py`, and the comparison with OpenFAST
in `docs/validation.md`. Open: wind from the side.
Stage 2 is written: waves, linearized drag with derivatives, soil springs, `examples/optimize_monopile.py`. The comparison
with OpenFAST for the IEA 15 MW monopile is in `docs/validation.md`. Open: currents, side-side response at 8 m/s,
and comparisons with OpenFAST for a pile in soil and for the IEA 10 and 22 MW turbines.
Stage 3 is written: `rawt.floating` has a rigid platform (mass, hydrostatics, strip theory), catenary moorings and the mean position, and agrees with
RAFT for the OC3 spar and the VolturnUS-S in waves. The derivatives with respect to tower, platform, ballast and moorings are exact;
`examples/optimize_floating.py` uses them. The comparison with OpenFAST in wind and waves is in `docs/validation.md`. Open: side-side loads below rated power,
currents, dynamic tensions of the mooring lines, lines with several segments, and flexible platforms.
Stage 4 is written: pyHAMS 2 has the radiation and excitation solver for deep and finite water, and panel meshes of joined members, with derivatives; `Floating(turbine, panels=True)`
uses it. Open: pressures on the hull.
Strip theory stays the default: it needs no further package, takes a fraction of the time, and is good for spars and for the slow motions in wind. Platforms with large pontoons or
closely spaced columns, and any optimization of the shape of the hull, should use the panel method.
Stage 5 has begun. Slow second-order wave forces are written: from a table of WAMIT, or computed by `rawt.slender` from slender-body theory with the added mass of the panel method and the drift
of the waves far away, with derivatives. Both agree with OpenFAST (`docs/validation.md`). Blade modes, and the fatigue of blades, shaft, bedplate, bearings and gearbox, are written, with derivatives with respect to the blades (`rawt.blades`, `rawt.fatigue`, `rawt.wisdem`).
The loads of the rotor are averages over the distribution of the wind, with a correction for the skewed wake.
Open there: loads limited by stall and rated power, torsion of the blades, dynamic inflow, and derivatives of blade loads with respect to the tower. Left out of the wave forces: pairs of waves from different directions, the long tail of the distribution of slow drift, and
forces at the sum of frequencies.

| Stage | Content | Result |
|---|---|---|
| 0 | Repository, CI, input layer; gradframe reverse contraction; CCBlade load sensitivities | Tested building blocks |
| 1 | **Onshore:** beam model, rotor and controller, turbulence, statistics, DELs | Tower optimization with fatigue constraints |
| 2 | **Monopile:** soil, waves, drag linearization | Tower and monopile optimization |
| 3 | **Floating, strip theory:** mean state, hydrostatics, moorings | Matches RAFT; platform optimization |
| 4 | **Panel method in C++** with derivatives, coupled to stage 3 | Hull shape optimization |
| 5 | Second-order loads, blade modes, mooring dynamics, WEIS integration | Replaces RAFT in WEIS |

Stage 4 is independent of stages 1 to 3 and can start at any time after stage 0. Arrays and FLORIS coupling are out of scope. MHK rotors can be considered after stage 5.

**Main risks**

| Risk | Response |
|---|---|
| Resonance peaks not resolved, noisy gradients | Fine fixed grid and resolution check from stage 1 |
| Rigid blades give wrong tower frequencies on large turbines | Measure in stages 1 and 2; bring blade modes forward if needed |
| Linear rotor model is poor near rated wind speed | Done for fixed foundations: average over the wind distribution, and two states close to rated, see `docs/validation.md`. Open for floating turbines |
| Parametric meshes of intersecting members | Capped members first; strip theory remains available |
| Green function accuracy after differentiation | Test derivatives against direct numerical integration |

## 10. Decisions (2026-12-29)

1. **Panel method home:** pyHAMS 2.
2. **Green function:** build on Capytaine's Apache-2.0 code where it helps with licensing.
3. **Input format:** both windIO files and RAFT's own input files are supported inputs of RAWT.
4. **Order:** onshore, monopile, floating.
5. **Scope:** single turbines only. No arrays for now.
6. **RAFT defects:** documented as issues or pull requests in RAFT.
7. **Shared codes:** every change to gradframe or CCBlade is also made in the WISDEM `analytic-derivatives` branch.

## 11. References

- Hall et al. 2022, RAFT: doi 10.1088/1742-6596/2265/4/042020
- Khanal et al. 2025, differentiable BEM: https://arxiv.org/pdf/2501.06988
- Pegalajar-Jurado, Borg and Bredmose 2018, QuLAF: https://wes.copernicus.org/articles/3/693/2018/. It follows QuLA (Schløer et al. 2018) for monopiles
- Raghavan et al. 2024, HAMS-MREL: doi 10.1016/j.renene.2024.121577
- Capytaine: https://github.com/capytaine/capytaine
