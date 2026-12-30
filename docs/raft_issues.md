# Defects found in RAFT

Found while RAWT was planned and written. All line numbers are those of `main` at 5c25b16 (2026-12-18), unless `dev` is named. The
fixes are in branches of the RAFT and pyHAMS repositories, each with tests that fail without them:

| Branch | Base | Defects |
|---|---|---|
| `bug-fixes` | `main` | 3 to 10 |
| `blade-stations` | `bug-fixes` | 2 |
| `flexible-rotor-excitation` | `dev` | 1 |
| `rectangular-mesh` | `main` | 11 |
| `water-depth` (pyHAMS) | `main` | 12 |
| `waterplane-signs` | `main` | 13 |
| `rectangular-sizes` | `main` | 14 |

| # | Title | Affects |
|---|---|---|
| 0 | Wind turbulence causes no motion in `main` | All floating turbines in turbulent wind |
| 1 | Flexible models with a turbine stop in `solveDynamics` (`dev`) | Flexible models: no results |
| 2 | Blade stations end at the last row of the geometry table, not at the tip | Power and thrust |
| 3 | Coefficients given along a member are taken for directions | Members with more than two stations |
| 4 | `designs/OC4semi.yaml` cannot be loaded | Example |
| 5 | Two water depths in `designs/OC3spar.yaml` | Example |
| 6 | Wave loads on submerged rotors only for the last heading | Marine turbines, several wave headings |
| 7 | Axial drag area of rectangular members | Rectangular members with `Cd_q` |
| 8 | Wave excitation ignores the water density and gravity of the site | Sites with other values than the defaults |
| 9 | Motion output uses the wrong degrees of freedom | Flexible models whose platform node is not node 0 |
| 10 | `breakpoint()` left in the airfoil interpolation | Blades whose thickness does not fall steadily |
| 11 | Panel meshes of rectangular members are wrong | Rectangular members with the panel method |
| 12 | Panel method results are always for deep water (pyHAMS) | Long waves, most of all in shallow water |
| 13 | Sign of the coupling of heave, roll and pitch by the water plane | Platforms whose water plane is not symmetric about the origin |
| 14 | Sizes of rectangular members mean different things in different places | Rectangular members that are not square |

---

## 0. Wind turbulence causes no motion in `main`

The solution for the rotor excitation in `solveDynamics` (`raft_model.py`, lines 1254 to 1263) has been inside a string, and thus
disabled, since the array version of May 2023. `dev` enables it again (3edf6eb, January 2026), and corrects the amplitude of the wind
speed, which was too large by √(2π) because a spectrum per Hz was multiplied by a step in rad/s. `main` does not have that commit.

**Suggested fix:** merge `dev` into `main`. The references of `test_rotor.py` in `dev` still have the old amplitude.

## 1. Flexible models with a turbine stop in `solveDynamics` (`dev`)

`examples/VolturnUS-S-flexible_example.yaml` fails when the turbine is present:

    F_rotor[i*6:i*6+6] = np.sum(fowt.f_aero, axis=2)
    ValueError: could not broadcast input array from shape (426,200) into shape (6,200)

`fowt.f_aero` has all degrees of freedom of a flexible platform, but the slice assumes six for each platform. The line is disabled in
`main`, see above.

**Fix:** use the range of degrees of freedom of the platform, as elsewhere in `solveDynamics`.

## 2. Blade stations end at the last row of the geometry table, not at the tip

`raft_rotor.py`, lines 154 and 327, takes `rtip` from the last row of `blade: geometry` and spreads the stations of the rotor
analysis between `Rhub` and that radius. The airfoils are interpolated on a grid from 0 at the root to 1 at the tip, so geometry and
airfoils do not belong to the same places. A comment in the code already mentions an inconsistency.

In `OC3spar.yaml` the last row is at 60.88 m and the tip at 63 m. At 10 m/s, 11.46 rpm and 0 deg pitch, with the same airfoil
tables:

| Stations | Power |
|---|---|
| RAFT: 20 up to 60.88 m | 3.549 MW |
| 20 up to the tip | 3.590 MW |
| 60 up to the tip | 3.621 MW |

Part of the difference between the first two rows comes from the smoothing of the airfoil tables, which depends on their grid.

**Fix:** use the tip radius for the stations.

## 3. Coefficients given along a member are taken for directions

`Cd` and `Ca` of a member can be one value, a value for each of the two transverse directions, or values for each station. A list with
one value for each station is not read as such: `getFromDict` with `index` returns element 0 for the first direction and element 1
for the second, for all stations and without a message.

    >>> getFromDict({'Cd': [0.6, 0.7, 0.8, 0.9]}, 'Cd', shape=4, default=0.6, index=0)
    array([0.6, 0.6, 0.6, 0.6])
    >>> getFromDict({'Cd': [0.6, 0.7, 0.8, 0.9]}, 'Cd', shape=4, default=0.6, index=1)
    array([0.7, 0.7, 0.7, 0.7])

**Fix:** treat a list as directions only if it has two values, and as stations if it has as many values as there are
stations. With two stations both readings are possible; two values then still mean directions.

`tests/test_data/OC4semi-WAMIT_Coefs.yaml` has such a list, `[0.68, 0.68, 0.61, 0.61]`. With the fix, the drag of its current loads changes
by 5%.

## 4. `designs/OC4semi.yaml` cannot be loaded

Its members have numbers as `type`, from an older version of the format:

    Exception: Member type 2 not supported.

**Fix:** `type: rigid` for all members. With that change the model loads.

## 5. Two water depths in `designs/OC3spar.yaml`

`site: water_depth` is 200 m, while `mooring: water_depth` is 320 m and the anchors are at z = -320 m. Waves are computed for 200 m. The
OC3-Hywind system is defined for 320 m.

**Fix:** 320 m in both places.

## 6. Wave loads on submerged rotors only for the last heading

In `calcHydroExcitation` (`raft_fowt.py`, around line 1880) the loop over frequencies comes after the loop over wave headings, not
inside it, but uses its variable `ih`. Only the last heading gives a load on the rotor. The inner loop also reuses `i`, the index of the
rotor.

**Fix:** move the loop over frequencies into the one over headings, with an index of its own.

## 7. Axial drag area of rectangular members

`raft_member.py`, lines 1867 and 2070, uses one side length twice for the area along which axial drag acts:

    2*(self.ds[il,0]+self.ds[il,0])*self.dls[il]

**Fix:** `2*(self.ds[il,0]+self.ds[il,1])*self.dls[il]`. There is no effect for square members, or with the default `Cd_q` of 0.

## 8. Wave excitation ignores the water density and gravity of the site

`raft_fowt.py`, line 1859, calls `mem.calcHydroExcitation(...)` without `rho` and `g`. The dynamic pressure is then always computed
with the defaults, 1025 kg/m³ and 9.81 m/s².

**Fix:** pass `rho=self.rho_water, g=self.g`.

## 9. Motion output uses the wrong degrees of freedom

`saveTurbineOutputs` (`raft_fowt.py`, line 2304) takes the motion of the platform from

    self.Xi_fullDOF[:, self.rigidBodyNode.id:self.rigidBodyNode.id+6, :]

but `id` counts nodes, which have six degrees of freedom each. This is right only for node 0.

**Fix:** `id*6:(id+1)*6`, as for the hub further down.

## 10. `breakpoint()` left in the airfoil interpolation

`raft_rotor.py`, line 315, opens the debugger if the relative thickness of the airfoils does not fall steadily from root to tip. The
lines after it call `np.interp` with arrays of several dimensions, which fails.

**Fix:** interpolate along the span with `PchipInterpolator(station_position, ...)(grid)`.

## 11. Panel meshes of rectangular members are wrong

`meshRectangularMember` (`member2pnl.py`) does not give all faces of a member the same orientation, and writes each panel on the sides several
times. `meshRectangularMemberForGDF` has the same defects, and rotates and shifts the nodes twice. Results of the panel method are then wrong. For
the VolturnUS-S with `potModMaster: 2`, the long-wave heave force should be the area of the water plane, about 430 m² times ρg, but HAMS gives
3,200 m². Circular members are meshed correctly.

**Fix:** corners counterclockwise as seen from outside, and each panel once. Pull request NLRWindSystems/RAFT#111.

## 12. Panel method results are always for deep water (pyHAMS)

`pyhams.write_control_file` writes the water depth with a negative sign, with the comment that HAMS expects this. HAMS takes a negative
depth for infinitely deep water (`InputFiles.f90`: "H<0: For infinite water depth"). All results of RAFT with the panel method are therefore
for deep water. Checked by running both signs:

| Case | Surge excitation, too low by |
|---|---|
| Cylinder of 1 m radius in 10 m of water, 0.5 rad/s | 52% |
| The same, 1 rad/s | 16% |
| Columns of the VolturnUS-S in 200 m, 0.02 Hz | 41% |
| The same, 0.05 Hz | 2% |

**Fix:** write the depth as a positive number, and use the formulas for deep water at frequencies where the seabed does not matter, because HAMS's
formulas for finite depth lose accuracy there and overflow. Pull request NLRWindSystems/pyHAMS#22. pyHAMS 2 respects the depth.

## 13. Sign of the coupling of heave, roll and pitch by the water plane

`getHydrostatics` (`raft_member.py`) adds `-AWP*yWP` to the stiffness in heave and roll, `+AWP*xWP` in heave and pitch, and `+AWP*xWP*yWP` in roll and pitch. All three
should have the opposite sign: a positive pitch angle lowers the points at positive x, which adds buoyancy, so C35 is -ρg times the first moment about y, as in WAMIT. Checked against finite differences
of the buoyancy of an inclined member (`test_buoyancy_of_an_inclined_member`). The sums over the members vanish for the usual symmetric platforms.

**Fix:** change the three signs, for rigid and flexible members. Pull request NLRWindSystems/RAFT#112.

## 14. Sizes of rectangular members mean different things in different places

Drag, beam stiffness, plots, the chord of underwater blades and the mesh with intersections take the first size as normal to the first transverse direction p1. The inertia of rigid
members and ballast, the water plane and the panel mesh without intersections take it along p1. For a pontoon with `d: [12.5, 7.0]` the drag is that of a pontoon 12.5 m wide and
7 m high, and the inertia that of one 7 m wide and 12.5 m high.
Related: the added mass of the ends of rectangular members has no absolute value (`calcHydroConstants`), so that the two ends cancel each other; circular members have one.

**Fix:** the first size is normal to p1 in all places, so that the design files stay as they are. Pull request NLRWindSystems/RAFT#113. RAWT reads the sizes this way.

## 15. Conjugate of the transverse end force in the quadratic transfer functions

`f_transv` (`raft_member.py`, the force on ends by the transverse and axial velocities) is `conj(u1) v2 + u2 conj(v1)`. All other terms have the first wave plain and the second one
conjugate, `u1 conj(v2) + conj(u2) v1`. The mean drift is the same, but this part of the slow forces has the wrong phase.

**Fix:** exchange the conjugates. Pull request NLRWindSystems/RAFT#114, with a test: moving a fixed member may only change the phase.

## 16. The pressure of the undisturbed waves on ends is missing at second order

The terms for the ends of members have the velocity across them relative to the body, but not the pressure -ρ/2 |u|² of the undisturbed waves, which belongs to the Froude-Krylov force. For
the VolturnUS-S, slender-body theory with this term gives a standard deviation of the slow pitch of 0.48 degrees, like WAMIT, and 0.52 degrees without it.

**Fix:** add the term. Pull request NLRWindSystems/RAFT#114, with a test: the mean force on a small member without added mass does not depend on the direction of its axis.
