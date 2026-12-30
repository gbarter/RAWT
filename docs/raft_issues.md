# Defects found in RAFT

Drafts for issues in the RAFT repository, found while RAWT was planned and written. All line numbers are those of `main` at
5c25b16 (2026-12-18). None has been filed yet.

| # | Title | How it was found | Affects |
|---|---|---|---|
| 1 | Flexible models with a turbine stop in `solveDynamics` | Run | Flexible models: no results |
| 2 | Blade stations end at the last row of the geometry table, not at the tip | Run | Power and thrust |
| 3 | Coefficients given along a member are taken for directions | Run | Members with more than two stations |
| 4 | `designs/OC4semi.yaml` cannot be loaded | Run | Example |
| 5 | Two water depths in `designs/OC3spar.yaml` | Read | Example |
| 6 | Wave loads on submerged rotors only for the last heading | Read | Marine turbines, several wave headings |
| 7 | Axial drag area of rectangular members | Read | Rectangular members with `Cd_q` |
| 8 | Wave excitation ignores the water density and gravity of the site | Read | Sites with other values than the defaults |
| 9 | Motion output uses the wrong degrees of freedom | Read | Flexible models |
| 10 | `breakpoint()` left in the airfoil interpolation | Read | Blades whose thickness does not fall steadily |

"Run" means that the wrong behavior was reproduced; "Read" that it follows from the code.

---

## 1. Flexible models with a turbine stop in `solveDynamics`

`examples/VolturnUS-S-flexible_example.yaml` fails when the turbine is present:

    raft_model.py, line 1259, in solveDynamics
        F_rotor[i*6:i*6+6] = np.sum(fowt.f_aero, axis=2)
    ValueError: could not broadcast input array from shape (426,200) into shape (6,200)

`fowt.f_aero` has all degrees of freedom of a flexible platform, but the slice assumes six for each platform.

**Suggested fix:** use the range of degrees of freedom of the platform, as elsewhere in `solveDynamics`, and add this example to
the tests.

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

**Suggested fix:** `rtip = turbine['blade'][ir]['Rtip']` for the stations.

## 3. Coefficients given along a member are taken for directions

`Cd` and `Ca` of a member can be one value, a value for each of the two transverse directions, or values for each station. A list with
one value for each station is not read as such: `getFromDict` with `index` returns element 0 for the first direction and element 1
for the second, for all stations and without a message.

    >>> getFromDict({'Cd': [0.6, 0.7, 0.8, 0.9]}, 'Cd', shape=4, default=0.6, index=0)
    array([0.6, 0.6, 0.6, 0.6])
    >>> getFromDict({'Cd': [0.6, 0.7, 0.8, 0.9]}, 'Cd', shape=4, default=0.6, index=1)
    array([0.7, 0.7, 0.7, 0.7])

**Suggested fix:** treat a list as directions only if it has two values, and as stations if it has as many values as there are
stations. With two stations both readings are possible, which the documentation should mention.

## 4. `designs/OC4semi.yaml` cannot be loaded

Its members have numbers as `type`, from an older version of the format:

    Exception: Member type 2 not supported.

**Suggested fix:** `type: rigid` for all members. With that change the model loads.

## 5. Two water depths in `designs/OC3spar.yaml`

`site: water_depth` is 200 m, while `mooring: water_depth` is 320 m and the anchors are at z = -320 m. Waves are computed for 200 m. The
OC3-Hywind system is defined for 320 m.

**Suggested fix:** 320 m in both places, and a message when the two differ.

## 6. Wave loads on submerged rotors only for the last heading

In `calcHydroExcitation` (`raft_fowt.py`, around line 1880) the loop over frequencies comes after the loop over wave headings, not
inside it, but uses its variable `ih`. Only the last heading gives a load on the rotor. The inner loop also reuses `i`, the index of the
rotor.

**Suggested fix:** move the loop over frequencies into the one over headings, with an index of its own.

## 7. Axial drag area of rectangular members

`raft_member.py`, lines 1867 and 2070, uses one side length twice for the area along which axial drag acts:

    2*(self.ds[il,0]+self.ds[il,0])*self.dls[il]

**Suggested fix:** `2*(self.ds[il,0]+self.ds[il,1])*self.dls[il]`. There is no effect for square members, or with the default `Cd_q` of 0.

## 8. Wave excitation ignores the water density and gravity of the site

`raft_fowt.py`, line 1859, calls `mem.calcHydroExcitation(...)` without `rho` and `g`. The dynamic pressure is then always computed
with the defaults, 1025 kg/m³ and 9.81 m/s².

**Suggested fix:** pass `rho=self.rho_water, g=self.g`.

## 9. Motion output uses the wrong degrees of freedom

`saveTurbineOutputs` (`raft_fowt.py`, line 2304) takes the motion of the platform from

    self.Xi_fullDOF[:, self.rigidBodyNode.id:self.rigidBodyNode.id+6, :]

but `id` counts nodes, which have six degrees of freedom each. This is right only for node 0.

**Suggested fix:** `id*6:(id+1)*6`, as for the hub further down.

## 10. `breakpoint()` left in the airfoil interpolation

`raft_rotor.py`, line 315, opens the debugger if the relative thickness of the airfoils does not fall steadily from root to tip. The
lines after it call `np.interp` with arrays of several dimensions, which fails.

**Suggested fix:** interpolate along the span with `PchipInterpolator(station_position, ...)(grid)`.
