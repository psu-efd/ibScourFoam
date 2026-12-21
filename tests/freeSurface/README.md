# Free-surface tests (`ibScourInterFoam`)

Small 2-D cases, serial, seconds to minutes each. `fsChannelIB` needs the inlet and outlet conditions of
`libopenChannelBCs` from [openChannelVoF](https://github.com/psu-efd/openChannelVoF), built
separately; its `Allrun` reports SKIP without it. Every case has an `Allrun [MULES|isoAdvector]`
that meshes, initialises, runs and prints PASS/FAIL from `check.py`.

| Case | What it checks | Pass criterion |
|---|---|---|
| `fsDamBreakIB` | dam break over an immersed floor (plane at z = 0 on a cell face, two solid rows below) against the same case with the floor as a wall patch, run with stock `interFoam` (stage 1a step 2) | front position and column height within 2 % of the body-fitted run at 0.1--0.5 s, alpha L1 difference under 5 % of the water area (0.05--0.3 % before the splash at 0.3 s, 3--5 % after) |
| `fsChannelIB` | uniform open-channel flow over an immersed flat bed with the openChannelBCs discharge inlet and Manning normal-depth outlet (library built from the PI's singlePhaseVoF repository, loaded by `libs`), slope as tilted gravity, kOmegaSST with `density variable` (stage 1a step 3) | depth within 3 % of the Manning normal depth and flat to 2 %, bed shear of the IB row within 10 % of g h S, discharge conserved to 2 % (found: +0.1 %, 0.1 %, -7 %, 0.01 %) |
| `fsWaveIB` | Stokes II waves (H 0.02 m, T 1.2 s, depth 0.2 m) from the v2606 wave conditions over an immersed flat bed against the bed as a wall patch run by stock `interFoam`, surface elevation at four gauges (stage 1a step 4) | wave height at each gauge within 2 % of the body-fitted run and mean elevation difference under 5 % of the height over the last five periods (found: 0.00 % and 0.01 %) |
| `fsDamBreakMobile` | dam break (0.5 x 0.4 m column) over a dry mobile sand bed (height field at z = 0.05, d50 0.1 mm, bed load and suspended load, laminar) in a 2 x 0.9 m box (stage 1b): wet/dry gate on the bed shear, water transfer under a moving bed, sediment confined to the water | no sediment in air cells (alpha < 1e-3), C in cells with alpha < 0.5 bounded by the water value, suspended sediment equal to the integrated net entrainment within 10 %, water volume constant to 1e-3 up to 0.7 s (the splash leaves through the top later), no water lost under the bed, the dry bed inactive ahead of the bore (found: 0, ratio <= 1, 0.7 %, 2e-6, 0, 150 dry IB cells) |
| `fsBedTransfer` | still water over a mound that emerges from the water and a submerged pit, both steeper than the angle of repose; the sand slide moves the bed by several cells in 1 s: water balance while the bed uncovers and buries cells (bedCellVolumes, transfer along the bed columns) | residual of the logged water balance < 1e-9 of the volume at every step, error of every transfer < 1e-12, nothing not found or lost (found: 8e-13 and 3e-15 in serial; the same order on 8 ranks with the columns cut inside the water, `NP=8 ./Allrun`; v2.0.0: 6.7e-3). `CUT=1 ./Allrun` runs the case with the bed as cut faces (the cut cells hold water in their fluid part, 0.44 to 1 of the mesh volume; found 9e-13 and 4e-15, the same on 4 ranks): in addition the largest volume fraction stays below 1 + 1e-6, which needs the flux projected after the cells change to be free of divergence in the cut cells (found 1.00000000; 1.007 with `fluxInterpolation false`, the treatment of v2.0.1). With `bedCellVolumes false` the cut cells count as whole cells, the treatment of v2.0.2 (passes: 8e-13, 5e-16, 1.00000000) |
| `fsLakeCut` | `fsLakeAtRest` with the sloping bed as a height-field bed with cut-face apertures (`cutFaces true`, z_b = 0.05 + 0.1 x as an `initialElevation` expression, 97 cut cells) and the immersed cylinder: the balance of the gravity and pressure fluxes on the open parts of the cut faces | same criteria as `fsLakeAtRest` (found: max 2.2e-8 m/s, last 1.2e-8, volume exact, hydrostatic to 1e-3) |
| `fsLakeShore` | `fsLakeCut` with the water surface lowered to z = 0.1, so that it meets the cut bed at x = 0.5 (the cylinder is in the air), without surface tension (`sigma 0`): still water next to dry cut cells stays at rest. The case does not tell the flux treatments apart (see the lessons) | largest water speed < 1e-6 m/s over 2 s, water in the fluid cells constant to 1e-8 (found: 3e-11 m/s and no change with MULES; 3e-9 m/s and 2e-10 with isoAdvector, where the speed is still growing: 9e-8 m/s at 4 s, 1.5e-8 m/s with whole cells) |
| `fsLakeAtRest` | water at rest over a sloping immersed bed with an immersed cylinder (stage 1a step 1): balanced gravity and pressure fluxes at the blocked faces, alpha of the solid cells, hydrostatic pressure | max spurious velocity in the water < 1e-5 m/s over 2 s and < 1e-6 m/s at the end, water volume constant to 1e-8, pressure hydrostatic to 2e-3 |

Lessons recorded by the cases:

- `maxDeltaT` must respect the gravity-wave Courant limit (sqrt(g h) dt/dx < 1): at 0.01 s on 1 cm cells
  the surface develops 3e-4 m/s oscillations, with stock interFoam as well; 0.002 s gives 1e-8 m/s.
- MULES turns the continuity error of a loosely converged pressure into volume-fraction dips next to the
  solids (alpha 0.99999 at tolerance 1e-8 / relTol 0.01), which drive a buoyancy current of 6e-5 m/s;
  the pressure is solved to 1e-10 (final 1e-12). isoAdvector is insensitive to this.
- Stage 1b: the bed shear of an IB cell counts only if its water fraction is at or above `wetThreshold` (0.5,
  bed dictionary); a column without a wet IB cell is inactive. The suspended load is solved for alpha C with
  the water flux of the alpha equation (MULES alphaPhi or the isoAdvector flux), the settling and diffusive
  fluxes weighted by the face water fraction, the bed exchange in wet IB cells only, and C set to zero where
  alpha < 1e-3; the cells buried by the bed hand their water to the cell above and fresh cells take the
  volume fraction and pressure of the cell above (logged every step).
- Moving bed: with `bedCellVolumes` (immersedBoundaryDict, default true; needs a height-field bed, MULES, no
  suspended load) the lowest fluid cell of a bed column holds water down to the bed elevation and the water
  of every column is kept when the bed moves, so that the solver conserves the water above the bed. With
  `cutFaces` every cell cut by the bed holds water in its fluid part instead (the fraction theta of the cut
  geometry, at least `cutThetaMin`), so that the water volume and the open parts of the faces belong to the
  same bed surface. Otherwise whole cells of water are moved between the bed and the top of the column. All
  three follow a column across processor boundaries. The line "Water balance" of the log gives the residual.
  - Cut cells counted as whole cells (v2.0.2, `bedCellVolumes false`) keep water below the bed: in the coarse
    dam-break Case 1 with cut faces the water above the bed and the outflow fell short of the initial volume
    by 105 L (1 %) at 20 s although the balance of the whole cells closed to 0.03 L; with the water in the
    fluid part of the cut cells the shortfall is 0.6 L. The time step is the same.
  - Small cut cells: the time step follows the Courant number of the mesh volume, and a cut cell holds as
    little as `cutThetaMin` of it. The semi-implicit MULES (`MULESCorr yes`, used by every test and tutorial)
    stays bounded; the explicit solve (`MULESCorr no`) is not where the Courant number of the fluid part of a
    cut cell exceeds 1, and the solver warns at the start. A flux that is not free of divergence is amplified
    by 1/f in the volume fraction: a run that starts from an imposed velocity shows it in its first steps
    (1.15 at f = 0.2 in the channel runs below, gone after 0.3 s); the dam break starts from rest (1.0002).
  - The line "Phase-1 volume fraction" of the log weights the cells with these volumes: `fsLakeCut` prints
    0.38955, the water above the bed and outside the cylinder, instead of 0.60000 (solid cells below the water
    level included). The criteria of the tests are unchanged.
  - Bed inside a cell row in uniform flow (`fsChannelIB` with a height-field bed 1, 2, 3 and 4 mm above the
    face between the mesh blocks, 5 mm cells; not a test of the suite): the bed shear over the Manning
    resistance for the local depth and discharge is 0.99, 0.93, 1.01, 1.01 with cut faces and 0.96, 0.90, 0.90,
    0.90 with whole cells (0.93 with the bed on the face, both). The steady flow is the same with the cut cells
    counted as whole cells; the water volume of the cells acts on the transient only. The inlet face cut by the
    bed loses its blocked part of the discharge (see "not covered" below).
- The fluid-subset pressure solve replaces derived pressure conditions (totalPressure,
  fixedFluxPressure) by mapped fixedValue and fixedGradient conditions on the subset copy.
- Cut faces: the open fraction of a cut face has to enter each term of the pressure corrector once. v2.0.1 applied
  it twice in three places: to the predicted flux, its transient correction and the gravity flux of the pressure
  equation (and to the final flux of the full-mesh pressure solve), against once in the pressure flux; in the
  weights of the velocity reconstruction; and in the flux correction after cells change between solid and fluid
  (`correctFlux.H`). All three carry it once by default now, on both pressure-solve paths, and with the
  `faceInterpolation` of the `cutCentroids` sub-dictionary the predicted flux and the transient correction use the
  velocity at the open-face centroid of the faces of cut cells, as in `ibScourPimpleFoam`. This needs the Euler
  scheme for `ddt(U)`; with another scheme the solver warns and keeps the treatment of v2.0.1.
  `cutCentroids { fluxInterpolation false; }` selects the treatment of v2.0.1 in all three places, so results of
  v2.0.1 with cut faces need that entry to be reproduced; runs without cut faces are unchanged.
- Cut faces, what shows the open fraction applied twice and what does not:
  - Flow along a bed inclined to the mesh shows it in the bed shear stress. `tests/inclinedBed` run with water only
    on the 4 mm mesh, mean bed shear stress on the up-ramp relative to the body-fitted run, for the cut-cell
    corrections off / default / all on: 0.961 / 0.980 / 0.961 with the treatment of v2.0.1, 0.966 / 0.992 / 0.971
    with the fluxes corrected, 0.979 / 1.000 / 0.980 with the reconstruction corrected as well;
    `ibScourPimpleFoam` gives 0.979 / 1.000 / 0.979. With the reconstruction corrected the raw cell-to-cell
    variation of the bed shear stress on the down-ramp also rises to that of `ibScourPimpleFoam` (all options:
    0.074 with v2.0.1, 0.106 now, 0.165 `ibScourPimpleFoam`; body-fitted 0.042). On the 2 mm mesh (all options)
    the fluxes alone change the ratio from 0.975 to 0.980 (`ibScourPimpleFoam` 0.986); that mesh has not been
    rerun with the reconstruction corrected.
  - A moving bed shows it in the volume fraction: `CUT=1 ./Allrun` of `fsBedTransfer` reaches 1.007 with the
    treatment of v2.0.1 (1.003 with the cut cells as whole cells) and stays at 1 now.
  - Still water does not show it. Over a submerged cut bed (`fsLakeCut`) the density is uniform. With the free
    surface meeting the cut bed (`fsLakeShore`) a surface initialised on a mesh plane puts no density difference
    across a cut face between two fluid cells, and without surface tension every treatment stays at rest
    (3e-11 m/s, whole cells as well).
  - A bed parallel to the mesh (`fsChannelIB`) does not exercise the velocity at the open-face centroid.
- Surface tension where the free surface meets the immersed bed: with `sigma 0.07` the line of contact of
  `fsLakeShore` starts a current for every treatment of the bed; the immersed bed has no contact-angle condition.
  With MULES the water speed with cut faces peaks at 6 mm/s after 0.5 s and decays to 1.4 mm/s at 20 s; with
  whole cells it is 4.4 mm/s at 20 s and rising; the treatment of v2.0.1 with cut faces amplifies it to a steady
  13 mm/s (0.45 m/s with a `pressureSolve` other than `subset`). With isoAdvector the water accelerates for
  every treatment (26 mm/s after 4 s with cut faces, 54 mm/s with whole cells).
- Cut faces, not covered: a boundary face cut by the bed takes the full-face velocity in `constrainPressure`
  (keep inlets and outlets above the bed). When the bed moves inside a cut cell without a cell changing between
  solid and fluid, the flux keeps the open fraction of the previous bed position until the pressure equation of the
  time step (free of divergence, one step behind the bed).
