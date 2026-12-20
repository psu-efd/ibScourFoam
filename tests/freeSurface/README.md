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
| `fsBedTransfer` | still water over a mound that emerges from the water and a submerged pit, both steeper than the angle of repose; the sand slide moves the bed by several cells in 1 s: water balance while the bed uncovers and buries cells (bedCellVolumes, transfer along the bed columns) | residual of the logged water balance < 1e-9 of the volume at every step, error of every transfer < 1e-12, nothing not found or lost (found: 8e-13 and 3e-15 in serial; the same order on 8 ranks with the columns cut inside the water, `NP=8 ./Allrun`; v2.0.0: 6.7e-3) |
| `fsLakeCut` | `fsLakeAtRest` with the sloping bed as a height-field bed with cut-face apertures (`cutFaces true`, z_b = 0.05 + 0.1 x as an `initialElevation` expression, 97 cut cells) and the immersed cylinder: the balance of the gravity and pressure fluxes on the open parts of the cut faces | same criteria as `fsLakeAtRest` (found: max 2.2e-8 m/s, last 1.2e-8, volume exact, hydrostatic to 1e-3) |
| `fsLakeShore` | `fsLakeCut` with the water surface lowered to z = 0.1, so that it meets the cut bed at x = 0.5 (the cylinder is in the air): the gravity flux acts on cut faces there and needs a pressure flux with the same open fraction to balance it. MULES only | largest water speed < 5 mm/s over 4 s, water in the fluid cells constant to 1e-6 (found: 2.9 mm/s at 1 s, 2.1 mm/s at 4 s and 1.2 mm/s at 20 s, 2e-9; with `fluxInterpolation false`, the fluxes of v2.0.1: 10.5 mm/s at 4 s, steady 13 mm/s) |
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
- Moving bed: with `bedCellVolumes` (immersedBoundaryDict, default true; needs a height-field bed without
  `cutFaces`, MULES, no suspended load) the lowest fluid cell of a bed column holds water down to the bed
  elevation and the water of every column is kept when the bed moves, so that the solver conserves the water
  above the bed. Otherwise whole cells of water are moved between the bed and the top of the column. Both
  follow a column across processor boundaries. The line "Water balance" of the log gives the residual.
- The fluid-subset pressure solve replaces derived pressure conditions (totalPressure,
  fixedFluxPressure) by mapped fixedValue and fixedGradient conditions on the subset copy.
- Cut faces: the open fraction of a cut face has to enter every flux of the pressure equation once. v2.0.1 applied
  it twice to the predicted flux, its transient correction and the gravity flux (and to the final flux of the
  full-mesh pressure solve), against once in the pressure flux. Still water over a submerged cut bed (`fsLakeCut`)
  does not show this, because the gravity flux is zero where the density is uniform; where the free surface meets
  the cut bed (`fsLakeShore`) the imbalance drives a steady current (13 mm/s; 0.45 m/s with a `pressureSolve` other
  than `subset`). The fluxes are now consistent by default, on both pressure-solve paths, and with the
  `faceInterpolation` of the `cutCentroids` sub-dictionary the predicted flux and the transient correction use the
  velocity at the open-face centroid of the faces of cut cells, as in `ibScourPimpleFoam`. This needs the Euler
  scheme for `ddt(U)`; with another scheme the solver warns and keeps the treatment of v2.0.1.
  `cutCentroids { fluxInterpolation false; }` selects the treatment of v2.0.1, so results of v2.0.1 with cut faces
  need that entry to be reproduced; runs without cut faces are unchanged. On a bed inclined to the mesh
  (`tests/inclinedBed` run with water only, all cut-cell options, up-ramp) the mean bed shear stress relative to
  the body-fitted run changes from 0.961 to 0.971 on a 4 mm mesh and from 0.975 to 0.980 on 2 mm
  (`ibScourPimpleFoam`: 0.979 and 0.986). A bed parallel to the mesh (`fsChannelIB`) does not exercise the
  velocity at the open-face centroid.
- Cut faces, not covered by that option and as in v2.0.1: the flux correction after cells change between solid and
  fluid (`correctFlux.H`) and the velocity reconstruction of the pressure corrector still apply the open fraction
  twice; a boundary face cut by the bed takes the full-face velocity in `constrainPressure` (keep inlets and
  outlets above the bed); with isoAdvector the water of `fsLakeShore` reaches 18 mm/s in 4 s and is still
  accelerating, for either flux treatment (54 mm/s with whole cells).
