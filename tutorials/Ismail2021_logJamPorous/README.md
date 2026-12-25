# Ismail2021_logJamPorous: clear-water scour at a porous log jam on a flume wall

Scour around a porous structure that stands against the side wall of a flume,
after the experiment of Ismail et al. (2021, J. Hydraul. Eng. 147(1),
doi:10.1061/(ASCE)HY.1943-7900.0001833): an idealised engineered log jam
(ELJ), a crib of stacked 25.4 mm dowels with a square footprint of side
L = 0.305 m, in a 1.52 m wide flume with a flow depth of 0.305 m over sand of
0.94 mm. The test ran for 50 h in clear-water conditions and ended with a
scour depth of 0.424 L. The solid structure of the same series is the tutorial
`Ismail2021_logJamSolid`.

| Item | Setting |
|---|---|
| Solver | `ibScourPimpleFoam` (rigid lid) |
| Domain | the full width of the flume, from 3.5 L upstream of the upstream face of the structure (x = 0) to x = 8 L |
| Structure | `constant/triSurface/structure.stl`: four corner posts and, between them, layers of four streamwise and four transverse dowels that alternate at a vertical spacing of 1 in; 144 dowels of 25.0 mm (just below 1 in, so that neighbouring dowels do not touch), from 18 in below to 18 in above the initial bed; volumetric porosity 0.72, open fraction of the frontal area 0.29 |
| Mesh | blockMesh + snappyHexMesh, castellation only (the crib is a wall patch, meshed dowel by dowel), 7.55 M cells: base cell 25.4 mm, 6.35 mm in the region of the scour hole and the deposits, 3.2 mm throughout the crib from 0.2 m below the bed to the lid (a dowel is 8 cells across); the mesh floor lies 1 L below the bed |
| Bed | immersed height-field bed on the floor patch `bottom`, cut-face apertures, van Driest wall law in stress mode (k_s = 2.35 mm); the bed within 0.3 m of the inlet is fixed |
| Turbulence | k-omega SST with the scale-adaptive term (`kOmegaSSTSAS`) |
| Sediment | d50 = 0.94 mm, s = 2.65, Engelund-Fredsoe bed load with the slope-corrected critical Shields number (theta_c0 = 0.0171), Koch-Flokstra gravitational transport, sand slide at 32 deg |
| Inflow | `constant/boundaryData/inlet`: velocity, k and omega from a precursor run of the flume channel with no-slip side walls and the same bed roughness, scaled to a bulk velocity of 0.234 m/s |
| Time | 45 s of flow on the fixed bed, then the mobile bed with a morphological factor of 200 that rises to 1000 between 75 and 115 s (Exner sub-steps of at most 0.5 mm of bed change); 50 h of morphological time at 265 s; the run ends at 266 s, the first output after 50 h |

Two numbers of this set-up are calibrated, because neither was measured
accurately in the test: the bed roughness k_s = 2.35 mm (2.5 grain diameters,
also used in the solid case) and the discharge, 0.90 times the reported value
(bulk velocity 0.234 instead of 0.260 m/s). With them the undisturbed bed
3 L upstream of the structure, away from the walls, is at 0.58 of the
critical Shields number, and the run gives a maximum scour depth of 0.47 L at
50 h.

Run with `./Allrun` (`NP` ranks, default 128). Meshing takes about 5 min and
8 GB on one core, and `decomposePar` about 4 GB. The flow run takes about
21 h on 128 ranks (AMD EPYC 9354; 0.61 s per step at a time step of about
2.1 ms). An interrupted run continues from its latest time with
`mpirun -np 128 --bind-to core ibScourPimpleFoam -parallel` (`./Allrun` would
start again from t = 0); the last three times are kept (`purgeWrite`). The bed
level `zb` and the bed shear stress `tauBed` are written every 2 s to
`postProcessing/bed/<time>/bed.vtp`, the morphological time to
`postProcessing/bed/morphTime.dat`, and velocity and k at the points of the
velocity measurements to `postProcessing/advProbes` (`system/advProbes`).
`./Allclean` removes the mesh and the results.

The run that produced the depth above started from a flow field of the
calibration (30 s on the flat bed with k-omega SST, k_s = 1.5 mm and the
reported discharge) and continued with the settings of this case. The
tutorial uses these settings from t = 0, starting from a uniform velocity.
The bed is released at 45 s in both. The mesh of that run was made with
snappyHexMesh on 32 ranks; the serial mesh of `Allrun` has 294 more cells
(7,548,384 against 7,548,090), all inside the crib 0.2 m or more below the
initial bed, which the scour hole (0.14 m deep) does not reach.

The measured beds and velocities are not part of this repository; they are
public on HydroShare (Liu, Ismail and Xu 2020,
https://www.hydroshare.org/resource/fe25e569e32e43bb8cd1378406f1d965).
