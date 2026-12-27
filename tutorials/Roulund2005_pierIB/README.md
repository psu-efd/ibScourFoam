# Roulund2005_pierIB: live-bed scour at a vertical pier (immersed bed)

Clear-water to live-bed scour around a vertical circular pier, after the
experiment and model of Roulund et al. (2005, J. Fluid Mech. 534, 351-401):
pier diameter D = 0.1 m, flow depth 0.2 m under a rigid lid, depth-mean
velocity 0.46 m/s, sand d50 = 0.26 mm.

| Item | Setting |
|---|---|
| Solver | `ibScourPimpleFoam` |
| Mesh | blockMesh + snappyHexMesh (pier as a wall patch), 8.0 M cells; the mesh floor lies 0.1 m below the bed so that every bed column has cells below the bed |
| Bed | immersed height-field bed on the floor patch `bottom`, cut-face apertures with cut-cell corrections, van Driest wall law (k_s = 0.7 mm) |
| Turbulence | k-omega SST |
| Sediment | Engelund-Fredsoe bed load with the slope-corrected critical Shields number (theta_c0 = 0.05), Koch-Flokstra gravitational transport, sand slide at 32 deg |
| Inflow | `constant/boundaryData/inlet`: developed profile from a precursor channel run |
| Time | 20 s of flow on the fixed bed, then the mobile bed with a morphological factor of 2 up to t = 170 s (5 min of morphological time) and of 10 from t = 180 s (Exner sub-steps of at most 0.1 mm of bed change); the run ends at t = 324 s, 30 min of morphological time |

With this set-up the scour depth at the upstream edge of the pier is 0.88 D
at the last bed output (29.3 min of morphological time); 1.03 D was measured
at 30 min.

Run with `./Allrun` (`NP` ranks, default 128). Meshing takes about 15 min and
13 GB on one core. The flow run takes about 72 h on 128 ranks (AMD EPYC 9354;
0.62 s per step at a time step of 0.6 to 1.0 ms), of which the first 170 s
(5 min of morphological time) take about 36 h; shorten the run with `endTime`
in `system/controlDict`. An interrupted run continues from its latest time
with `mpirun -np 128 --bind-to core ibScourPimpleFoam -parallel` (`./Allrun`
would start again from t = 0). The flow fields are written every 5 s and all
of them are kept (about 70 GB at the end; set `purgeWrite` in
`system/controlDict` to keep fewer). The bed level `zb` and the bed shear
stress `tauBed` are written every 5 s to `postProcessing/bed/<time>/bed.vtp`
and the morphological time to `postProcessing/bed/morphTime.dat`.
`./Allclean` restores the initial state.

The run that produced the depth above took its first 20 s, the flow over the
fixed bed, from a run with v2.0.0 of the same set-up and continued with
v2.0.4. The tutorial runs all of it with the current version.

The same configuration with a body-fitted, deforming bed is
`../Roulund2005_pierBF`.
