# damBreakMobileBed: dam break over a mobile bed

The IAHR benchmark of Soares-Frazao et al. (2012, J. Hydraul. Res. 50(4),
364-375): a 1 m wide breach between two impervious blocks releases a
reservoir into a 3.6 m wide flume over an 85 mm layer of uniform sand
(d50 = 1.61 mm) on a rigid floor.

* **Case 1:** reservoir at 0.47 m, dry sand downstream.
* **Case 2:** reservoir at 0.51 m, sand under 0.15 m of water downstream.

| Item | Setting |
|---|---|
| Solver | `ibScourInterFoam` (VOF free surface, MULES) |
| Domain | half flume (symmetry plane through the breach), reservoir and upstream tank included; the dam blocks are body-fitted walls |
| Bed | immersed height-field bed over the whole floor with a non-erodible floor (`zRigid`: the rigid flume floor and the downstream sill); the bed cuts the cells (`cutFaces true`) |
| Turbulence | k-omega SST with `density variable` (k and omega weighted by the mixture density), rough wall law k_s = 2.5 d50 |
| Sediment | Engelund-Fredsoe bed load, critical Shields number 0.047 with slope correction, Koch-Flokstra transport, sand slide at 32 deg |
| Time | 20 s of flow, gate removed instantaneously |

The water at the start reaches down to the bed everywhere, also over the ramp at
the upstream end of the sand (x = -1.5 to -1.3 m), and the cell layer at the
still-water level is partly full. Check both after changing the mesh or the bed.
The water boxes of `setFields` reach down to the mesh floor, so that every cell
that the bed cuts below the still-water level starts full; the solver replaces
the value in the solid cells below the bed at start-up.

Changed after v2.0.0: the set-up of v2.0.0 left a wedge of air under the water on
the ramp and used the `multiphaseStabilizedTurbulence` option. The buoyancy term of
that option is a source of k where water lies over air; at the wedge, and at the
plunging front of Case 2, it ran away (eddy viscosity up to 1e7 times that of
water), throttled the flow out of the reservoir for 4 to 8 s and lowered the water
level behind the gate. The reservoir of Case 1 also stood 8 mm too high.

Changed in v2.0.3: the bed cuts the cells (`cutFaces true`; `false` up to v2.0.2).
From v2.0.3 on a cell cut by the bed holds water in its fluid part, so that the
water above the moving bed is conserved with cut faces as well. The initial water
was set by cell centre before; with cut faces that leaves air in the cut cells
whose centre lies below the bed (0.7 to 4 L on the ramp and at the sill).
`cutFaces false` in `constant/immersedBoundaryDict` gives the set-up with whole
cells at the bed.

`make_case.py` writes the case; `./Allrun` runs the whole sequence (set-up,
blockMesh, setFields, bed fields, decomposition, run). Options: `CASE=1|2`,
`MESH=coarse|fine` (5 or 2.5 cm cells over the sand; 0.49 M or 1.97 M cells),
`NP` (default 32). Run times on AMD EPYC 9354 nodes: about 20 min (coarse,
32 ranks) and 60 min (fine, 64 ranks). Water levels at the gauges of the paper are
written to `postProcessing/gauges`, the bed to `postProcessing/bed`.

The measured data are not part of this repository; they are in the paper.
