/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 ibScourFoam developers (Penn State)
-------------------------------------------------------------------------------
License
    This file is part of ibScourFoam, built on OpenFOAM.

    ibScourFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    ibScourFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with ibScourFoam.  If not, see <http://www.gnu.org/licenses/>.

Application
    ibScourInterFoam

Group
    grpMultiphaseSolvers

Description
    Transient solver for two incompressible, immiscible fluids (water and
    air, VoF interface capturing) around immersed solids and over an
    immersed erodible bed: interFoam with the immersed boundary of
    libibScour.

    The volume fraction is advected by MULES (default) or by isoAdvector
    (entry 'alphaScheme isoAdvector;' in the alpha solver dictionary of
    fvSolution). No flux crosses the blocked faces between fluid and solid
    cells, so no water enters the solids; the gravity and pressure fluxes
    are reconstructed from the open faces of every cell, which keeps a
    fluid at rest over an immersed bed at rest. The velocity and turbulence
    quantities of the IB cells follow from the wall model
    (constant/immersedBoundaryDict), as in ibScourPimpleFoam.

    With cut faces ('cutFaces true;') the open fraction of a cut face
    enters each flux of the pressure equation once: the predicted flux, its
    transient (Rhie-Chow) correction, the gravity flux, the pressure flux
    and the final flux. The reconstruction of the velocity weights a cut
    face with it once, and the flux correction after the bed moves removes
    the closed faces only. With the face-value interpolation of the
    cutCentroids sub-dictionary the predicted flux and the transient
    correction use the velocity at the open-face centroid of the faces of
    cut cells, as in ibScourPimpleFoam. Euler time scheme only. The entry
    'fluxInterpolation false;' in the cutCentroids sub-dictionary keeps the
    treatment of v2.0.1 (flux of the mesh-weight face value, standard
    transient correction, open fraction applied twice in these places).
    Boundary faces cut by the bed are not treated: keep inlets and outlets
    above the bed. Runs without cut faces are not affected.

    The water of the cells at a height-field bed (bedCellVolumes, default,
    MULES without suspended load): the lowest fluid cell of a bed column
    holds water down to the bed elevation; with cut faces every cell cut by
    the bed holds water in its fluid part, the fraction theta of the cut
    geometry. The volume-fraction equation and the water balance of the log
    use these volumes, so that the water above the bed is conserved when
    the bed moves. 'bedCellVolumes false;' counts the cells as a whole
    (with cut faces the treatment of v2.0.2).

    Stage 1a: fixed solids and bed. The sediment transport with
    a wet/dry bed (stage 1b), the soil under the free surface (stage 2) and
    structures in two phases (stage 3) follow.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "correctedSnGrad.H"
#include "profiling.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "incompressibleInterPhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "isoAdvection.H"
#include "immersedBoundary.H"
#include "ibWallModel.H"
#include "ibTurbulenceConstraint.H"
#include "ibSuspendedLoad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two incompressible, isothermal immiscible fluids"
        " (VoF) around immersed solids and over an immersed bed."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createTimeControls.H"
    #include "initContinuityErrs.H"
    #include "createFields.H"
    #include "createImmersedBoundary.H"
    #include "createSuspendedLoad.H"
    #include "CourantNo.H"
    #include "alphaCourantNo.H"
    #include "setInitialDeltaT.H"

    const bool solveFlow = ib.dict().getOrDefault<bool>("solveFlow", true);
    if (!solveFlow)
    {
        Info<< "solveFlow false: the flow is not solved (bed-only test)"
            << nl << endl;
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNo.H"
        #include "alphaCourantNo.H"
        #include "setDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // Re-classify the cells if a solid or the bed moved (no-op for
        // static solids), and initialise fresh cells. The water of the
        // cells that changed between solid and fluid is transferred on
        // the old-time level of alpha, from which the transport step
        // starts; the old-time density of ddt(rho, U) follows it, so that
        // the transferred water takes its momentum along
        ib.update();
        if (ib.initialiseFreshCells(U, alpha1, p_rgh))
        {
            rho.oldTime() ==
                alpha1.oldTime()*rho1 + (scalar(1) - alpha1.oldTime())*rho2;
        }

        // The flux of the last step still crosses the faces that the new
        // solid cells close
        if
        (
            solveFlow
         && returnReduce
            (
                ib.freshCells().size() + ib.buriedCells().size(),
                sumOp<label>()
            )
        )
        {
            #include "correctFlux.H"
        }

        // --- Pressure-velocity PIMPLE corrector loop
        while (solveFlow && pimple.loop())
        {
            #include "alphaControls.H"
            #include "alphaEqnSubCycle.H"

            // Wall-model values of the IB cells from the current velocity
            ib.wallModel().correct(U);

            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                addProfiling(peqnProf, "pEqn");
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                addProfiling(turbProf, "turbulence::correct");
                turbulence->correct();
                if (nutPtr)
                {
                    ib.wallModel().correctNut(*nutPtr);
                }
            }
        }

        ib.checkFlux(phi, U);

        #include "waterBalance.H"

        // Suspended load in the water only (alpha C with the water flux);
        // the net deposition of the wet IB cells goes to the Exner step
        if (suspendedPtr)
        {
            if (!solveFlow)
            {
                ib.wallModel().correct(U);
            }
            if (nutPtr)
            {
                nutField = *nutPtr;
            }
            if (ib.hasBed())
            {
                tmp<scalarField> tErodible(ib.bed().erodibleIbCells(ib));
                if (tErodible)
                {
                    suspendedPtr->setErodible(tErodible());
                }
            }
            suspendedPtr->correctDiffusivity(mixture.nu()(), nutField);
            suspendedPtr->solve
            (
                useIsoAdvector ? advectorPtr->alphaPhi() : alphaPhi10,
                nuWater,
                alpha1
            );
            if (ib.hasBed())
            {
                ib.bed().setSuspendedExchange
                (
                    ib,
                    suspendedPtr->netDeposition()
                );
            }
        }

        // Morphodynamics: wet IB cells only drive the bed (wetThreshold)
        ib.evolveBed(runTime.deltaTValue());

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
