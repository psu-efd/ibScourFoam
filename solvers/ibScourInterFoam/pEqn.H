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

Description
    Pressure corrector of interFoam with blocked immersed-boundary faces:
    no flux (volumetric, gravity or pressure) crosses a face between fluid
    and solid cells, the solid cells are pinned and the velocity is
    reconstructed from the fluxes of the open faces. With cut faces
    (cutFluxInterpolation, see createImmersedBoundary.H) the open fraction
    of a cut face enters the predicted flux, the transient correction, the
    gravity flux, the pressure flux and the final flux once each, and the
    reconstruction of the velocity weights a cut face with the open
    fraction once; with the face-value interpolation the predicted flux
    and the transient correction use the velocity at the open-face centroid
    of the faces of cut cells. This holds for the faces between two cells:
    a boundary face cut by the bed takes the full-face velocity and the
    unmasked rAU in constrainPressure, as in v2.0.1.

\*---------------------------------------------------------------------------*/

{
    volScalarField rAU("rAU", 1.0/UEqn.A());

    // rAU on the faces with the blocked faces removed
    const surfaceScalarField rAUf(ib.maskedLaplacianCoeff(rAU));

    volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));

    surfaceScalarField phiHbyA("phiHbyA", fvc::flux(HbyA));

    // Faces that carry flow, as 0 or 1 (cut-face treatment only)
    tmp<surfaceScalarField> topenFace;

    if (cutFluxInterpolation)
    {
        topenFace = pos(ib.faceMask() - dimensionedScalar(dimless, SMALL));
        const surfaceScalarField& openFace = topenFace();

        // Cut faces: flux of HbyA from the velocity at the open-face
        // centroid of the faces of cut cells (the mesh-weight face value
        // without the face-value interpolation), times the open fraction
        // of the face
        ib.correctCutFlux(HbyA, phiHbyA);
        MRF.makeRelative(phiHbyA);
        ib.maskFlux(phiHbyA);

        // The Rhie-Chow transient correction compares the old flux with the
        // flux of the old velocity. The old flux carries the open fraction
        // of the face, so the flux of the old velocity is taken in the same
        // way (open-face centroid, masked); otherwise the closed part of
        // the face enters the correction every step. The difference
        // carries the open fraction once and is not masked again; openFace
        // removes the old flux of the faces that have closed since. On a
        // face whose open fraction changed with the bed, the difference
        // also holds the change of the aperture times the face velocity;
        // the coefficient of the correction limits it
        surfaceScalarField phiU0(fvc::flux(U.oldTime()));
        ib.correctCutFlux(U.oldTime(), phiU0);
        ib.maskFlux(phiU0);

        const surfaceScalarField phiCorr(phi.oldTime() - phiU0);

        tmp<fv::ddtScheme<vector>> ddtU
        (
            fv::ddtScheme<vector>::New
            (
                mesh,
                mesh.ddtScheme("ddt(" + U.name() + ')')
            )
        );

        phiHbyA +=
            openFace
           *MRF.zeroFilter
            (
                fvc::interpolate(rho*rAU)
               *ddtU.ref().fvcDdtPhiCoeff(U.oldTime(), phi.oldTime(), phiCorr)
               *phiCorr/mesh.time().deltaT()
            );
    }
    else
    {
        // Treatment of v2.0.1: every case without cut faces, and cut faces
        // with "fluxInterpolation false;" or a time scheme other than Euler
        phiHbyA +=
            MRF.zeroFilter(fvc::interpolate(rho*rAU)*fvc::ddtCorr(U, phi));

        MRF.makeRelative(phiHbyA);
        ib.maskFlux(phiHbyA);
    }

    if (p_rgh.needReference())
    {
        adjustPhi(phiHbyA, U, p_rgh);
    }

    // Gravity and surface-tension flux on the open faces only
    surfaceScalarField phig
    (
        (
            mixture.surfaceTensionForce()
          - ghf*fvc::snGrad(rho)
        )*rAUf*mesh.magSf()
    );

    // phig is built with the laplacian coefficient, which stays finite on
    // the faces between two solid cells, so a density jump inside a solid
    // (the free surface through a cylinder) puts a buoyancy flux on faces
    // that carry no flow; it would survive the subset pressure solve and
    // throttle the time step through the Courant number
    if (cutFluxInterpolation)
    {
        // The laplacian coefficient carries the open fraction of the cut
        // faces already, as the pressure flux does: only the closed faces
        // are removed, so that the gravity flux and the pressure flux of a
        // cut face carry the same open fraction
        phig *= topenFace();
        phiHbyA += phig;
    }
    else
    {
        // v2.0.1: the open fraction of a cut face is applied a second time
        // to the predicted flux and its transient correction, and to the
        // gravity flux
        phiHbyA += phig;
        ib.maskFlux(phiHbyA);
    }

    // Update the pressure BCs to ensure flux consistency; the unmasked
    // rAU is used because the boundary faces of solid cells have
    // rAUf = 0 (their flux and velocity are zero as well)
    constrainPressure(p_rgh, U, phiHbyA, rAU, MRF);

    if (pimple.nCorrPISO() <= 1)
    {
        tUEqn.clear();
    }

    if (ib.pressureSubset())
    {
        ib.solvePressure
        (
            p_rgh,
            rAUf,
            phiHbyA,
            phi,
            pimple,
            pRefCell,
            getRefCellValue(p_rgh, pRefCell)
        );
    }
    else
    {
        while (pimple.correctNonOrthogonal())
        {
            fvScalarMatrix p_rghEqn
            (
                fvm::laplacian(rAUf, p_rgh) == fvc::div(phiHbyA)
            );

            p_rghEqn.setReference
            (
                pRefCell,
                getRefCellValue(p_rgh, pRefCell)
            );
            ib.maskNonOrthCorrection(p_rghEqn, ib.ibTouchMask());
            ib.fixSolidCells(p_rghEqn);

            p_rghEqn.solve(p_rgh.select(pimple.finalInnerIter()));

            if (pimple.finalNonOrthogonalIter())
            {
                phi = phiHbyA - p_rghEqn.flux();

                // Faces between solid cells carry a correction flux of the
                // decoupled solid block; it is not part of the fluid. The
                // flux of a cut face carries the open fraction already
                if (cutFluxInterpolation)
                {
                    phi *= topenFace();
                }
                else
                {
                    ib.maskFlux(phi);
                }
            }
        }
    }

    #include "continuityErrs.H"

    p_rgh.relax();

    // Velocity from the open-face fluxes: the pressure flux is
    // phiHbyA - phi; the faces that carry no flow are masked before the
    // division and carry nothing in the reconstruction. The reconstruction
    // weights a cut face with its open fraction itself (the closed part of
    // the face is zero-gradient data), so that with the cut-face treatment
    // only the closed faces are removed here; the mask of v2.0.1 gives a
    // cut face the open fraction squared
    U = HbyA
      + rAU*ib.reconstruct
        (
            (cutFluxInterpolation ? topenFace() : ib.faceMask())
           *(phig - (phiHbyA - phi))
           /(rAUf + dimensionedScalar(rAUf.dimensions(), VSMALL))
        );
    U.correctBoundaryConditions();
    fvOptions.correct(U);

    // Diagnostic (PIMPLE ibMomentumBudget): balance of the IB cell with
    // the largest velocity, to find what feeds a runaway pit cell
    if (pimple.dict().getOrDefault<bool>("ibMomentumBudget", false))
    {
        const labelList& ibc = ib.ibCells();
        const vectorField& Ui = U.primitiveField();
        label iMax = -1;
        scalar uMax = -1;
        forAll(ibc, i)
        {
            if (mag(Ui[ibc[i]]) > uMax)
            {
                uMax = mag(Ui[ibc[i]]);
                iMax = i;
            }
        }
        const scalar gUMax = returnReduce(uMax, maxOp<scalar>());
        // Field construction evaluates the processor patches: all ranks
        const volScalarField AU(UEqn.A());
        if (iMax >= 0 && uMax == gUMax)
        {
            const label c = ibc[iMax];
            const scalar A = AU[c];
            const scalar Vc = mesh.V()[c];
            const scalar sink =
                ib.wallModel().wallCoeff()[iMax]*ib.ibWallArea()[iMax]
               *rho[c]/Vc;
            scalar sumPhi = 0;
            scalar maxPhi = 0;
            label nOpen = 0;
            for (const label facei : mesh.cells()[c])
            {
                if (facei < mesh.nInternalFaces())
                {
                    const scalar f = phi[facei];
                    sumPhi += (mesh.owner()[facei] == c ? f : -f);
                    maxPhi = max(maxPhi, mag(f));
                    nOpen += (ib.faceMask()[facei] > 0.5);
                }
            }
            Pout<< "IB budget: cell " << c << " at " << mesh.C()[c]
                << " dist " << ib.distance()[c]
                << " |U| " << uMax << " |U_old| " << mag(U.oldTime()[c])
                << " |HbyA| " << mag(HbyA[c])
                << " |rAU recon| " << mag(Ui[c] - HbyA[c])
                << " A " << A << " rho/dt " << rho[c]/runTime.deltaTValue()
                << " sink " << sink << " rAU " << rAU[c]
                << " openFaces " << nOpen << " maxPhi " << maxPhi
                << " sumPhi " << sumPhi << " V " << Vc << endl;
        }
    }
    ib.correctU(U);

    p == p_rgh + rho*gh;

    if (p_rgh.needReference())
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pRefValue - getRefCellValue(p, pRefCell)
        );
        p_rgh = p - rho*gh;
    }
}
