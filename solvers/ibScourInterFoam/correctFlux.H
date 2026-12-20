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
    Volumetric flux after cells have changed between solid and fluid. The
    flux of the last pressure solve belongs to the old cells: it crosses the
    faces of the cells that have just become solid, and the transport of the
    volume fraction would carry water into them (lost; 1 L of 11.4 m3 in the
    dam break over a mobile bed). The blocked faces are closed and the flux
    is projected on a divergence-free one,

        laplacian(dt/rho, pcorr) = div(phi)

    on the fluid cells, with the solver settings of p_rgh. With the cut-face
    treatment (cutFluxInterpolation, see createImmersedBoundary.H) the flux
    of a cut face carries an open fraction already, that of the bed before
    it moved: only the faces that are closed now are removed, before and
    after the projection, and the pressure equation of the time step brings
    the flux to the new open fraction. The mask of v2.0.1 multiplies by the
    open fraction each time, which leaves the projected flux with a
    divergence in the cut cells.

\*---------------------------------------------------------------------------*/

{
    wordList pcorrTypes
    (
        p_rgh.boundaryField().size(),
        fvPatchFieldBase::zeroGradientType()
    );
    forAll(p_rgh.boundaryField(), patchi)
    {
        if (p_rgh.boundaryField()[patchi].fixesValue())
        {
            pcorrTypes[patchi] = fixedValueFvPatchScalarField::typeName;
        }
    }

    // Not registered; the name selects the solver of p_rgh
    volScalarField pcorr
    (
        IOobject
        (
            p_rgh.name(),
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh,
        dimensionedScalar(p_rgh.dimensions(), Zero),
        pcorrTypes
    );

    const volScalarField rAUcorr
    (
        "rAUcorr",
        runTime.deltaT()/(alpha1*rho1 + (scalar(1) - alpha1)*rho2)
    );
    const surfaceScalarField rAUfCorr(ib.maskedLaplacianCoeff(rAUcorr));

    // Faces that carry flow, as 0 or 1 (cut-face treatment only)
    tmp<surfaceScalarField> topenFace;

    if (cutFluxInterpolation)
    {
        topenFace = pos(ib.faceMask() - dimensionedScalar(dimless, SMALL));
    }

    surfaceScalarField phiMasked("phiMasked", phi);

    if (cutFluxInterpolation)
    {
        phiMasked *= topenFace();
    }
    else
    {
        ib.maskFlux(phiMasked);
    }

    if (pcorr.needReference())
    {
        adjustPhi(phiMasked, U, pcorr);
    }

    if (ib.pressureSubset())
    {
        ib.solvePressure
        (
            pcorr, rAUfCorr, phiMasked, phi, pimple, pRefCell, scalar(0)
        );
    }
    else
    {
        while (pimple.correctNonOrthogonal())
        {
            fvScalarMatrix pcorrEqn
            (
                fvm::laplacian(rAUfCorr, pcorr) == fvc::div(phiMasked)
            );
            pcorrEqn.setReference(pRefCell, scalar(0));
            ib.maskNonOrthCorrection(pcorrEqn, ib.ibTouchMask());
            ib.fixSolidCells(pcorrEqn);
            pcorrEqn.solve(p_rgh.select(pimple.finalInnerIter()));

            if (pimple.finalNonOrthogonalIter())
            {
                phi = phiMasked - pcorrEqn.flux();
            }
        }
    }

    if (cutFluxInterpolation)
    {
        phi *= topenFace();
    }
    else
    {
        ib.maskFlux(phi);
    }
}
