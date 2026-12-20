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
    Construct the immersed boundary, register its turbulence constraint and
    include the immersed solids in the wall distance (as ibScourPimpleFoam).
    Read the switch of the cut-face fluxes of the pressure equation.

\*---------------------------------------------------------------------------*/

immersedBoundary& ib =
    const_cast<immersedBoundary&>(immersedBoundary::New(mesh));

{
    PtrList<fv::option>& optionList = fvOptions;
    bool found = false;
    forAll(optionList, i)
    {
        if (isA<fv::ibTurbulenceConstraint>(optionList[i]))
        {
            found = true;
        }
    }
    const bool turbulent =
    (
        mesh.foundObject<volScalarField>("k")
     || mesh.foundObject<volScalarField>("omega")
     || mesh.foundObject<volScalarField>("epsilon")
    );
    if (!found && turbulent)
    {
        dictionary constraintDict;
        constraintDict.add("type", fv::ibTurbulenceConstraint::typeName);
        optionList.push_back
        (
            fv::option::New("ibTurbulence", constraintDict, mesh)
        );
    }
}

ib.correctWallDistance();

volScalarField* nutPtr = mesh.getObjectPtr<volScalarField>("nut");

// The volume fraction of the solid cells follows the fluid next to them
ib.correctSolidAlpha(alpha1);
alpha2 = 1.0 - alpha1;
rho == alpha1*rho1 + alpha2*rho2;
rho.oldTime() = rho;
mixture.correct();

// Optional ghost-free volume fraction (solid cells zero) for function objects
// that integrate alpha, e.g. interfaceHeight gauges: the solid cells carry the
// ghost extension of correctSolidAlpha, which is not water
autoPtr<volScalarField> alphaFluidPtr;
if (ib.dict().getOrDefault<bool>("fluidAlphaField", false))
{
    alphaFluidPtr.reset
    (
        new volScalarField
        (
            IOobject
            (
                alpha1.name() + "Fluid",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            alpha1
        )
    );
    ib.fluidOnly(alpha1, *alphaFluidPtr);
    Info<< "Writing the ghost-free volume fraction " << alphaFluidPtr->name()
        << " for function objects" << endl;
}

// Cut faces: the open fraction of a cut face applied once (pEqn.H,
// correctFlux.H). It enters the predicted flux, its Rhie-Chow transient
// correction, the gravity flux, the pressure flux and the final flux of the
// pressure equation once each, the reconstruction of the velocity weights a
// cut face with it once, and the flux correction after cells change between
// solid and fluid removes the closed faces only; with or without the
// "faceInterpolation" of the cutCentroids sub-dictionary. With it, the
// predicted flux and the transient correction use the velocity at the
// open-face centroid (as ibScourPimpleFoam). All of this is for the faces
// between two cells; a boundary face cut by the bed is treated as in v2.0.1
// (constrainPressure in pEqn.H).
// "fluxInterpolation false;" in that sub-dictionary keeps the treatment of
// v2.0.1: flux of the mesh-weight face value, standard transient correction,
// and the open fraction applied twice to the predicted flux, the transient
// correction and the gravity flux (and to the final flux of the full-mesh
// pressure solve), in the velocity reconstruction and in the flux
// correction. That treatment lowers the bed shear stress on a bed inclined
// to the mesh, lets the volume fraction exceed one when the bed moves, and
// amplifies the current that the surface tension starts where the free
// surface meets a cut bed (tests/freeSurface/README.md). Default on:
// results of v2.0.1 with cut faces are reproduced only with
// "fluxInterpolation false;"
const bool cutFluxRequested =
(
    ib.cutFaces()
 && ib.dict().subOrEmptyDict("cutCentroids").getOrDefault<bool>
    (
        "fluxInterpolation",
        true
    )
);

bool cutFluxInterpolation = cutFluxRequested;

if (cutFluxInterpolation)
{
    // The cut-face transient correction is written for the Euler scheme;
    // with another scheme the whole treatment of v2.0.1 is kept
    const word ddtUScheme(mesh.ddtScheme("ddt(" + U.name() + ')'));

    if (ddtUScheme != fv::EulerDdtScheme<vector>::typeName)
    {
        WarningInFunction
            << "The cut-face fluxes of the pressure equation"
            << " (cutCentroids fluxInterpolation) need the Euler scheme for"
            << " ddt(" << U.name() << "), found " << ddtUScheme
            << ": switched off, treatment of v2.0.1" << endl;

        cutFluxInterpolation = false;
    }
}

if (ib.cutFaces())
{
    Info<< "Immersed boundary: fluxes of the pressure equation on cut faces: ";

    if (cutFluxInterpolation)
    {
        Info<< "open fraction applied once, predicted flux from the "
            << (
                   ib.faceInterpolation()
                 ? "velocity at the open-face centroid"
                 : "mesh-weight face value (faceInterpolation off)"
               );
    }
    else
    {
        Info<< "treatment of v2.0.1";
    }

    if (cutFluxRequested && !cutFluxInterpolation)
    {
        Info<< " (cutCentroids fluxInterpolation needs the Euler scheme for"
            << " ddt(" << U.name() << "))" << endl;
    }
    else
    {
        Info<< " (cutCentroids fluxInterpolation "
            << (cutFluxInterpolation ? "true" : "false") << ")" << endl;
    }
}
