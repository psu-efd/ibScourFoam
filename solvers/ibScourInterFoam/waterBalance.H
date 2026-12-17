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
    Water balance of the run, logged every time step: volume in the fluid
    cells, net outflow through the boundaries since the start (or restart)
    and the residual, volume + outflow - initial volume. The residual holds
    every error of the transport equation and of the water transfer when the
    bed or a solid moves.

    The outflow is the flux of the volume-fraction equation times the time
    step. This is exact for the Euler scheme without sub-cycles of alpha. With
    nAlphaSubCycles > 1 or the Crank-Nicolson scheme the flux kept here is not
    the one that moved the water, and the residual is only approximate if
    water crosses the boundaries.

\*---------------------------------------------------------------------------*/

{
    const surfaceScalarField& waterFlux =
        (useIsoAdvector ? advectorPtr->alphaPhi() : alphaPhi10);
    scalar outflow = 0;
    if (solveFlow)
    {
        for (const fvsPatchScalarField& pf : waterFlux.boundaryField())
        {
            if (!pf.coupled())
            {
                outflow += sum(pf);
            }
        }
        reduce(outflow, sumOp<scalar>());
    }
    waterOutflow += outflow*runTime.deltaTValue();

    const scalar volume = ib.fluidVolume(alpha1);
    const scalar residual = volume + waterOutflow - waterVolumeStart;
    Info<< "Water balance: volume " << volume << " m3, net outflow since the"
        << " start " << waterOutflow << " m3, residual " << residual
        << " m3 (" << residual/max(waterVolumeStart, VSMALL)
        << " of the initial volume)" << endl;
}
