// Optional suspended load (constant/sedimentProperties, entries of suspendedSedimentFoam)
// Viscosity of the water (phase 1) for the wall law and the reference
// concentration of the suspended load
const scalar nuWater =
    gAverage(mixture.nuModel1().nu()().primitiveField());

// Eddy viscosity for the sediment diffusivity (zero when laminar)
volScalarField nutField
(
    IOobject("nutSediment", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
    mesh,
    dimensionedScalar(dimViscosity, Zero)
);
if (nutPtr)
{
    nutField = *nutPtr;
}

autoPtr<ibSuspendedLoad> suspendedPtr;
{
    IOobject sedIO
    (
        "sedimentProperties",
        runTime.constant(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    );

    if (sedIO.typeHeaderOk<IOdictionary>(true))
    {
        IOdictionary sedimentProperties(sedIO);

        if (sedimentProperties.getOrDefault<bool>("solveSediment", true))
        {
            Info<< "Reading sedimentProperties: suspended load on" << endl;
            suspendedPtr.reset
            (
                new ibSuspendedLoad(mesh, sedimentProperties, ib, nuWater)
            );
        }
    }
}

// Water volume of the cells at the bed: with bedCellVolumes (default where
// the options allow it) the lowest fluid cell of every bed column holds water
// down to the bed elevation, and the conserved volume is the water above the
// bed; otherwise the fluid cells count as a whole
if (ib.hasBed())
{
    string reason;
    if (!ib.dict().getOrDefault<bool>("bedCellVolumes", true))
    {
        reason = "bedCellVolumes false";
    }
    else if (ib.cutFaces())
    {
        reason = "cutFaces";
    }
    else if (useIsoAdvector)
    {
        reason = "isoAdvector";
    }
    else if (suspendedPtr)
    {
        reason = "suspended load";
    }
    if (reason.empty())
    {
        ib.useBedCellVolumes();
    }
    else
    {
        Info<< "Immersed boundary: the cells at the bed hold water as whole"
            << " cells (" << reason << ")" << endl;
    }
}

// Water balance of the run: the volume in the fluid cells plus the net
// outflow through the boundaries stays equal to the initial volume
const scalar waterVolumeStart = ib.fluidVolume(alpha1);
scalar waterOutflow = 0;
