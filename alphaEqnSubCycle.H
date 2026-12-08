{
    // Standard face-flux compression coefficient
    surfaceScalarField phic(interface.cAlpha()*mag(phi/mesh.magSf()));

    // Add the optional isotropic compression contribution
    if (icAlpha > 0)
    {
        phic *= (1.0 - icAlpha);
        phic += (interface.cAlpha()*icAlpha)*fvc::interpolate(mag(U));
    }

    if (nAlphaSubCycles > 1)
    {
        dimensionedScalar totalDeltaT = runTime.deltaT();
        surfaceScalarField rhoPhiSum
        (
            IOobject
            (
                "rhoPhiSum",
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedScalar(rhoPhi.dimensions(), Zero)
        );
        surfaceScalarField alphaPhivSum
        (
            IOobject
            (
                "alphaPhivSum",
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedScalar(alphaPhiv.dimensions(), Zero)
        );

        for
        (
            subCycle<volScalarField> alphaSubCycle(alpha1, nAlphaSubCycles);
            !(++alphaSubCycle).end();
        )
        {
            #include "alphaEqn.H"
            rhoPhiSum += (runTime.deltaT()/totalDeltaT)*rhoPhi;
            alphaPhivSum += (runTime.deltaT()/totalDeltaT)*alphaPhiv;
        }

        rhoPhi = rhoPhiSum;
        alphaPhiv = alphaPhivSum;
    }
    else
    {
        #include "alphaEqn.H"
    }
    rho == alpha1*rho1 + alpha2*rho2;
}
