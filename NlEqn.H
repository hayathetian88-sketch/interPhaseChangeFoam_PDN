surfaceScalarField alpha1f(fvc::interpolate(alpha1));
surfaceScalarField phiVvj("phiVvj", alpha1f*phiVs);
surfaceScalarField phiVv("phiVv", phi + fvc::interpolate(rho1*alpha1/rho)*phiVs);
// floor of alpha1 in the source term (PDN.alphaMinNl, default VSMALL = original behaviour)
dimensionedScalar aSmall("aSmall", dimless, PDNalphaMinNl);

fvScalarMatrix lnucEqn
(
    fvm::ddt(lnuc)
  + fv::gaussConvectionScheme<scalar>
    (
        mesh,
        phiVv,
        upwind<scalar>(mesh, phiVv)
    ).fvmDiv(phiVv, lnuc)
  + fvm::SuSp(-fvc::div(phiVv), lnuc)
  ==
  - fvc::div(phiVvj)/ max(alpha1, aSmall)
);

lnucEqn.relax();
lnucEqn.solve();

// optional bounds on Nl (PDN.NlMin / PDN.NlMax); inactive when not given
if (PDNNlMin > 0 || PDNNlMax > 0)
{
    const scalar lnMin = (PDNNlMin > 0 ? Foam::log(PDNNlMin) : -GREAT);
    const scalar lnMax = (PDNNlMax > 0 ? Foam::log(PDNNlMax) : GREAT);

    label nClip = 0;
    forAll(lnuc, celli)
    {
        if (lnuc[celli] < lnMin || lnuc[celli] > lnMax) ++nClip;
    }
    reduce(nClip, sumOp<label>());

    lnuc.primitiveFieldRef() = min(max(lnuc.primitiveField(), lnMin), lnMax);
    lnuc.correctBoundaryConditions();

    Info<< "lnuc bounded to [" << lnMin << ", " << lnMax << "]: "
        << nClip << " cells clipped" << endl;
}
Info<< "lnuc magnitude min: " 
    << min(mag(lnuc)).value() << " , max: "
    << max(mag(lnuc)).value() << nl << endl;

dimensionedScalar Nnuc_dim("Nnuc_dim", dimless/dimVolume, 1.0);
// Nnucの更新時にも次元を掛ける
Nl = exp(lnuc) * Nnuc_dim;
Info<< "Nnuc magnitude min: " 
    << min(mag(Nl)).value() << " , max: "
    << max(mag(Nl)).value() << nl << endl;
