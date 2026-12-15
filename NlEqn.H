surfaceScalarField alpha1f(fvc::interpolate(alpha1));
surfaceScalarField phiVvj("phiVvj", alpha1f*phiVs);
surfaceScalarField phiVv("phiVv", phi + fvc::interpolate(rho1*alpha1/rho)*phiVs);
dimensionedScalar aSmall("aSmall", dimless, 1e-2);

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
const scalar NlMin = 1e6;
const scalar NlMax = 1e13;
lnuc = min
(
  max(lnuc, dimensionedScalar("lnucMin", lnuc.dimensions(), Foam::log(NlMin))),
  dimensionedScalar("lnucMax", lnuc.dimensions(), Foam::log(NlMax))
);
Info<< "lnuc magnitude min: " 
    << min(mag(lnuc)).value() << " , max: "
    << max(mag(lnuc)).value() << nl << endl;

dimensionedScalar Nnuc_dim("Nnuc_dim", dimless/dimVolume, 1.0);
// Nnucの更新時にも次元を掛ける
Nl = exp(lnuc) * Nnuc_dim;
Info<< "Nnuc magnitude min: " 
    << min(mag(Nl)).value() << " , max: "
    << max(mag(Nl)).value() << nl << endl;