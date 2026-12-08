Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


Info<< "Creating phaseChangeTwoPhaseMixture\n" << endl;
autoPtr<phaseChangeTwoPhaseMixture> mixture =
    phaseChangeTwoPhaseMixture::New(U, phi);

volScalarField& alpha1(mixture->alpha1());
volScalarField& alpha2(mixture->alpha2());

const dimensionedScalar& rho1 = mixture->rho1();
const dimensionedScalar& rho2 = mixture->rho2();


// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    alpha1*rho1 + alpha2*rho2
);
rho.oldTime();


// Construct interface from alpha1 distribution
interfaceProperties interface(alpha1, U, mixture());

// Construct incompressible turbulence model
autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, mixture())
);


#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"


volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    p_rgh,
    pimple.dict(),
    pRefCell,
    pRefValue
);

Info<< "Creating Wall Distance Field (yn)\n" << endl;

volScalarField yn
(
    IOobject
    (
        "yn",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("yn", dimLength, 0.0)
);

if (yn.headerOk())
{
    Info<< "Reading wall distance field yn\n" << endl;
}
else
{
    Info<< "Calculating wall distance field yn\n" << endl;
    
    wallDist y(mesh);
    yn = y.y();
}

// DEBUG
volScalarField slipDensityCorr
(
    IOobject
    (
        "slipDensityCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("slipDensityCorr", dimless/dimTime, 0.0) // 次元は [1/s]
);


volScalarField vDotvmcAlphal
(
    IOobject
    (
        "vDotvmcAlphal",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("vDotvmcAlphal", dimless/dimTime, 0.0) // 次元は [1/s]
);
volScalarField vDotvAlphal
(
    IOobject
    (
        "vDotvAlphal",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("vDotvAlphal", dimless/dimTime, 0.0) // 次元は [1/s]
);
volScalarField vDotcAlphal
(
    IOobject
    (
        "vDotcAlphal",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("vDotcAlphal", dimless/dimTime, 0.0) // 次元は [1/s]
);
volScalarField vDotcP
(
    IOobject
    (
        "vDotcP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE // 時間ディレクトリに出力
    ),
    mesh,
    dimensionedScalar("vDotcP", dimless/dimTime/dimPressure, 0.0) // 次元は [1/(Pa・s)]
);
volScalarField vDotvP
(
    IOobject
    (
        "vDotvP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE // 時間ディレクトリに出力
    ),
    mesh,
    dimensionedScalar("vDotvP", dimless/dimTime/dimPressure, 0.0) // 次元は [1/(Pa・s)]
);
volScalarField pslipdiv
(
    IOobject
    (
        "pslipdiv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE // 時間ディレクトリに出力
    ),
    mesh,
    dimensionedScalar("pslipdiv", dimless/dimTime, 0.0) // 次元は [1/(Pa・s)]
);
//

const dimensionSet dimStress(dimMass/dimLength/sqr(dimTime));

volVectorField taus
(
    IOobject
    (
        "taus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("taus", dimForce/dimVolume, vector::zero)
);

const dimensionSet revdimlength(dimless/dimLength);

volScalarField rRb
(
    IOobject
    (
        "rRb",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", revdimlength, 0.0)
);


volVectorField Vs
(
    IOobject
    (
        "Vs",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volVectorField Vv
(
    IOobject
    (
        "Vv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity, vector::zero)
);

const dimensionSet revdimtime(dimless/dimTime);

volScalarField time_coeff
(
    IOobject
    (
        "time_coeff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", revdimtime, 0.0)
);

volScalarField limitedAlpha1
(
    IOobject
    (
        "limitedAlpha1",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    min(max(alpha1, scalar(1e-8)), scalar(1))
);

volScalarField Ks
(
    IOobject
    (
        "Ks",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Ks", dimVelocity/(dimPressure/dimLength), 0.0)
);

surfaceScalarField Ksf
(
    IOobject
    (
        "Ksf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Ksf", dimVelocity/(dimPressure/dimLength), 0.0)
);

volVectorField pcoeff
(
    IOobject
    (
        "pcoeff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    ((rho1 - rho2)/rho)*Vs
);

surfaceScalarField pslipf
(
    IOobject
    (
        "pslipf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::flux(pcoeff * limitedAlpha1 * (1.0 - limitedAlpha1))
);

forAll(pslipf.boundaryField(), patchi)
{
    if (!mesh.boundary()[patchi].coupled())
    {
        pslipf.boundaryFieldRef()[patchi] = 0.0;
    }
}

volScalarField Reb
(
    IOobject("Reb", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("Reb", dimless, 0.0)
);

surfaceScalarField phiVs
(
    IOobject
    (
        "phiVs",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::flux(Vs)
);

// --- 気泡核数（PDN） -------------------------------------------------------
// 基準核数 n0 と核径 dNuc は SchnerrSauerCoeffs の n, dNuc から読む
const dictionary& ssCoeffsDict =
    mixture->optionalSubDict(mixture->type() + "Coeffs");
const dimensionedScalar n0("n", dimless/dimVolume, ssCoeffsDict);
const dimensionedScalar dNuc("dNuc", dimLength, ssCoeffsDict);

// 核の体積分率（SS の alphaNuc と同じ定義，定数）
const dimensionedScalar VnucN0("VnucN0", n0*constant::mathematical::pi*pow3(dNuc)/6);
const dimensionedScalar aNuc("aNuc", VnucN0/(1.0 + VnucN0));

Info<< "PDN: n0 = " << n0.value() << " [1/m3], dNuc = " << dNuc.value()
    << " [m], aNuc = " << aNuc.value() << nl << endl;

// 無次元の気泡核数密度  nHat = n/n0 = alpha_l*Nl/n0
//   内部値: 初期の alpha_l（全域純液なら 1）
//   流入: fixedValue 1，流出: inletOutlet (inletValue 1)，壁: zeroGradient
volScalarField nHat
(
    IOobject
    (
        "nHat",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);
nHat.oldTime();

// 液相体積あたりの気泡核数（出力用・SS の rRb 用）
volScalarField Nl
(
    IOobject
    (
        "Nl",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    n0*nHat/max(alpha1, dimensionedScalar("aMinNl", dimless, 1e-6))
);

// alphaEqn が実際に使った蒸気体積フラックス（MULES 後，サブサイクル合計）
surfaceScalarField alphaPhiv
(
    IOobject
    (
        "alphaPhiv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimVolume/dimTime, Zero)
);


forAll(phiVs.boundaryField(), patchi)
{
    if (!mesh.boundary()[patchi].coupled())
    {
        phiVs.boundaryFieldRef()[patchi] = 0.0;
    }
}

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

mesh.setFluxRequired(p_rgh.name());
mesh.setFluxRequired(alpha1.name());

#include "createFvOptions.H"

IOobject alphaPhi10Header
(
    IOobject::groupName("alphaPhi0", alpha1.group()),
    runTime.timeName(),
    mesh,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);

// MULES flux from previous time-step
surfaceScalarField alphaPhi10
(
    alphaPhi10Header,
    phi*fvc::interpolate(alpha1)
);
