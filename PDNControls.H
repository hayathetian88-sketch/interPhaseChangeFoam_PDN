// Optional stabilisation controls for the PDN model, read every time step from
//
//     system/fvSolution
//     PDN
//     {
//         alphaMinNl  1e-2;    // floor of alpha1 in the lnuc source  -div(alpha1*Vs)/alpha1
//         NlMin       1e10;    // lower bound of Nl [1/m3]  (lnuc >= ln(NlMin))
//         NlMax       1e16;    // upper bound of Nl [1/m3]  (lnuc <= ln(NlMax))
//         RbMax       1e-3;    // upper bound of the bubble radius in VsEqn [m]
//         VsMax       1;       // upper bound of |Vs| [m/s]
//     }
//
// Every entry is optional.  Without the dictionary (or without an entry) the
// solver behaves exactly as before: alphaMinNl = VSMALL, no bound on Nl,
// RbMax = 1 m (the former rRb >= 1 1/m clip) and no bound on |Vs|.

const dictionary& PDNDict = mesh.solutionDict().subOrEmptyDict("PDN");

const scalar PDNalphaMinNl(PDNDict.getOrDefault<scalar>("alphaMinNl", VSMALL));
const scalar PDNNlMin(PDNDict.getOrDefault<scalar>("NlMin", 0));
const scalar PDNNlMax(PDNDict.getOrDefault<scalar>("NlMax", 0));
const scalar PDNRbMax(PDNDict.getOrDefault<scalar>("RbMax", 1.0));
const scalar PDNVsMax(PDNDict.getOrDefault<scalar>("VsMax", 0));
