// Optional controls for the PDN model, read every outer iteration from
//
//     system/fvSolution
//     PDN
//     {
//         NlMin          1e10;   // lower bound of Nl [1/m3] (nHat >= alpha1*NlMin/n0)
//         NlMax          1e16;   // upper bound of Nl [1/m3] (nHat <= alpha1*NlMax/n0)
//         RbMax          1e-3;   // upper bound of the bubble radius in VsEqn [m]
//         VsMax          1;      // upper bound of |Vs| [m/s]
//         slipNucRadius  true;   // VsEqn: Rb from alpha_v/n without alphaNuc,
//                                //        floored at the nucleus radius dNuc/2
//         NlConstantOnPhaseChange false; // true: d(nHat)/dt+div = nHat*mdot/(rho_l alpha_l)
//                                // (Nl constant when Vs = 0, as in the original SS);
//                                // false: nuclei number exactly conserved
//     }
//
// Every entry is optional.  Without the dictionary (or without an entry):
// no bound on Nl, RbMax = 1 m (the former rRb >= 1 1/m clip), no bound on |Vs|
// and the slip uses the Schnerr-Sauer bubble radius (slipNucRadius false).

const dictionary& PDNDict = mesh.solutionDict().subOrEmptyDict("PDN");

const scalar PDNNlMin(PDNDict.getOrDefault<scalar>("NlMin", 0));
const scalar PDNNlMax(PDNDict.getOrDefault<scalar>("NlMax", 0));
const scalar PDNRbMax(PDNDict.getOrDefault<scalar>("RbMax", 1.0));
const scalar PDNVsMax(PDNDict.getOrDefault<scalar>("VsMax", 0));
const bool   PDNslipNucRadius(PDNDict.getOrDefault<bool>("slipNucRadius", false));
const bool   PDNNlConstantOnPhaseChange
(
    PDNDict.getOrDefault<bool>("NlConstantOnPhaseChange", false)
);
