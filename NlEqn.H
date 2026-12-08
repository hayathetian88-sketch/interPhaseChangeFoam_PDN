// 気泡核数の輸送（保存形・整合輸送）
//
//   nHat = n/n0 = alpha_l*Nl/n0   （混合体積あたりの気泡核数を基準核数 n0 で無次元化）
//
//   d(nHat)/dt + div(nHat u_v) = nHat*mdot/(rho_l*alpha_l)
//
// 右辺は「v_s = 0 なら Nl は一定（元の SS と一致）」とするための O(rho_v/rho_l) の微小項。
//
// 整合輸送: nHat のフラックスを，alphaEqn が実際に使った気泡（蒸気+核）体積の
// 数値フラックス Fa から作る
//
//   Fn = Fa * beta_upwind,   beta = nHat/a_b,   a_b = alpha_v + aNuc
//
// こうすると，beta（= 気泡1個あたりの体積の逆数）が一様なら輸送後も一様のままになり，
// MULES の制限・界面圧縮を含めて，輸送だけでは気泡半径が変わらない。
// beta は旧時刻値を使う（α の陽的更新と時間レベルをそろえるため）。
// 陽解法なので，核の分は気相速度に対する Co <= 1 が必要。
{
    // ---------- 旧時刻の量 ----------
    const volScalarField& nHat0   = nHat.oldTime();
    const volScalarField& alpha10 = alpha1.oldTime();

    // 気泡+核の体積分率 a_b と，気泡体積あたりの個数 beta = nHat/a_b
    volScalarField ab0("ab0", (1.0 - alpha10) + aNuc);
    volScalarField beta0("beta0", nHat0/ab0);

    // ---------- a_b を運んだ数値フラックス Fa ----------
    //  蒸気分: alphaEqn で MULES が実際に使ったフラックス alphaPhiv
    //  核の分: 気相速度 u_v = j + alpha_l*Vs で運ぶ（純液でも核が流れるように）
    //  （NlEqn は VsEqn より前に呼ぶので，phi, pslipf, phiVs は alphaEqn と同じもの）
    surfaceScalarField phiVv
    (
        "phiVv",
        phi + pslipf + fvc::interpolate(alpha1)*phiVs
    );
    surfaceScalarField Fa("Fa", alphaPhiv + aNuc*phiVv);

    // ---------- 整合輸送: nHat のフラックス = Fa × beta（Fa の向きで風上） ----------
    surfaceScalarField Fn
    (
        "Fn",
        Fa*upwind<scalar>(mesh, Fa).interpolate(beta0)
    );

    // ---------- SS 拡張のための微小ソース  nHat*mdot/(rho_l*alpha_l) ----------
    Pair<tmp<volScalarField>> mDot = mixture->mDotAlphal();
    volScalarField mDotNet
    (
        "mDotNet",
        mDot[0]()*(1.0 - alpha1) + mDot[1]()*alpha1     // 凝縮が正 [kg/m3/s]
    );
    volScalarField Sn
    (
        "Sn",
        nHat0*mDotNet
       /(rho1*max(alpha1, dimensionedScalar("aMinSn", dimless, 1e-3)))
    );

    // ---------- 陽的更新 ----------
    nHat = nHat0 - runTime.deltaT()*fvc::div(Fn) + runTime.deltaT()*Sn;

    // ---------- 安全策と診断 ----------
    label nNeg = 0;
    forAll(nHat, celli)
    {
        if (nHat[celli] < 0) ++nNeg;
    }
    reduce(nNeg, sumOp<label>());

    nHat = max(nHat, dimensionedScalar("zero", dimless, Zero));

    // optional bounds on Nl (PDN.NlMin / PDN.NlMax); inactive when not given
    if (PDNNlMin > 0 || PDNNlMax > 0)
    {
        const scalarField nHatPre(nHat.primitiveField());

        if (PDNNlMin > 0)
        {
            nHat = max(nHat, alpha1*(PDNNlMin/n0.value()));
        }
        if (PDNNlMax > 0)
        {
            nHat = min(nHat, alpha1*(PDNNlMax/n0.value()));
        }

        label nClip = 0;
        forAll(nHat, celli)
        {
            if (mag(nHat[celli] - nHatPre[celli]) > SMALL*max(nHatPre[celli], 1.0))
            {
                ++nClip;
            }
        }
        reduce(nClip, sumOp<label>());

        Info<< "Nl bounded to [" << PDNNlMin << ", " << PDNNlMax << "]: "
            << nClip << " cells clipped" << endl;
    }

    nHat.correctBoundaryConditions();

    // SS 用の Nl（SS 側で limitedAlpha1 を掛けるので，結果は n0*nHat に戻る）
    Nl = n0*nHat/max(alpha1, dimensionedScalar("aMinNl", dimless, 1e-6));

    Info<< "nHat: total = " << fvc::domainIntegrate(nHat).value()
        << "  min = " << min(nHat).value()
        << "  max = " << max(nHat).value()
        << "  negative cells = " << nNeg << nl
        << "Nl/n0 (alpha1 > 0.5): min = "
        << gMin((pos(alpha1 - 0.5)*Nl/n0 + (1.0 - pos(alpha1 - 0.5))*GREAT)().primitiveField())
        << "  max = "
        << gMax((pos(alpha1 - 0.5)*Nl/n0)().primitiveField()) << endl;
}
