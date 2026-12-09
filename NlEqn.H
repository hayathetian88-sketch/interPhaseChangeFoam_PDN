// 気泡核数の輸送（保存形・整合輸送）
//
//   nHat = n/n0 = alpha_l*Nl/n0   （混合体積あたりの気泡核数を基準核数 n0 で無次元化）
//
//   d(nHat)/dt + div(nHat u_v) = 0                         （既定: 核数を厳密に保存）
//   d(nHat)/dt + div(nHat u_v) = nHat*mdot/(rho_l*alpha_l)  （PDN.NlConstantOnPhaseChange true:
//                                                            v_s = 0 で Nl 一定 = 元の SS と一致）
//
// 整合輸送: nHat のフラックスを，alphaEqn が実際に使った気泡（蒸気+核）体積の
// 数値フラックス Fa から作る
//
//   Fn = Fa * beta_upwind,   beta = nHat/a_b,   a_b = alpha_v + aNuc
//
// こうすると，beta（= 気泡1個あたりの体積の逆数）が一様なら輸送後も一様のままになり，
// MULES の制限・界面圧縮を含めて，輸送だけでは気泡半径が変わらない。
// beta は「旧時刻の核数 ÷ 相変化で成長した後の気泡体積」で作る。
// 陽解法なので，核の分は気相速度に対する Co <= 1 が必要。
{
    // ---------- 旧時刻の量 ----------
    const volScalarField& nHat0   = nHat.oldTime();
    const volScalarField& alpha10 = alpha1.oldTime();

    // 気泡+核の体積分率 a_b（旧時刻）
    volScalarField ab0("ab0", (1.0 - alpha10) + aNuc);

    // このステップの相変化による気泡体積の増減 S_v（alphaEqn の生成項と同じもの）
    //   alpha1 式: d(alpha1)/dt + div(F_l) = alpha1*(vDotvmc + divUj) + vDotc
    //   蒸気    : d(alpha_v)/dt + div(phij - F_l) = (1 - alpha1)*divUj - (vDotvmc*alpha1 + vDotc)
    volScalarField divUjN("divUjN", fvc::div(phi + pslipf));
    volScalarField Sv
    (
        "Sv",
        (1.0 - alpha1)*divUjN - (vDotvmcAlphal*alpha1 + vDotcAlphal)
    );

    // 成長後の気泡体積 a* = a_old + dt*S_v で beta を作る（成長・相変化 → 輸送 の順に分割）
    //   beta* が一様なら輸送後 nHat_new = beta* * a_new となり，相変化込みで厳密に整合する。
    //   旧時刻の a で beta を作ると，蒸発中のセルで「生まれたばかりの蒸気」に
    //   蒸発前の大きな beta を掛けて核を過剰に持ち出してしまう。
    volScalarField abStar
    (
        "abStar",
        max(ab0 + runTime.deltaT()*Sv, aNuc)
    );
    volScalarField beta0("beta0", nHat0/abStar);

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

    // ---------- 正値性リミッタ（各セルから出ていく核 <= そのセルの中身） ----------
    // alphaEqn の蒸気フラックスは高次補間（limitedLinear 等）と MULES で作られるので，
    // 面の蒸気量が風上セルの蒸気量より大きいことがある（界面付近）。そのまま風上の beta を
    // 掛けると，風上セルが持っている以上の核を持ち出して nHat < 0 になる。
    // 各セルの流出フラックスを，中身を超えないように一律に縮める（保存性は保たれる）。
    {
        const scalar dt = runTime.deltaTValue();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& V = mesh.V();

        scalarField outflow(mesh.nCells(), Zero);

        const scalarField& FnI = Fn.primitiveField();
        forAll(FnI, facei)
        {
            if (FnI[facei] > 0)
            {
                outflow[own[facei]] += FnI[facei];
            }
            else
            {
                outflow[nei[facei]] -= FnI[facei];
            }
        }
        forAll(Fn.boundaryField(), patchi)
        {
            const fvsPatchScalarField& Fnp = Fn.boundaryField()[patchi];
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            forAll(Fnp, i)
            {
                if (Fnp[i] > 0)
                {
                    outflow[fc[i]] += Fnp[i];
                }
            }
        }

        volScalarField lambdaN
        (
            IOobject("lambdaN", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar("one", dimless, 1.0),
            zeroGradientFvPatchScalarField::typeName
        );

        label nLim = 0;
        forAll(lambdaN, celli)
        {
            const scalar avail = Foam::max(nHat0[celli], 0.0)*V[celli]/dt;
            if (outflow[celli] > avail)
            {
                lambdaN[celli] = avail/(outflow[celli] + VSMALL);
                ++nLim;
            }
        }
        lambdaN.correctBoundaryConditions();
        reduce(nLim, sumOp<label>());

        scalarField& FnRef = Fn.primitiveFieldRef();
        forAll(FnRef, facei)
        {
            FnRef[facei] *=
                (FnRef[facei] > 0 ? lambdaN[own[facei]] : lambdaN[nei[facei]]);
        }
        forAll(Fn.boundaryField(), patchi)
        {
            fvsPatchScalarField& Fnp = Fn.boundaryFieldRef()[patchi];
            const fvPatchScalarField& lp = lambdaN.boundaryField()[patchi];
            const labelUList& fc = mesh.boundary()[patchi].faceCells();

            if (lp.coupled())
            {
                const scalarField lN(lp.patchNeighbourField());
                forAll(Fnp, i)
                {
                    Fnp[i] *= (Fnp[i] > 0 ? lambdaN[fc[i]] : lN[i]);
                }
            }
            else
            {
                forAll(Fnp, i)
                {
                    if (Fnp[i] > 0)
                    {
                        Fnp[i] *= lambdaN[fc[i]];
                    }
                }
            }
        }

        Info<< "nHat outflow limited in " << nLim << " cells" << endl;
    }

    // ---------- 更新 ----------
    if (PDNNlConstantOnPhaseChange)
    {
        // SS 拡張（v_s=0 で Nl 一定）: d(nHat)/dt + div(Fn) = s*nHat,  s = mdot/(rho_l*alpha_l)
        // alpha_l が小さいセルでは s が非常に大きいので，減少側（蒸発, s<0）は陰的に扱って
        // nHat が負にならないようにする。増加側（凝縮, s>0）は陽的。
        Pair<tmp<volScalarField>> mDot = mixture->mDotAlphal();
        volScalarField sN
        (
            "sN",
            (mDot[0]()*(1.0 - alpha1) + mDot[1]()*alpha1)       // 凝縮が正 [kg/m3/s]
           /(rho1*max(alpha1, dimensionedScalar("aMinSn", dimless, 1e-3)))
        );
        const dimensionedScalar zeroS("zeroS", sN.dimensions(), Zero);

        nHat =
        (
            nHat0
          - runTime.deltaT()*fvc::div(Fn)
          + runTime.deltaT()*max(sN, zeroS)*nHat0
        )
       /(1.0 + runTime.deltaT()*max(-sN, zeroS));
    }
    else
    {
        // 既定: 核数を厳密に保存（生成・消滅なし）
        nHat = nHat0 - runTime.deltaT()*fvc::div(Fn);
    }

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
