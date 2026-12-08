{
    // --- 設定 ---------------------------------------------------------
    const scalar tolNewton     = 1e-6;   // ニュートン法の相対残差の許容値
    const label  maxIterNewton = 50;     // 反復上限
    const scalar ReSwitch      = 1000;   // C_D を切り替える Re_b
    const scalar CDhigh        = 0.44;   // Re_b > ReSwitch での C_D
    // -----------------------------------------------------------------

    // ゼロ割り防止用の下限クリップ（内部・境界ともに確実に 1e-8 以上にする）
    limitedAlpha1 = min(max(alpha1, scalar(1e-8)), scalar(1));

    tmp<volScalarField> tRb = mixture->rRb(limitedAlpha1);
    // 境界パッチ等で rRb が 0 になり 1/rRb が inf になるのを防ぐ
    // 上限半径 RbMax (PDN.RbMax, 既定 1 m = 従来の rRb >= 1 1/m と同じ)
    rRb = max(tRb(), dimensionedScalar("rRbMin", dimless/dimLength, 1.0/PDNRbMax));

    // optional (PDN.slipNucRadius): スリップ用の気泡半径を alphaNuc を使わずに
    //   Rb = (3 alpha_v/(4 pi Nl alpha_l))^(1/3) とし，下限を核半径 dNuc/2 にする。
    // 液中（alpha_v -> 0）では Rb = dNuc/2 に固定され，Nl が減っても膨らまない。
    // SS の相変化側の rRb は変更しない。
    if (PDNslipNucRadius)
    {
        const dimensionedScalar rRbNuc("rRbNuc", dimless/dimLength, 2.0/dNuc.value());
        volScalarField alphaV
        (
            max(1.0 - limitedAlpha1, dimensionedScalar("aVmin", dimless, SMALL))
        );
        rRb = min
        (
            rRbNuc,
            pow((4.0*constant::mathematical::pi/3.0)*Nl*limitedAlpha1/alphaV, 1.0/3.0)
        );
        rRb = max(rRb, dimensionedScalar("rRbMin", dimless/dimLength, 1.0/PDNRbMax));
    }

    const dimensionedScalar& nu = mixture->nuw();

    // 面直交勾配 snGrad(p_rgh) から再構成した圧力勾配（チェッカーボード振動を含まない）
    surfaceScalarField snGradp("snGradp", fvc::snGrad(p_rgh));
    volVectorField gradp("gradp", fvc::reconstruct(snGradp * mesh.magSf()));
    volScalarField magGradp("magGradp", mag(gradp));

    const dimensionedScalar sm("sm", dimVelocity, SMALL);
    const dimensionedScalar zeroV("zeroV", dimVelocity, 0.0);

    // (1) 低 Re 側: C_D = 24(1+0.15Re^0.687)/Re
    volScalarField S0
    (
        "S0",
        (2.0/9.0)*sqrt(limitedAlpha1)*magGradp/(sqr(rRb)*rho1*nu)
    );
    volScalarField a("a", 2.0/(rRb*nu));      // Re_b = a*s

    // (2) 高 Re 側: C_D = 0.44 の閉じた式
    volScalarField sN
    (
        "sN",
        sqrt
        (
            (8.0/(3.0*CDhigh))*sqrt(limitedAlpha1)*magGradp/(rRb*rho1)
        )
    );

    const volScalarField hi("hi", pos(a*sN - scalar(ReSwitch)));

    volScalarField s("s", S0);
    label  nIter  = 0;
    scalar maxRel = 0;

    for (; nIter < maxIterNewton; nIter++)
    {
        const volScalarField pw
        (
            "pw",
            pow(max(a*s, scalar(1e-12)), 0.687)
        );
        const volScalarField res("res", s*(1.0 + 0.15*pw) - S0);

        maxRel = gMax(((1.0 - hi)*mag(res)/(S0 + sm))().primitiveField());

        if (maxRel < tolNewton) break;

        s -= res/(1.0 + 0.15*1.687*pw);
        s = max(s, zeroV);
    }

    // 高 Re 側のセルを閉じた式の解で置き換える
    s = hi*sN + (1.0 - hi)*s;

    // optional upper bound of the slip speed (PDN.VsMax); limiting s also limits Ks/Ksf,
    // so the slip flux in pEqn.H stays consistent
    if (PDNVsMax > 0)
    {
        const label nLim = returnReduce
        (
            label(std::count_if
            (
                s.primitiveField().cbegin(), s.primitiveField().cend(),
                [&](const scalar v){ return v > PDNVsMax; }
            )),
            sumOp<label>()
        );
        s = min(s, dimensionedScalar("VsMax", dimVelocity, PDNVsMax));
        Info<< "|Vs| limited to " << PDNVsMax << " m/s in " << nLim << " cells" << endl;
    }

    // 【超重要】ここで型宣言をせず、createFields.H のグローバルな Ks と Ksf に代入する！
    Ks = s/(magGradp + dimensionedScalar("g", gradp.dimensions(), SMALL));
    Ksf = fvc::interpolate(Ks);

    // 面フラックス phiVs は面直交勾配 snGradp から直接計算する
    phiVs = -Ksf * snGradp * mesh.magSf();

    forAll(phiVs.boundaryField(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            phiVs.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    // セル中心 Vs を phiVs から再構成
    Vs = fvc::reconstruct(phiVs);
    Vs.correctBoundaryConditions();

    pcoeff = ((rho1 - rho2)/rho)*Vs;
    Reb = (2.0/rRb)*mag(Vs)/nu;

    Info<< "Vs Newton: " << nIter << " iterations, max rel. residual = "
        << maxRel << "  (C_D=" << CDhigh << " cells: "
        << 100.0*fvc::domainIntegrate(hi).value()/gSum(mesh.V().field())
        << " %)" << nl
        << "max|gradp| = " << gMax(magGradp.primitiveField())
        << "  max(S0) = " << gMax(S0.primitiveField())
        << "  max(Ks) = " << gMax(Ks.primitiveField()) << nl
        << "Re_b min = " << min(Reb).value() << "  max = " << max(Reb).value()
        << "  max|Vs| = " << gMax(mag(Vs.primitiveField())) << " [m/s]" << endl;
}
