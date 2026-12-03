{
    volScalarField rAU("rAU", 1.0/UEqn.A());
    surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU));
    volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));
    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(HbyA)
      + fvc::interpolate(rho*rAU)*fvc::ddtCorr(U, phi)
    );
    adjustPhi(phiHbyA, U, p_rgh);

    // 1. 面上の Ksf を直接使って Dslipf を構築（セル中心への2重補間ボケを排除）
    surfaceScalarField cSlipf
    (
        "cSlipf",
        fvc::interpolate(limitedAlpha1*(1.0 - limitedAlpha1)*((rho1 - rho2)/rho))
    );
    surfaceScalarField Dslipf("Dslipf", cSlipf * Ksf);

    // 非結合境界（壁面・流入出など）ではスリップ流束が 0 になるよう Dslipf = 0 に固定
    forAll(Dslipf.boundaryField(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            Dslipf.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    Info<< "max(Dslipf/rAUf) = " << gMax((Dslipf/rAUf)().primitiveField()) << endl;

    surfaceScalarField phig
    (
        (
            interface.surfaceTensionForce()
          - ghf*fvc::snGrad(rho)
        )*rAUf*mesh.magSf()
    );

    phiHbyA += phig;

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(p_rgh, U, phiHbyA, rAUf);

    Pair<tmp<volScalarField>> vDotP = mixture->vDotP();
    vDotcP = vDotP[0]();
    vDotvP = vDotP[1]();

    while (pimple.correctNonOrthogonal())
    {
        volScalarField phaseChangeCoeff("phaseChangeCoeff", vDotvP - vDotcP);
        volScalarField phaseChangeSource("phaseChangeSource", phaseChangeCoeff * p_rgh);
        Info<< "PhaseChange Source (Coeff * p_rgh) min: " 
            << min(phaseChangeSource).value() << " , max: " 
            << max(phaseChangeSource).value() << nl << endl;

        // 1. 通常の圧力ポアソン行列（phi に対応する部分）
        fvScalarMatrix p_rghEqn
        (
            fvc::div(phiHbyA) - fvm::laplacian(rAUf, p_rgh)
          - (vDotvP - vDotcP)*(mixture->pSat() - rho*gh)
          + fvm::Sp(vDotvP - vDotcP, p_rgh)
        );

        // 2. スリップ項の陰的ラプラシアン行列（pslipf = -Dslipf * snGrad(p_rgh) * magSf）
        fvScalarMatrix pSlipEqn
        (
          - fvm::laplacian(Dslipf, p_rgh)
        );

        p_rghEqn.setReference(pRefCell, pRefValue);

        // 3. 両者を足し合わせた陰的行列 (rAUf + Dslipf) で p_rgh を解く
        solve
        (
            p_rghEqn + pSlipEqn,
            mesh.solver(p_rgh.select(pimple.finalInnerIter()))
        );

        if (pimple.finalNonOrthogonalIter())
        {
            // 本来の速度フラックス補正分
            phi = phiHbyA + p_rghEqn.flux();

            // 陰的に解かれたスリップフラックス (-Dslipf * snGrad(p_rgh) * magSf)
            pslipf = pSlipEqn.flux();
            pslipdiv = fvc::div(pslipf);

            // 【重要】新しい圧力場 p_rgh に合わせて phiVs と Vs も同期させる
            // これにより次ステップの alphaEqn での pslipf と phiVs の不整合が完全に消える
            phiVs = -Ksf * fvc::snGrad(p_rgh) * mesh.magSf();
            forAll(phiVs.boundaryField(), patchi)
            {
                if (!mesh.boundary()[patchi].coupled())
                {
                    phiVs.boundaryFieldRef()[patchi] = 0.0;
                }
            }
            Vs = fvc::reconstruct(phiVs);
            Vs.correctBoundaryConditions();
            pcoeff = ((rho1 - rho2)/rho)*Vs;

            Info<< "pslipdiv (implicit) min: " 
                << min(pslipdiv).value() << " , max: "
                << max(pslipdiv).value() << nl << endl;

            // 質量平均速度 U の再構成には本来の圧力勾配フラックスのみを使う
            U = HbyA + rAU*fvc::reconstruct((phig + p_rghEqn.flux())/rAUf);
            U.correctBoundaryConditions();
            fvOptions.correct(U);
        }
    }

    p == p_rgh + rho*gh;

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
}
