(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Structural checks for the genuine four-tau heavy photon tensor.
   This script does not evaluate a four-loop electron EDM integral.
   In particular, its finite four-dimensional Fierz calibration is NOT
   a license to discard D-dimensional terms in a divergent matching step. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

ctRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

ctOut = FileNameJoin[{ctRoot, "numer_out", "four_loop_sp_edm"}];

If[!DirectoryQ[ctOut],
    CreateDirectory[ctOut, CreateIntermediateDirectories -> True]
];


ctZero[x_] :=
    TrueQ[DiracSimplify[DiracOrder[Contract[Expand[x]]]] === 0];

ctN[h_] :=
    GSD[h] + M;

ctSigma[a_, h_] :=
    I / 2 (GAD[a] . GSD[h] - GSD[h] . GAD[a]);

ctP = I GA[5];

(* Wick expectation for ordered bar1 psi1 bar2 psi2 fields.
   Pairings (1,2)(3,4) and (1,4)(2,3) have relative + and -.
   Same-bilinear contractions each contain -S; the crossed spinor
   contractions therefore leave the single closed trace with its minus. *)

ctPairingSign[pairs_] :=
    Module[{edges = Sort[Sort /@ pairs], crossings},
        crossings = Count[Subsets[edges, {2}], {{a_, b_}, {c_, d_}} /;
        a < c < b < d];
        (-1) ^ crossings
            Times @@
                (
                    If[OddQ[#[[1]]],
                            -1,
                            1
                        ]& /@ edges
                )
    ];

ctWickFunctional = HoldForm[Tr[SA] Tr[P . SA] - Tr[SA . P . SA]];

ctPairingSigns = ctPairingSign /@ {{{1, 2}, {3, 4}}, {{1, 4}, {2, 3}}};

(* Spinor-index contraction, independent of a remembered trace formula. *)

ctSA = Array[sa, {4, 4}];
ctPMat = Array[pm, {4, 4}];

ctIndexDirect = Sum[ctSA[[a, a]] ctPMat[[b, c]] ctSA[[c, b]], {a, 4}, {b, 4}, {c, 4}];

ctIndexExchange = Sum[ctSA[[a, b]] ctPMat[[b, c]] ctSA[[c, a]], {a, 4}, {b, 4}, {c, 4}];

ctIndexTraceCheck = Expand[ctIndexDirect - ctIndexExchange - (Tr[ctSA] Tr[ctPMat . ctSA] -
    Tr[ctSA . ctPMat . ctSA])] === 0;

(* Exact off-shell one-photon anticommutator. Neither tau momentum
   has been put on shell. Its vector bubble integrates to -q B0/2. *)

ctOnePhotonWord = ctN[l + h] . GAD[nu] . ctN[l];

ctOnePhotonSum = DiracSimplify[ctP . ctOnePhotonWord + ctOnePhotonWord . ctP];

ctOnePhotonExpected = 4 I M (FVD[l, nu] + FVD[h, nu] / 2) GA[5] - 2 M ctSigma[nu, h] . GA[5
    ];

ctOnePhotonCliffordCheck = ctZero[ctOnePhotonSum - ctOnePhotonExpected];

ctOnePhotonScalar = FAD[{l, M}, {l + h, M}];

ctScalarBubble = Simplify[TID[ctOnePhotonScalar, l, ToPaVe -> True] / (I Pi^2)];

ctVectorBubble = DiracSimplify[TID[FVD[l, nu] ctOnePhotonScalar, l, ToPaVe -> True] / (I Pi
    ^2)];

ctVectorShiftCheck = ctZero[ctVectorBubble + FVD[h, nu] ctScalarBubble / 2];

ctDipoleBubble = -2 M ctSigma[nu, h] . GA[5] ctScalarBubble;

ctOffshellSourceD = -eOS CSP M ctScalarBubble / (8 Pi^2);

(* Two-photon charge-conjugation reverses the open coincidence word.
   Reversal is an anti-automorphism of the D-dimensional Clifford algebra.
   The affine change l'=-l-ka-kb maps it to the other photon order. *)

ctTwoWordAB = ctN[l + ka + kb] . GAD[nb] . ctN[l + ka] . GAD[na] . ctN[l];

ctTwoWordBA = ctN[l + ka + kb] . GAD[na] . ctN[l + kb] . GAD[nb] . ctN[l];

ctTwoWordReversed = ctN[-l] . GAD[na] . ctN[-l - ka] . GAD[nb] . ctN[-l - ka - kb];

ctCWordCheck = FCI[DiracGammaExpand[ctTwoWordReversed /. l -> -l - ka - kb]] === FCI[DiracGammaExpand[
    ctTwoWordBA]];

ctCJacobian = Det[-IdentityMatrix[4]];

ctCGrades = Association @ Table[n -> (-1) ^ (n (n + 1) / 2), {n, 0, 5}];

(* Keep the logarithmically divergent rotational tensor average in D.
   Dropping (4/D-1) before the pole is processed loses the rational term. *)

ctUVAB = M / D (GAD[nb] . GAD[rho] . GAD[na] . GAD[rho] + GAD[rho] . GAD[nb] . GAD[na] . GAD[
    rho] + GAD[rho] . GAD[nb] . GAD[rho] . GAD[na]);

ctUVBA = ctUVAB /. {na -> nb, nb -> na};

ctUVAverage = DiracSimplify[Contract[ctUVAB + ctUVBA]];

ctUVExpected = 2 M (4 / D - 1) MTD[na, nb];

ctUVIdentityCheck = ctZero[ctUVAverage - ctUVExpected];

ctScalarTraceUV = 4 ctUVExpected;

ctUVNoPoleCheck = Simplify[Limit[ctUVExpected /. D -> 4 - 2 eps, eps -> 0]] === 0;

ctRationalConversion = FullSimplify[(4 / (4 - 2 eps) - 1) (1 - eps / 2) Gamma[eps] - Gamma[
    1 + eps] / 2];

ctRationalFinite = Limit[(4 / (4 - 2 eps) - 1) (1 - eps / 2) Gamma[eps], eps -> 0];

(* CP-mass insertion identity is exact with an off-shell propagator.
   In a cyclic four-vector box, the anticommutator telescopes across
   anticommuting vector vertices, including the cyclic boundary. *)

ctMassInsertion = DiracSimplify[ctN[l] . ctP . ctN[l]];

ctMassExpected = I (M^2 - SPD[l]) GA[5];

ctMassIdentityCheck = ctZero[ctMassInsertion - ctMassExpected];

ctVectorAnticommutes = ctZero[GA[5] . GAD[nu] + GAD[nu] . GA[5]];

ctMassSignIdentity = ctZero[(ctN[l] /. M -> -M) + GA[5] . ctN[l] . GA[5]];

(* Independent finite 4D calibration, kept separate from regulated D algebra.
   Generic C-even two-photon matrices span scalar, pseudoscalar, axial pieces.
   The scalar/pseudoscalar part of the exchanged contraction is half of the
   direct contraction. Axial contributions vanish in this finite calibration. *)

ctGamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[0,
     {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};

ctGamma5 = I Dot @@ ctGamma;

ctC = I ctGamma[[3]] . ctGamma[[1]];
ctCinv = Inverse[ctC];

ctMatrixZero[x_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Expand[x]]);

ctH1 = sa0 IdentityMatrix[4] + pa0 I ctGamma5 + Sum[aa[j] ctGamma[[j]] . ctGamma5, {j, 4}];

ctH2 = sb0 IdentityMatrix[4] + pb0 I ctGamma5 + Sum[bb[j] ctGamma[[j]] . ctGamma5, {j, 4}];

ctDirect22 = Expand[Tr[ctH1] Tr[(I ctGamma5) . ctH2] + Tr[ctH2] Tr[(I ctGamma5) . ctH1]];

ctExchange22 = Expand[Tr[ctH1 . (I ctGamma5) . ctH2] + Tr[ctH2 . (I ctGamma5) . ctH1]];

ctCMatrixCheck = ctMatrixZero[ctC . Transpose[ctH1] . ctCinv - ctH1];

ctHalfFactorCheck = Expand[ctExchange22 - ctDirect22 / 2] === 0;

ctAxialTraceZero = FreeQ[ctExchange22, aa | bb];

(* Chiral selection checked with generic odd/even Clifford blocks.
   Massless S_A anticommutes with gamma5, so its O_SP expectation vanishes;
   S_A(-M)=-gamma5 S_A(M) gamma5 also makes it even in M. *)

ctOdd = Sum[ov[j] ctGamma[[j]] + oa[j] ctGamma[[j]] . ctGamma5, {j, 4}];

ctEven = ev IdentityMatrix[4] + ep ctGamma5 + Sum[et[j, k] I / 2 (ctGamma[[j]] . ctGamma[[k
    ]] - ctGamma[[k]] . ctGamma[[j]]), {j, 4}, {k, j + 1, 4}];

ctGenericS = ctOdd + massTag ctEven;

ctWickMatrix[x_] :=
    Expand[Tr[x] Tr[(I ctGamma5) . x] - Tr[x . (I ctGamma5) . x]];

ctChiralPolynomial = ctWickMatrix[ctGenericS];

ctChiralM0Check = Expand[Coefficient[ctChiralPolynomial, massTag, 0]] === 0;

ctChiralM1Check = Expand[Coefficient[ctChiralPolynomial, massTag, 1]] === 0;

ctChiralEvenCheck = Expand[ctChiralPolynomial - (ctChiralPolynomial /. massTag -> -massTag)
    ] === 0;

ctChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ClosedContactWickPairingSigns"
     -> TrueQ[ctPairingSigns === {1, -1}], "WickSpinorIndexToTrace" -> ctIndexTraceCheck, "OffshellOnePhotonCliffordIdentityD"
     -> ctOnePhotonCliffordCheck, "OffshellOnePhotonVectorBubbleShiftD" -> ctVectorShiftCheck,
    "TwoPhotonCReversalWordD" -> ctCWordCheck, "TwoPhotonUVRotationalAverageD" -> ctUVIdentityCheck,
     "TwoPhotonUVResidueZeroAtD4" -> ctUVNoPoleCheck, "ScalarTriangleRationalGammaIdentity" ->
    TrueQ[ctRationalConversion === 0], "ScalarTriangleFiniteRationalOneHalf" -> TrueQ[ctRationalFinite
     === 1/2], "OffshellCPMassInsertionD" -> ctMassIdentityCheck, "VectorVertexChiralAnticommutatorD"
     -> ctVectorAnticommutes, "MassSignPropagatorIdentityD" -> ctMassSignIdentity, "Finite4DTwoPhotonCevenCalibration"
     -> ctCMatrixCheck, "Finite4DTwoPhotonExchangeHalfDirect" -> ctHalfFactorCheck, "Finite4DTwoPhotonAxialTraceZero"
     -> ctAxialTraceZero, "Finite4DChiralMasslessFunctionalZero" -> ctChiralM0Check, "Finite4DChiralLinearMassFunctionalZero"
     -> ctChiralM1Check, "Finite4DChiralEvenMassFunctional" -> ctChiralEvenCheck|>;

ctResults = <|"Functional" -> ctWickFunctional, "OnePhotonUnintegratedIdentity" -> ctOnePhotonExpected,
     "OnePhotonBubble" -> ctScalarBubble, "OnePhotonVectorBubble" -> ctVectorBubble, "OnePhotonIntegratedMatrix"
     -> ctDipoleBubble, "IncomingPhotonSourceDipole" -> ctOffshellSourceD, "TwoPhotonWords" ->
    {ctTwoWordAB, ctTwoWordBA}, "CReversalChangeOfVariable" -> HoldForm[lPrime == -l - ka - kb],
     "CliffordGradeCParity" -> ctCGrades, "ScalarTriangleUVNumeratorD" -> ctScalarTraceUV, "ScalarTriangleRationalLimit"
     -> ctRationalFinite, "Finite4DDirect22" -> ctDirect22, "Finite4DExchange22" -> ctExchange22,
     "ChiralMassExpansionCalibration" -> ctChiralPolynomial, "Checks" -> ctChecks|>;

(* Exports: computed records *)

Put[ctResults, FileNameJoin[{ctOut, "contractions.wl"}]];

Export[FileNameJoin[{ctOut, "contractions_checks.json"}], <|"WolframVersion" -> $Version, "FeynCalcVersion"
     -> $FeynCalcVersion, "FeynHelpersVersion" -> $FeynHelpersVersion, "Scope" -> "Contact Wick, exact off-shell 1+3 subloop, symbolic-D UV rational term, and independent finite-4D structural calibrations. No four-loop integral evaluated.",
     "Scheme" -> "OS real tau mass; existing current and EDM normalization; gamma5 used on open lines for D identities, finite 4D matrices for Fierz calibration.",
     "InputNormalization" -> "C_SP (bar tau tau)(bar tau i gamma5 tau), no 1/2; QED +i e_OS gamma^mu; incoming-photon dipole +i dR sigma^(mu nu) h_nu gamma5",
     "OffshellSourceDipole" -> ToString[ctOffshellSourceD, InputForm], "WickFunctional" -> "Tr(S_A) Tr(i gamma5 S_A) - Tr(S_A i gamma5 S_A)",
     "CParityByGrade" -> ToString[ctCGrades, InputForm], "Finite4DDirect22" -> ToString[ctDirect22,
     InputForm], "Finite4DExchange22" -> ToString[ctExchange22, InputForm], "RegulatedMatchingCaveat"
     -> "2+2 half-factor is calibrated in finite 4D subloops. D-dimensional rank-three evanescent terms and the scalar rational term must be retained through any UV/IR pole before applying it to complete matching. No complete four-loop finite coefficient claimed.",
     "Checks" -> ctChecks, "AllPassed" -> And @@ Values[ctChecks]|>, "RawJSON"];

Print["Contact structural checks: ", ctChecks];

If[!And @@ Values[ctChecks],
    Exit[1]
];
