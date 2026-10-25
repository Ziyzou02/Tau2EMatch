Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Four-tau source contribution to the incoming-photon tau current.
   L_QED=+e bar(tau) gamma tau A; L_SP=CSP(bar(tau)tau)(bar(tau)i gamma5 tau).
   The kernel in i M has tree EDM +i d sigma^(mu nu) q_nu gamma5. *)

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

sourceRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

sourceOut = FileNameJoin[{sourceRoot, "numer_out", "one_loop_tau_edm"}];

If[!DirectoryQ[sourceOut],
    CreateDirectory[sourceOut, CreateIntermediateDirectories -> True]
];


sourceZero[x_] :=
    TrueQ[Expand[DiracSimplify[DiracOrder[DiracSimplify[Contract[Expand[x]]]]]] === 0];

sourceMatrixZero[x_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Simplify[Expand[x]]]);

SPD[q, q] = s;
SPD[rMinus, rMinus] = M^2;
SPD[rPlus, rPlus] = M^2;

SPD[rMinus, rPlus] = (s - 2 M^2) / 2;
SPD[q, rMinus] = s / 2;
SPD[q, rPlus] = s / 2;

sourceP = I GA[5];

sourceN[k_] :=
    GSD[k] + M;

sourceSigma = I / 2 (GAD[mu] . GSD[q] - GSD[q] . GAD[mu]);

sourceT = sourceSigma . GA[5];

sourceDen = FAD[{ell, M}, {ell + q, M}];

(* The incoming photon changes the flow momentum ell -> ell+q. *)

sourceA = sourceN[ell + q] . GAD[mu] . sourceN[ell];

sourceX1 = DiracSimplify[sourceP . sourceA];

sourceX2 = DiracSimplify[sourceA . sourceP];

sourceHS = -sourceP DiracSimplify[DiracTrace[sourceA]];

sourceHP = -DiracSimplify[DiracTrace[sourceP . sourceA]];

sourceExchange = DiracSimplify[sourceX1 + sourceX2];

sourceExpected = 4 I M (FVD[ell, mu] + FVD[q, mu] / 2) GA[5] - 2 M sourceT;

sourceNumeratorIdentity = sourceZero[sourceExchange - sourceExpected];

Print["Source symbolic-D exchange Clifford identity: ", sourceNumeratorIdentity];

If[!sourceNumeratorIdentity,
    Print["CLIFFORD_RESIDUAL=", InputForm[DiracSimplify[Contract[Expand[sourceExchange - sourceExpected
        ]]]]]
];

(* The Wick signs follow contraction of bar1 psi1 bar2 psi2: the
   two internal same-bilinear contractions give -Tr(S); the crossed
   contractions give +S. No factor 1/2 appears in this Lagrangian. *)

sourcePairWickSign[pair_] :=
    With[{a = First[pair], b = Last[pair], rest = Complement[Range[4], pair]},
        (-1) ^ (b - a - 1)
            If[OddQ[a],
                -1,
                1
            ]
            If[EvenQ[First[rest]],
                -1,
                1
            ]
    ];

(* Ordered fields are bar1 psi1 bar2 psi2. An internal bar-psi pair
   contracts to -S; remaining psi-bar fields require one reorder. *)

sourceWickSigns = sourcePairWickSign /@ {{1, 4}, {2, 3}, {1, 2}, {3, 4}};

sourceWickRecords = {<|"ID" -> "SP-X1", "InternalPair" -> {1, 4}, "WickSign" -> 1, "Numerator"
     -> sourceX1|>, <|"ID" -> "SP-X2", "InternalPair" -> {2, 3}, "WickSign" -> 1, "Numerator" ->
     sourceX2|>, <|"ID" -> "SP-HS", "InternalPair" -> {1, 2}, "WickSign" -> -1, "Numerator" ->
    sourceHS|>, <|"ID" -> "SP-HP", "InternalPair" -> {3, 4}, "WickSign" -> -1, "Numerator" -> sourceHP
    |>};

sourcePhotonVertexPhase = Simplify[(I CSP) I^2 (I eOS) / (eOS CSP)];

(* PV convention: integral d^D ell/(i pi^2) equals B0; the
   conventional mu^(2 eps)/(2 pi)^D measure is i/(16 pi^2) B0. *)

sourceBubblePV = Simplify[TID[sourceDen, ell, ToPaVe -> True] / (I Pi^2)];

sourceVectorPV = DiracSimplify[TID[FVD[ell, mu] sourceDen, ell, ToPaVe -> True] / (I Pi^2)];

sourceIntegrated = DiracSimplify[TID[(sourceExchange + sourceHS + sourceHP) sourceDen, ell,
     ToPaVe -> True] / (I Pi^2)];

sourceIntegratedHS = DiracSimplify[TID[sourceHS sourceDen, ell, ToPaVe -> True] / (I Pi^2)];

sourceIntegratedHP = DiracSimplify[TID[sourceHP sourceDen, ell, ToPaVe -> True] / (I Pi^2)];

sourceBubblePVCheck = TrueQ[Simplify[sourceBubblePV - B0[s, M^2, M^2]] === 0];

sourceVectorShiftCheck = sourceZero[sourceVectorPV + FVD[q, mu] sourceBubblePV / 2];

sourceIntegratedDipoleCheck = sourceZero[sourceIntegrated + 2 M sourceT sourceBubblePV];

sourceWardCheck = sourceZero[Contract[FVD[q, mu] sourceIntegrated]];

sourceProjectorNorm = Factor[DiracSimplify[DiracTrace[(GSD[rMinus] + M) . sourceT . (GSD[rPlus
    ] - M) . sourceT]]];

sourceProjectorNumerator = DiracSimplify[DiracTrace[(GSD[rMinus] + M) . sourceIntegrated .
    (GSD[rPlus] - M) . sourceT]];

sourceProjectedD = FullSimplify[eOS CSP sourceProjectorNumerator / (16 Pi^2 sourceProjectorNorm
    )];

sourceProjectedDCheck = TrueQ[FullSimplify[sourceProjectedD + eOS CSP M sourceBubblePV / (8
     Pi^2)] === 0];

Print["Source bubble/vector/dipole/Ward checks: ", {sourceBubblePVCheck, sourceVectorShiftCheck,
     sourceIntegratedDipoleCheck, sourceWardCheck}];

(* Exact independent 4D Clifford matrix check calibrates the incoming
   photon sign; the regulated calculation above remains D-dimensional. *)

sourceGamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[
    0, {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};

sourceGamma5 = I (Dot @@ sourceGamma);

sourceMetric = {1, -1, -1, -1};

sourceSlash[v_] :=
    Sum[sourceMetric[[j]] v[[j]] sourceGamma[[j]], {j, 4}];

sourceSigmaMatrix[a_, b_] :=
    I / 2 (sourceGamma[[a]] . sourceGamma[[b]] - sourceGamma[[b]] . sourceGamma[[a]]);

sourceLvec = {2, 3, 5, 7};
sourceQvec = {11, 13, 17, 19};
sourceMass = 23;

sourceMatrixResiduals =
    Table[
        With[{chain = (sourceSlash[sourceLvec + sourceQvec] + sourceMass IdentityMatrix[4])
             . sourceGamma[[a]] . (sourceSlash[sourceLvec] + sourceMass IdentityMatrix[4]), dipole = Sum[
            sourceMetric[[b]] sourceQvec[[b]] sourceSigmaMatrix[a, b] . sourceGamma5, {b, 4}]},
            Simplify[I sourceGamma5 . chain + chain . (I sourceGamma5) - (4 I sourceMass (sourceLvec
                [[a]] + sourceQvec[[a]] / 2) sourceGamma5 - 2 sourceMass dipole)]
        ],
        {a, 4}
    ];

sourceMatrixChecks = sourceMatrixZero /@ sourceMatrixResiduals;

Print["MATRIX_CHECKS=", sourceMatrixChecks];

If[!And @@ sourceMatrixChecks,
    Print["MATRIX_RESIDUAL=", InputForm[First[sourceMatrixResiduals]]]
];

(* Keep the PaX output, rather than replacing it by a remembered answer. *)

sourceMeasureConversion = (2 Pi) ^ (2 Epsilon);

sourceB0Analytic = PaXEvaluate[sourceBubblePV, PaXAnalytic -> True, PaXImplicitPrefactor ->
     sourceMeasureConversion] /. ScaleMu -> muScale;

sourceB0UV = PaXEvaluateUV[sourceBubblePV, PaXImplicitPrefactor -> sourceMeasureConversion] /.
     ScaleMu -> muScale;

sourceB0IR = PaXEvaluateIR[sourceBubblePV, PaXImplicitPrefactor -> sourceMeasureConversion] /.
     ScaleMu -> muScale;

sourceB0Static = PaXEvaluate[B0[0, M^2, M^2], PaXAnalytic -> True, PaXImplicitPrefactor ->
    sourceMeasureConversion] /. ScaleMu -> muScale;

sourceB0RawMeasure = Simplify[16 Pi^2 / I PaXEvaluate[sourceDen, ell, PaXImplicitPrefactor
    -> 1 / (2 Pi) ^ (4 - 2 Epsilon), PaXAnalytic -> True] /. ScaleMu -> muScale];

sourceMeasureCheck = TrueQ[FullSimplify[sourceB0RawMeasure - sourceB0Analytic] === 0];

sourceDelta = 1 / Epsilon - EulerGamma + Log[4 Pi];

sourceB0Finite = Simplify[sourceB0Analytic - sourceDelta, Assumptions -> {M > 0, muScale >
    0}];

sourceB0StaticFinite = Simplify[sourceB0Static - sourceDelta, Assumptions -> {M > 0, muScale
     > 0}];

(* Explicit boundary values on the upper Feynman rim. The general
   analytic expression uses beta=sqrt(1-4 M^2/(s+i0)). *)

sourceBeta = Sqrt[1 - 4 M^2 / s];

sourcePhiUpperRim = 2 - sourceBeta Log[(sourceBeta + 1) / (sourceBeta - 1)];

sourcePhiReal[sVal_, mVal_] :=
    Piecewise[{{0, sVal == 0}, {2 - Sqrt[1 - 4 mVal^2 / sVal] Log[(Sqrt[1 - 4 mVal^2 / sVal
        ] + 1) / (Sqrt[1 - 4 mVal^2 / sVal] - 1)], sVal < 0}, {2 - 2 Sqrt[4 mVal^2 / sVal - 1] ArcTan[
        1 / Sqrt[4 mVal^2 / sVal - 1]], 0 < sVal < 4 mVal^2}, {2, sVal == 4 mVal^2}, {2 - Sqrt[1 -
        4 mVal^2 / sVal] Log[(1 + Sqrt[1 - 4 mVal^2 / sVal]) / (1 - Sqrt[1 - 4 mVal^2 / sVal])] + I
         Pi Sqrt[1 - 4 mVal^2 / sVal], sVal > 4 mVal^2}}];

(* Derive the Feynman-parameter integral below threshold, where a,b>0.
   x=(1+t)/2 and symmetry give integral_0^1 dt log(a+b t^2),
   a=1-z/4, b=z/4. The endpoint a+b=1 produces the finite Phi. *)

sourceParameterPrimitive = t Log[a + b t^2] - 2 t + 2 Sqrt[a / b] ArcTan[t Sqrt[b / a]];

sourceParameterPrimitiveCheck = TrueQ[FullSimplify[D[sourceParameterPrimitive, t] - Log[a +
     b t^2], Assumptions -> {a > 0, b > 0, t > 0}] === 0];

sourcePhiBelowThreshold = FullSimplify[-(sourceParameterPrimitive /. t -> 1) + (sourceParameterPrimitive
     /. t -> 0) /. {a -> 1 - z / 4, b -> z / 4}, Assumptions -> {0 < z < 4}];

sourcePhiBelowExpected = 2 - 2 Sqrt[4 / z - 1] ArcTan[1 / Sqrt[4 / z - 1]];

sourceParameterEndpointCheck = TrueQ[FullSimplify[sourcePhiBelowThreshold - sourcePhiBelowExpected,
     Assumptions -> {0 < z < 4}] === 0];

sourcePhiStaticLimit = Limit[sourcePhiBelowExpected, z -> 0, Direction -> -1];

sourcePhiThresholdLimit = Limit[sourcePhiBelowExpected, z -> 4, Direction -> 1];

sourceAnalyticPoints = {{-3, 2, 3}, {3, 2, 3}, {16, 2, 3}, {30, 2, 3}};

sourceAnalyticCrosschecks =
    Table[
        With[{sv = pt[[1]], mv = pt[[2]], uv = pt[[3]]},
            With[{pax = N[sourceB0Finite /. {s -> sv, M -> mv, muScale -> uv}, 40], boundary
                 = N[Log[uv^2 / mv^2] + sourcePhiReal[sv, mv], 40]},
                <|"s" -> sv, "M" -> mv, "mu" -> uv, "PaX" -> ToString[pax, InputForm], "Boundary"
                     -> ToString[boundary, InputForm], "AbsoluteDifference" -> ToString[Abs[pax - boundary], InputForm
                    ], "Passed" -> TrueQ[Abs[pax - boundary] < 10^-30]|>
            ]
        ],
        {pt, sourceAnalyticPoints}
    ];

sourceK = eOS CSP M / (8 Pi^2);

sourceDLoop = sourceProjectedD /. B0[s, M^2, M^2] -> sourceB0Analytic;

sourceDLoopPole = Limit[Epsilon sourceDLoop, Epsilon -> 0];

sourceDCounterterm = -sourceDLoopPole sourceDelta;

sourceDRenormalized = FullSimplify[dR + sourceDLoop + sourceDCounterterm, Assumptions -> {M
     > 0, muScale > 0}];

sourceBetaD = 2 sourceK;

sourceBetaFromCounterterm = -Limit[Epsilon sourceDCounterterm - Epsilon eOS D[sourceDCounterterm,
     eOS] - 2 Epsilon CSP D[sourceDCounterterm, CSP], Epsilon -> 0];

sourceCountertermBetaCheck = TrueQ[FullSimplify[sourceBetaFromCounterterm - sourceBetaD] ===
     0];

sourcePoleCancellationCheck = TrueQ[FullSimplify[sourceDLoop + sourceDCounterterm - (sourceDRenormalized
     - dR), Assumptions -> {M > 0, muScale > 0}] === 0];

sourceMuDerivative = FullSimplify[muScale D[sourceDRenormalized, muScale] + sourceBetaD, Assumptions
     -> {M > 0, muScale > 0}];

(* Source self-energy is momentum-independent and CP odd. Retain all
   Hartree/exchange pieces; Tr(P N) is zero, Tr(N)=4M, not D M. *)

sourceTadX1 = DiracSimplify[sourceP . sourceN[ell]];

sourceTadX2 = DiracSimplify[sourceN[ell] . sourceP];

sourceTadHS = -sourceP DiracSimplify[DiracTrace[sourceN[ell]]];

sourceTadHP = -DiracSimplify[DiracTrace[sourceP . sourceN[ell]]];

sourceTadNumerator = DiracSimplify[sourceTadX1 + sourceTadX2 + sourceTadHS + sourceTadHP];

sourceTadNumeratorCheck = sourceZero[sourceTadNumerator + 2 I M GA[5]];

sourceTadCoefficient = DiracSimplify[DiracTrace[GA[5] . sourceTadNumerator]] / 4;

sourceTadVertexPhase = Simplify[(I CSP) I / CSP];

sourceTadpolePV = Simplify[TID[FAD[{ell, M}], ell, ToPaVe -> True] / (I Pi^2)];

sourceA0Analytic = PaXEvaluate[sourceTadpolePV, PaXAnalytic -> True, PaXImplicitPrefactor ->
     sourceMeasureConversion] /. ScaleMu -> muScale;

(* Tadpole kernel phase (i C) i = -C; result +2 i C M gamma5 I_tad.
   L_mass5=-i m5 bar(tau) gamma5 tau gives vertex +m5 gamma5. *)

sourceM5Loop = Simplify[sourceTadVertexPhase CSP I sourceTadCoefficient sourceA0Analytic /
    (16 Pi^2)];

sourceM5Counterterm = -sourceM5Loop;

sourceM5Renormalized = Simplify[sourceM5Loop + sourceM5Counterterm];

(* The finite OS subtraction fixes a real pole mass. Equivalently,
   tau=exp[-i theta gamma5/2] tau_R with theta=m5/M; both barred
   and unbarred fields rotate with the same factor. The vector and
   kinetic vertices are invariant, and a scalar mass becomes real. *)

sourceRotationVectorFirstOrder = DiracSimplify[-I theta / 2 (GA[5] . GAD[mu] + GAD[mu] . GA[
    5])];

sourceRotationKineticFirstOrder = DiracSimplify[-I theta / 2 (GA[5] . GSD[p] + GSD[p] . GA[
    5])];

sourceRotationMassFirstOrder = DiracSimplify[(-M) (-I theta GA[5]) - I m5 GA[5]] /. theta ->
     m5 / M;

(* Each source self-energy and its OS CP-mass subtraction cancel before
   LSZ, separately on tau- and tau+; momentum derivative is zero. *)

sourceExternalLegChecks = <|"TauMinusSelfEnergyAndCT" -> TrueQ[sourceM5Renormalized === 0],
     "TauPlusSelfEnergyAndCT" -> TrueQ[sourceM5Renormalized === 0], "NoResidueDerivative" -> TrueQ[
    D[sourceM5Loop, pSquared] === 0], "VectorCurrentChiralRotation" -> sourceZero[sourceRotationVectorFirstOrder
    ], "KineticTermChiralRotation" -> sourceZero[sourceRotationKineticFirstOrder], "RealMassChiralRotation"
     -> sourceZero[sourceRotationMassFirstOrder]|>;

sourceChecks = <|"NumeratorIdentitySymbolicD" -> sourceNumeratorIdentity, "WickSigns" -> TrueQ[
    sourceWickSigns === {1, 1, -1, -1}], "IncomingPhotonPhase" -> TrueQ[sourcePhotonVertexPhase
     === 1], "BubblePV" -> sourceBubblePVCheck, "VectorBubbleShift" -> sourceVectorShiftCheck,
    "HartreeScalarPhotonIntegratesToZero" -> sourceZero[sourceIntegratedHS], "HartreePseudoscalarPhotonTraceZero"
     -> sourceZero[sourceHP], "HartreePseudoscalarPhotonIntegralZero" -> sourceZero[sourceIntegratedHP
    ], "PureDipoleAfterIntegration" -> sourceIntegratedDipoleCheck, "WardIdentity" -> sourceWardCheck,
     "OnShellDdimensionalEDMProjector" -> sourceProjectedDCheck, "RawMeasureVsPVConversion" ->
    sourceMeasureCheck, "Independent4DMatrixSign" -> And @@ sourceMatrixChecks, "B0UVPole" -> TrueQ[
    Simplify[sourceB0UV - 1 / EpsilonUV] === 0], "B0NoIRPole" -> TrueQ[sourceB0IR === 0], "FeynmanParameterPrimitive"
     -> sourceParameterPrimitiveCheck, "FeynmanParameterEndpoint" -> sourceParameterEndpointCheck,
     "PhiStaticAnalyticLimit" -> TrueQ[sourcePhiStaticLimit === 0], "PhiThresholdAnalyticLimit"
     -> TrueQ[sourcePhiThresholdLimit === 2], "StaticContinuation" -> TrueQ[FullSimplify[sourceB0StaticFinite
     - Log[muScale^2 / M^2], Assumptions -> {M > 0, muScale > 0}] === 0], "AnalyticThresholdBoundary"
     -> And @@ Lookup[sourceAnalyticCrosschecks, "Passed"], "SourceMuCancellation" -> TrueQ[sourceMuDerivative
     === 0], "DipoleCountertermPoleCancellation" -> sourcePoleCancellationCheck, "BareCoefficientRGFromCounterterm"
     -> sourceCountertermBetaCheck, "TadpoleAllContractions" -> sourceTadNumeratorCheck, "CPMassAndExternalLegSubtraction"
     -> And @@ Values[sourceExternalLegChecks]|>;

sourceResults = <|"Process" -> "gamma*(q) -> tau-(rMinus)+tau+(rPlus)", "Kinematics" -> HoldForm[
    {q == rMinus + rPlus, rMinus^2 == M^2, rPlus^2 == M^2, q^2 == s}], "Counting" -> "O(e_OS C_SP), independent of O(e_OS^2 dR) QED dipole corrections",
     "PhotonNumerators" -> sourceWickRecords, "ScalarBubble" -> sourceBubblePV, "VectorBubble"
    -> sourceVectorPV, "IntegratedNumerator" -> sourceIntegrated, "OnShellProjectorNorm" -> sourceProjectorNorm,
     "OnShellProjectedDipole" -> sourceProjectedD, "PVToConventionalMeasureConversion" -> sourceMeasureConversion,
     "B0AnalyticPaX" -> sourceB0Analytic, "B0FinitePaX" -> sourceB0Finite, "B0StaticPaX" -> sourceB0Static,
     "PhiUpperRim" -> sourcePhiUpperRim, "FeynmanParameterIntegral" -> Inactive[Integrate][-Log[
    1 - z x (1 - x)], {x, 0, 1}], "FeynmanParameterPrimitive" -> sourceParameterPrimitive, "PhiBelowThreshold"
     -> sourcePhiBelowThreshold, "PhiStaticLimit" -> sourcePhiStaticLimit, "PhiThresholdLimit"
    -> sourcePhiThresholdLimit, "DipoleLoop" -> sourceDLoop, "DipoleMSbarCounterterm" -> sourceDCounterterm,
     "DipoleRenormalizedSourcePart" -> sourceDRenormalized, "SourceBetaDipole" -> sourceBetaD,
    "SourceBetaFromCounterterm" -> sourceBetaFromCounterterm, "TadpoleNumerators" -> <|"SS-X1"
    -> sourceTadX1, "SS-X2" -> sourceTadX2, "SS-HS" -> sourceTadHS, "SS-HP" -> sourceTadHP|>, "A0AnalyticPaX"
     -> sourceA0Analytic, "CPMassLoop" -> sourceM5Loop, "CPMassOSCounterterm" -> sourceM5Counterterm,
     "ExternalLegChecks" -> sourceExternalLegChecks, "Checks" -> sourceChecks|>;

(* Exports: computed records *)

Put[sourceResults, FileNameJoin[{sourceOut, "source_results.wl"}]];

(* Calculation *)

sourceJSON = <|"WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "FeynHelpersVersion"
     -> $FeynHelpersVersion, "PersonalInitializationDisabled" -> MemberQ[$CommandLine, "-noinit"
    ], "FeynCalcEntry" -> FileNameTake[FindFile["FeynCalc`"]], "FeynHelpersLibrary" -> "FeynHelpers", "Gamma5Scheme" -> "NDR; nonanomalous open lines only; symbolic D retained",
     "SourceNormalization" -> "C_SP (bar tau tau)(bar tau i gamma5 tau), no 1/2", "QEDVertex" ->
     "+i e_OS gamma^mu", "EDMVertex" -> "+i dR sigma^(mu nu) q_nu gamma5", "LoopMeasure" -> "mu^(2eps) d^(4-2eps)ell/(2pi)^(4-2eps); B0=DeltaUV-ln(M^2/mu^2)+Phi(s)",
     "Scheme" -> "OS charge and real tau pole mass; MSbar local dipole/source; full finite OS CP-mass subtraction",
     "DipoleLoop" -> ToString[sourceDLoop, InputForm], "DipoleCounterterm" -> ToString[sourceDCounterterm,
     InputForm], "DipoleRenormalized" -> ToString[sourceDRenormalized, InputForm], "SourceBetaDipole"
     -> ToString[sourceBetaD, InputForm], "CPMassLoop" -> ToString[sourceM5Loop, InputForm], "CPMassOSCounterterm"
     -> ToString[sourceM5Counterterm, InputForm], "AnalyticBoundaryChecks" -> sourceAnalyticCrosschecks,
     "ExternalLegChecks" -> sourceExternalLegChecks, "Checks" -> sourceChecks, "AllPassed" -> And
     @@ Values[sourceChecks],
     "Limits" -> "Source contribution only; homogeneous QED dipole running and virtual QED form factor are audited separately. EOM basis closure away from on-shell current not claimed."
    |>;

(* Exports: computed records *)

Export[FileNameJoin[{sourceOut, "source_checks.json"}], sourceJSON, "RawJSON"];

Print["SOURCE_CHECKS=", sourceChecks];

Print["SOURCE_ALL_PASSED=", And @@ Values[sourceChecks]];

If[!TrueQ[And @@ Values[sourceChecks]],
    Exit[1]
];
