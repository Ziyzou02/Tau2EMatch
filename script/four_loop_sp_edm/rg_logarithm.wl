(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* The tau-source subdivergence fixes one four-loop logarithm, not a finite
   four-loop matching constant. Inputs are current independently computed
   lower-loop amplitudes. No archived finite four-loop result is an input. *)

ClearAll["Global`*"];

Module[{root, out, threeOut, oneOut, diagram, threeAudit, oneAudit, source, three, transfer,
     mixingBeta, halfMixing, prefactor, logarithm, local, derivative, blockA, blockB, blockC, blockD,
     background, pseudoscalar, wickSource, chiralExpected, chiralSimplified, spectralPrimitive,
     parameterPrimitive, spectralDerivative, parameterDerivative, bubbleSeries, scaleBracket, genericOuter,
     scaleProduct, checks, data, json, inputs, chiralAtZero, chiralEven, homogeneousOrder,
     scaleDerivative, spectralInnerPrimitive, bubbleHypergeometric, bubbleHyperSeries, bubbleParameterSeries,
     betaCoefficientDifference, epsOneParameter, epsOneHypergeometric, epsBubbleDifference},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    threeOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    oneOut = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    If[!DirectoryQ[out],
        CreateDirectory[out, CreateIntermediateDirectories -> True]
    ];

    (* Imports: packages and retained inputs *)

    diagram = Import[FileNameJoin[{out, "diagram_inventory.json"}], "RawJSON"];
    If[!TrueQ[diagram["AllPassed"]],
        Print["Drawn four-loop inventory required."];
        Exit[2]
    ];
    threeAudit = Import[FileNameJoin[{threeOut, "reproduction_checks.json"}], "RawJSON"];
    oneAudit = Import[FileNameJoin[{oneOut, "renormalization_checks.json"}], "RawJSON"];
    three = Get[FileNameJoin[{threeOut, "analytic_result.wl"}]];
    source = Get[FileNameJoin[{oneOut, "source_results.wl"}]];

    (* Calculation *)


(* OS charge and real pole mass: at this order eOS,M,CSP are fixed.
   The homogeneous O(e^2 dTau) beta multiplies the three-loop transfer
   only at four loops in the independent local-dipole channel. It is not
   part of this O(e^7 CSP) four-tau matching. *)
    transfer = (m / M) (alpha / Pi) ^ 3 three["a"];
    mixingBeta = source["SourceBetaFromCounterterm"];
    halfMixing = FullSimplify[mixingBeta / 2];
    prefactor = FullSimplify[(m / M) (alpha / Pi) ^ 3 halfMixing];
    logarithm = -prefactor three["a"] Log[mu^2 / M^2];
    local = transfer dTauR;
    derivative = FullSimplify[D[local, dTauR] mixingBeta + mu D[logarithm, mu]];
    scaleDerivative = FullSimplify[mu D[logarithm, mu]];
    homogeneousOrder = HoldForm[(m / M) (alpha / Pi) ^ 3 (10 alpha / (4 Pi)) dTauR];
(* For the coincident background propagator S_A(x,x), vector QED preserves
   chirality. Diagonal chiral blocks are odd in M; off-diagonal blocks are
   even. Arbitrary 2x2 blocks give an exact literal four-dimensional Wick
   identity. No tensor/momentum assumptions enter this identity. *)
    blockA = Array[a, {2, 2}];
    blockB = Array[b, {2, 2}];
    blockC = Array[c, {2, 2}];
    blockD = Array[d, {2, 2}];
    background = ArrayFlatten[{{M blockA, blockB}, {blockC, M blockD}}];
    pseudoscalar = I DiagonalMatrix[{1, 1, -1, -1}];
    wickSource = Tr[background] Tr[pseudoscalar . background] - Tr[background . pseudoscalar
         . background];
    chiralExpected = I M^2 (Tr[blockA] ^ 2 - Tr[blockA . blockA] - Tr[blockD] ^ 2 + Tr[blockD
         . blockD]);
    chiralSimplified = Factor[wickSource];
    chiralAtZero = Expand[wickSource /. M -> 0];
    chiralEven = Expand[wickSource - (wickSource /. M -> -M)];
(* Equal-mass bubble: g(t)=-Phi(-t), t=Q_E^2/M^2>0.
   A once-subtracted dispersion relation has positive rho(x), x>=4.
   Substituting x=4/(1-v^2) gives the rational integral below. *)
    spectralPrimitive = -2 + 2 Sqrt[(4 + t) / t] ArcTanh[Sqrt[t / (4 + t)]];
    spectralInnerPrimitive = -2 v + 2 Sqrt[(4 + t) / t] ArcTanh[v Sqrt[t / (4 + t)]];
    parameterPrimitive = spectralPrimitive;
    spectralDerivative = FullSimplify[D[spectralPrimitive, t], Assumptions -> t > 0];
    parameterDerivative = FullSimplify[Integrate[u (1 - u) / (1 + t u (1 - u)), {u, 0, 1},
        Assumptions -> t > 0, GenerateConditions -> False]];
    bubbleSeries = FullSimplify[Normal[Series[spectralPrimitive, {t, 0, 3}]], Assumptions ->
         t > 0];
(* Taylor coefficients establish the all-eps bubble in |z|<4; analytic
   continuation then preserves the Feynman boundary value. Duplication
   gives Beta(n+1,n+1)/n!=1/(4^n Pochhammer[3/2,n]). *)
    bubbleHypergeometric = Hypergeometric2F1[1, eps, 3/2, z / 4];
    bubbleHyperSeries = Normal[Series[bubbleHypergeometric, {z, 0, 4}]];
    bubbleParameterSeries = Sum[Pochhammer[eps, n] Beta[n + 1, n + 1] z^n / n!, {n, 0, 4}];

    betaCoefficientDifference = FullSimplify[Gamma[n + 1] / Gamma[2 n + 2] - 1 / (4^n Pochhammer[
        3/2, n]), Assumptions -> Element[n, Integers] && n >= 0];
    epsOneParameter = FullSimplify[Integrate[1 / (1 - z u (1 - u)), {u, 0, 1}, Assumptions
        -> 0 < z < 4, GenerateConditions -> False], Assumptions -> 0 < z < 4];
    epsOneHypergeometric = FullSimplify[FunctionExpand[bubbleHypergeometric /. eps -> 1], Assumptions
         -> 0 < z < 4];
    epsBubbleDifference = Exp[EulerGamma eps] Gamma[eps] (mu^2 / M^2) ^ eps (bubbleHypergeometric
         - 1);
(* A four-loop source has r^(4 eps); its local three-loop counterterm
   has r^(3 eps), after factoring the electron-dipole mu^eps. Combine
   these before any Laurent expansion. The unknown O(eps) outer
   coefficient cancels because the complete outer sum is regular. *)
    scaleBracket = Series[Exp[4 eps ellMu] Exp[EulerGamma eps] Gamma[eps] - Exp[3 eps ellMu
        ] / eps, {eps, 0, 1}];
    genericOuter = outer0 + outer1 eps + outer2 eps^2;
    scaleProduct = FullSimplify[Normal[Series[-genericOuter scaleBracket, {eps, 0, 0}]]];
    checks = <|"DrawnInventory" -> TrueQ[diagram["AllPassed"]], "CurrentThreeLoopAudit" ->
        And @@ Values[threeAudit["Checks"]], "CurrentOneLoopAudit" -> TrueQ[oneAudit["AllPassed"]], "SourceBetaEqualsComputedCountertermBeta" -> TrueQ[FullSimplify[
        source["SourceBetaDipole"] - mixingBeta] === 0], "ThreeLoopCoefficientMatchesAuditedExpression"
         -> ToString[three["a"], InputForm] === threeAudit["AnalyticCoefficient"], "FourLoopPrefactorMassDimension"
         -> TrueQ[FullSimplify[prefactor / (CSP eOS m (alpha / Pi) ^ 3 / (8 Pi^2))] === 1], "MuCancellationForTauMixingLogarithm"
         -> TrueQ[derivative === 0], "ChiralBlockWickIdentity" -> TrueQ[Expand[wickSource - chiralExpected
        ] === 0], "ChiralBlockDeterminantIdentity" -> TrueQ[Expand[wickSource - 2 I M^2 (Det[blockA
        ] - Det[blockD])] === 0], "ChiralMasslessLimitZero" -> TrueQ[chiralAtZero === 0], "ChiralSourceEvenInMass"
         -> TrueQ[chiralEven === 0], "SpectralAndParameterBubbleDerivative" -> TrueQ[FullSimplify[spectralDerivative
         - parameterDerivative, Assumptions -> t > 0] === 0], "SpectralFiniteIntervalPrimitive" ->
        TrueQ[FullSimplify[D[spectralInnerPrimitive, v] - 2 t v^2 / (4 + t (1 - v^2)), Assumptions
        -> t > 0 && 0 < v < 1] === 0], "SpectralPrimitiveEndpoints" -> TrueQ[FullSimplify[(spectralInnerPrimitive
         /. v -> 1) - (spectralInnerPrimitive /. v -> 0) - spectralPrimitive, Assumptions -> t > 0]
         === 0], "BubbleSubtractionAtZero" -> TrueQ[Limit[spectralPrimitive, t -> 0, Direction -> "FromAbove"
        ] === 0], "BubbleLowMomentumExpansion" -> TrueQ[FullSimplify[bubbleSeries - (t / 6 - t^2 /
        60 + t^3 / 420)] === 0], "AllEpsilonHypergeometricBetaCoefficientIdentity" -> TrueQ[betaCoefficientDifference
         === 0], "AllEpsilonHypergeometricParameterSeries" -> TrueQ[FullSimplify[bubbleHyperSeries
        - bubbleParameterSeries] === 0], "HypergeometricEpsilonOneParameterIntegral" -> TrueQ[FullSimplify[
        epsOneParameter - epsOneHypergeometric, Assumptions -> 0 < z < 4] === 0], "RegulatedScaleDifferenceFinite"
         -> TrueQ[SeriesCoefficient[scaleBracket, -1] === 0], "RegulatedScaleDifferenceLog" -> TrueQ[
        SeriesCoefficient[scaleBracket, 0] === ellMu], "UnknownOuterOepsDropsOut" -> TrueQ[scaleProduct
         === -outer0 ellMu]|>;
    inputs = {FileNameJoin[{threeOut, "analytic_result.wl"}], FileNameJoin[{threeOut, "reproduction_checks.json"
        }], FileNameJoin[{oneOut, "source_results.wl"}], FileNameJoin[{oneOut, "source_checks.json"
        }], FileNameJoin[{oneOut, "renormalization_checks.json"}], FileNameJoin[{out, "diagram_inventory.json"
        }]};
    data = <|"Scope" -> "Static electron EDM, leading m_e/M; tau-mixing-controlled O(e^7 C_SP) logarithm only",
         "ThreeLoopCoefficient" -> three["a"], "ThreeLoopTransfer" -> transfer, "TauSourceMixingBeta"
         -> mixingBeta, "FourLoopCommonPrefactor" -> prefactor, "TauMixingLogarithm" -> logarithm,
        "LogarithmMuDerivative" -> scaleDerivative, "SubloopMeasureConvention" -> "MSbar normalized scalar measure with (e^gamma_E mu^2/(4 Pi))^eps per physical loop; the normalized bubble pole is 1/eps. This is algebraically equivalent to raw DeltaUV=1/eps-gamma_E+log(4 Pi), with no mixing of the two subtraction conventions.",
         "LocalTransferPlusLogMuDerivative" -> derivative, "ElectronEDMFormWithUncomputedFiniteConstant"
         -> local + logarithm + prefactor finiteFourLoop, "HomogeneousDipoleBetaContributionAtNextDipoleOrder"
         -> homogeneousOrder, "FiniteFourLoopConstantComputed" -> False, "FullFourLoopAmplitudePoleAuditComputed"
         -> False, "ChiralWickIdentity" -> HoldForm[Tr[S] Tr[P S] - Tr[S P S] == I M^2 ((Tr[A]) ^ 2
         - Tr[A . A] - (Tr[D]) ^ 2 + Tr[D . D])], "ChiralIdentityStatus" -> "Exact arbitrary 4x4 chiral-block algebra in the literal four-dimensional operator; diagonal background propagator blocks are M times even functions",
         "OverallUVPowerCounting" -> "The complete source contraction sum requires M^2. The electron dipole requires m_e. C_SP m_e M^2 leaves an integral of mass dimension -2, so the primitive EDM degree is -2 after subdivergence subtraction. Explicit regulated graph/evanescent and region-pole audits remain separate.",
         "EuclideanBubbleWeight" -> spectralPrimitive, "BubbleParameterDefinition" -> HoldForm[Integrate[
        Log[1 + t u (1 - u)], {u, 0, 1}]], "BubbleSpectralDefinition" -> HoldForm[t Integrate[Sqrt[
        1 - 4 / x] / (x (x + t)), {x, 4, Infinity}]], "BubbleSpectralFiniteInterval" -> HoldForm[Integrate[
        2 t v^2 / (4 + t (1 - v^2)), {v, 0, 1}]], "BubbleLowMomentumSeries" -> bubbleSeries, "AllEpsilonBubble"
         -> Exp[EulerGamma eps] Gamma[eps] (mu^2 / M^2) ^ eps bubbleHypergeometric, "AllEpsilonSubtractedBubble"
         -> epsBubbleDifference, "HypergeometricDerivation" -> "Binomial expansion under the Feynman parameter integral: coefficient (eps)_n Beta(n+1,n+1)/n!; Gamma duplication turns it into the Gauss hypergeometric coefficient. Converges for |s/M^2|<4 and defines the Feynman analytic continuation.",
         "AnalyticMasterStrategy" -> "g(Q_E^2/M^2)/Q_E^2 = integral_(4M^2)^infinity dt rho(t)/[t(Q_E^2+t)]. The internal source requires a genuine two-mass three-loop vacuum family plus a spectral integral, or a four-loop IBP family; the previous two equal-mass Gamma masters do not by themselves solve it.",
         "BareScaleBracket" -> scaleBracket, "BareScaleProductFinite" -> scaleProduct, "ArchiveOrLiteratureFiniteCoefficientUsedAsInput"
         -> False, "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "WolframVersion"
         -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "rg_logarithm.wl"}]];

    (* Calculation *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks"}, key] || StringQ[value] || BooleanQ[
                            value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "rg_logarithm_checks.json"}], json, "RawJSON"];
    Print["Tau-mixing-controlled four-loop logarithm: ", logarithm];
    Print["Exact RG/chiral/bubble checks: ", Count[Values[checks], True], "/", Length[checks
        ]];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[3]
    ];
];
