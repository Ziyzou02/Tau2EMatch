(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Actual UV local tensor of the mixed-hard two-loop e-tau subgraph.
   The complete physical mixed-operator anomalous-dimension matrix and the
   subsequent two-loop EDM matrix element of this evanescent operator are
   separate calculations. This file does not supply that missing feedback. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, blade, rho, gammaABK, gammaABR, quadratic, constant, quadraticExpected,
     constantExpected, triangleCoefficient, triangleExact, triangleDifference, oddHatWords, tauContact,
     tauHatExpected, outerScalar, localScalar, pole, finite, msbarScalar, contactCoupling, counterterm,
     betaContact, logDerivative, h1, ceCounterterm, ceBeta, dhCounterterm, dhBeta, actualGamma,
     actualElectronRow, actualTauRow, actualDerivative, sourceInput, sourceAudit, checks, data,
     json, physicalProjection, e3Definition, normalizedE3, rawElectronOrder1, rawElectronOrder2,
     zero, splitD},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    
    zero[expr_] := DiracSimplify[DiracOrder[Contract[Expand[FCI[expr]]]]] === 0;
    splitD[expr_] := FCI[expr] /. DiracGamma[LorentzIndex[idx_, D], D] :> DiracGamma[LorentzIndex[
        idx]] + DiracGamma[LorentzIndex[idx, D - 4], D - 4];

    (* Imports: packages and retained inputs *)

    sourceInput = Get[FileNameJoin[{out, "conversion_results.wl"}]];

    (* Calculation *)

    blade[aa_, bb_, cc_] := (aa . bb . cc - aa . cc . bb - bb . aa . cc + bb . cc . aa + cc
         . aa . bb - cc . bb . aa) / 6;
    rho = "hvMixedRho";
    gammaABK = blade[GAD[a], GAD[b], GSD[K]];
    gammaABR = blade[GAD[a], GAD[b], GAD[rho]];
    quadratic = 2 rr2 / D ((1 - x) GAD[rho] . gammaABK . GAD[rho] - x GSD[K] . gammaABR . GAD[
        rho] - x GAD[rho] . gammaABR . GSD[K]);
    constant = 2 x^2 (1 - x) GSD[K] . gammaABK . GSD[K];
    quadraticExpected = 2 rr2 / D ((6 - D) - x (D + 2)) gammaABK;
    constantExpected = 2 x^2 (1 - x) SPD[K, K] gammaABK;
(* Two opposite photon orders and the Feynman weight 2(1-x) are included.
   The rotational r^2 integral has Gamma(eps)(1-eps/2). The constant
   integral has -Gamma(1+eps)/(2 Delta), Delta=-x(1-x)K^2. *)
    triangleCoefficient = 2 Exp[EulerGamma eps] Gamma[eps] (2 (1 - eps / 2) / D ((6 - D) Beta[
        1 - eps, 2 - eps] - (D + 2) Beta[2 - eps, 2 - eps]) + eps Beta[2 - eps, 2 - eps]);
    triangleExact = 2 Exp[EulerGamma eps] Gamma[1 + eps] Beta[1 - eps, 1 - eps];
    triangleDifference = FullSimplify[FunctionExpand[(triangleCoefficient /. D -> 4 - 2 eps
        ) - triangleExact], Assumptions -> 0 < eps < 1/4];
(* E3=sum_{a,b,rho}{i gamma5,Gamma_D^[ab rho]}_tau tensor Gamma_D^[ab rho]_e.
   BMHV selects an odd number of hats in its tau blade. *)
    tauContact = I GA[5] . gammaABR + I gammaABR . GA[5];
    oddHatWords = {blade[GAE[a], GA[b], GA[rho]], blade[GA[a], GAE[b], GA[rho]], blade[GA[a
        ], GA[b], GAE[rho]], blade[GAE[a], GAE[b], GAE[rho]]};
    tauHatExpected = 2 I Total[Map[# . GA[5]&, oddHatWords]];
    physicalProjection = I GA[5] . blade[GA[a], GA[b], GA[rho]] + I blade[GA[a], GA[b], GA[
        rho]] . GA[5];
(* Both electron orders produce -Gamma^[ab rho]. Their sum is divided by
   2! for the two unlabelled joining photons. Hence the fixed-order weight
   is one when H2 already contains both tau orders. *)
    rawElectronOrder1 = -blade[GAD[b], GAD[rho], GAD[a]];
    rawElectronOrder2 = blade[GAD[a], GAD[rho], GAD[b]];
(* A mass IR rearrangement is used only for the local UV pole. Its finite
   constant depends on that rearrangement and is not a physical EDM value. *)
    outerScalar = Exp[EulerGamma eps] Gamma[2 eps] / Gamma[2 + eps] (muScale^2 / IRmass^2)
        ^ (2 eps);
    localScalar = -triangleExact outerScalar / (4 - 2 eps);
    pole = FullSimplify[Limit[eps localScalar, eps -> 0], Assumptions -> muScale > 0 && IRmass
         > 0];
    finite = FullSimplify[Limit[localScalar - pole / eps, eps -> 0], Assumptions -> muScale
         > 0 && IRmass > 0];
    msbarScalar = pole / eps;
    contactCoupling = eOS^4 CSP / (16 Pi^2) ^ 2;
    counterterm = -contactCoupling msbarScalar;
(* C_E3 has bare mu^(2eps), while e^4 C_SP has mu^(6eps).
   The local subtraction therefore induces 4eps times its pole residue. *)
    betaContact = FullSimplify[4 eps counterterm];
    logDerivative = FullSimplify[betaContact + contactCoupling muScale D[finite, muScale]];

(* Actual one-loop source counterterms in the fixed BMHV auxiliary basis.
   L_E=CE (tauBar gammaHat^nu i gamma5 tau) partial^mu F_mu,nu.
   L_HD=-(i/2)dH tauBar sigmaHatHat gamma5 tau FHatHat. *)
    ceCounterterm = -2 eOS CSP / (16 Pi^2) sourceInput["WeightedBubbleUV"];
    ceBeta = FullSimplify[2 eps ceCounterterm];
    dhCounterterm = eOS M CSP / (8 Pi^2) sourceInput["BubbleUV"];
    dhBeta = FullSimplify[2 eps dhCounterterm];
(* Normalize each auxiliary slot to dipole dimension and common source size:
   E=M CE, E3bar=M C_E3/lambda3, lambda3=e^3/(32pi^2). *)
    normalizedE3 = FullSimplify[M betaContact / (eOS^3 / (32 Pi^2))];
    actualGamma = {{0, 0, 0, 0, 2}, {0, 0, 0, 0, 2}, {0, 0, 0, 0, 2/3}, {0, 0, 0, 0, 1}, {0,
         0, 0, 0, 0}};
    actualElectronRow = {A3, AH, AE, AE3, bSP - 2 t (A3 + AH + AE / 3 + AE3 / 2)};
    actualTauRow = {1, 0, 0, 0, -2 t};
    actualDerivative = Expand[D[actualElectronRow, t] + actualElectronRow . actualGamma];
    e3Definition = HoldForm[E3 == Sum[TensorProduct[Anticommutator[I gamma5, GammaTau[a, b,
         rho]], GammaElectron[a, b, rho]], {a, D}, {b, D}, {rho, D}]];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],   "RotationalQuadraticNumeratorExactD"
         -> zero[quadratic - quadraticExpected], "ShiftedConstantNumeratorExactD" -> zero[constant
        - constantExpected], "MasslessHardTriangleExactBetaExpression" -> triangleDifference === 0,
         "MasslessHardTriangleD4CoefficientTwo" -> Limit[triangleExact, eps -> 0] === 2, "ContactSelectsOddHatGrades"
         -> zero[splitD[tauContact] - tauHatExpected], "PhysicalGradeThreeContactVanishes" -> zero[
        physicalProjection], "BothElectronOrdersSameGradeThree" -> DiracSimplify[Contract[FCI[rawElectronOrder1
         - rawElectronOrder2]]] === 0, "GradeThreeElectronProjectionNegative" -> DiracSimplify[Contract[
        FCI[rawElectronOrder1 + gammaABR]]] === 0, "ActualMixedContactUVResidue" -> pole === -1/4,
        "MassRearrangedMuLogCoefficient" -> FullSimplify[muScale D[finite, muScale] + 1] === 0, "ActualMixedContactRunningCancelsMuLog"
         -> logDerivative === 0, "ActualEhatCounterterm" -> FullSimplify[ceCounterterm - eOS CSP /
        (24 Pi^2 eps)] === 0, "ActualEhatSourceBeta" -> ceBeta === eOS CSP / (12 Pi^2), "ActualHatDipoleSourceBeta"
         -> dhBeta === eOS M CSP / (4 Pi^2), "ActualEhatNormalizedSourceBeta" -> FullSimplify[M ceBeta
         / (eOS M CSP / (8 Pi^2)) - 2/3] === 0, "ActualE3NormalizedSourceBeta" -> normalizedE3 ===
        eOS M CSP / (8 Pi^2), "AuxiliarySourceWilsonVectorRGCancellation" -> actualDerivative === ConstantArray[
        0, 5], "PhysicalTauRowRGCancellation" -> Expand[D[actualTauRow, t] + actualTauRow . actualGamma
        ] === ConstantArray[0, 5]|>;
    data = <|"Scheme" -> "BMHV with strictly barred epsilon and physical external current; internal gamma/momenta D dimensional",
         "Scope" -> "Actual mixed-hard massless H2 triangle and its labelled two-loop e-tau UV evanescent contact; auxiliary source running and matching-log constraints",
         "H2HardCoefficientAllEpsilon" -> triangleExact (muScale^2 / (-SPD[K, K] - I i0)) ^ eps, "H2HardBlade"
         -> gammaABK, "E3Definition" -> e3Definition, "E3TauWord" -> tauContact, "E3OddHatTauWord"
        -> tauHatExpected, "PhysicalMixedContactCoefficientEstablished" -> False, "JoiningPhotonWeight"
         -> "H2 includes both tau orders; two electron orders divided by two identical-photon factorial give fixed-order weight one",
         "LoopAmplitudePhase" -> "n=2 source iM=-i e^2 C/(16pi^2){i gamma5,H2}; two +ie electron vertices, one i electron propagator, two -i photon propagators and the outer i loop measure give iM=+i e^4 C/(16pi^2)^2 times the raw light word. That word is -Gamma^[abK].",
         "MassIRRearrangedLocalScalar" -> localScalar, "UVPoleScalar" -> pole / eps, "IRRearrangedFiniteScalarNotPhysicalMatching"
         -> finite, "MixedE3MSbarCountertermFromThisSubgraph" -> counterterm, "MixedE3BetaContributionFromThisSubgraph"
         -> betaContact, "MixedE3MuCancellation" -> logDerivative, "EhatOperatorDefinition" -> "CE (bar tau gammahat^nu i gamma5 tau) partial^mu F_mu nu",
         "EhatCounterterm" -> ceCounterterm, "EhatSourceBeta" -> ceBeta, "HatHatDipoleCounterterm"
        -> dhCounterterm, "HatHatDipoleSourceBeta" -> dhBeta, "AuxiliaryVectorOrder" -> "{dR,dH,M*CE,M*C_E3/(eOS^3/(32pi^2)),K}",
         "ActualAuxiliarySourceBetaMatrix" -> actualGamma, "AuxiliaryElectronMatchingRowWithUnknownCoefficients"
         -> actualElectronRow, "AuxiliaryScaleDerivative" -> actualDerivative, "MissingFiniteRenormalizationCondition"
         -> "Compute projected EDM matrix elements of Ehat,dH,E3 after UV and region subtraction; finite renormalization enforcing vanishing renormalized evanescent physical matrix elements then feeds the physical Wilson matching. No zero coefficient is assumed here.",
         "FullMixedOperatorAnomalousDimensionMatrixComputed" -> False, "E3ToElectronEDMFiniteFeedbackComputed"
         -> False, "FullLeadingFourLoopMatchingComplete" -> False, "Checks" -> checks, "AllPassed"
        -> And @@ Values[checks],   "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion
        |>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_contact.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks" }, key] || StringQ[value] || BooleanQ[
                            value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "mixed_contact_checks.json"}], json, "RawJSON"];
    Print["Mixed-contact actual checks ", Count[Values[checks], True], "/", Length[checks]]
        ;
    Print["H2 hard coefficient: ", triangleExact];
    Print["Local UV pole: ", pole / eps];
    Print["Finite IR rearranged scalar: ", finite];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
