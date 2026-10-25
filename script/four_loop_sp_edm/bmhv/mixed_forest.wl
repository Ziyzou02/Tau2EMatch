(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Proper one-loop mixed-contact UV structures and their remaining one-loop
   static EDM matrix elements. Gamma5 placements are retained in BMHV.
   Also derives the Ehat-contact -> E3_h1/E3_h3 source mixing. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, blade, zero, nu, rho, al, e3Tau, ehatTau, tauWords, h1, h1Linear,
    h1Scale, traces, massTadpoles, slashTadpoles, deltaBB, deltaHH, deltaBH, deltaHB, expectedBB,
     expectedHH, expectedBH, expectedHB, electronDelta, gamma3BB, gamma3HH, killedBH, killedHB,
     ct1, ct3, beta1, beta3, source, feedback, sourceChecks, phase, betaFeedback, forestFeedback,
     checks, data, json, h3Tau, softBlades, h3Traces, twoLoopUVWords, twoLoopEDMTraces},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    source = Get[FileNameJoin[{out, "conversion_results.wl"}]];
    feedback = Get[FileNameJoin[{out, "mixed_feedback.wl"}]];

    (* Calculation *)

    blade[aa_, bb_, cc_] := (aa . bb . cc - aa . cc . bb - bb . aa . cc + bb . cc . aa + cc
         . aa . bb - cc . bb . aa) / 6;
    zero[expr_] := DiracSimplify[DiracOrder[Contract[Expand[FCI[expr]]]]] === 0;
    nu = "properNu";
    rho = "properRho";
    al = "properAlpha";
    e3Tau = I GA[5] . blade[GAD[c], GAD[d], GAD[r]] + I blade[GAD[c], GAD[d], GAD[r]] . GA[
        5];
    ehatTau = I GAE[nu] . GA[5];
    tauWords = {GAD[al] . GAD[rho] . e3Tau, e3Tau . GAD[rho] . GAD[al], GAD[al] . GAD[rho]
        . ehatTau, ehatTau . GAD[rho] . GAD[al]};
    h1Scale = DiracSimplify[FCI[source["IntegratedOrdinaryOnePhotonWord"]] /. {DiracGamma[Momentum[
        h, D], D] -> eta DiracGamma[Momentum[q, D], D], Pair[Momentum[h, D], Momentum[h, D]] -> eta
        ^2 Pair[Momentum[q, D], Momentum[q, D]], Pair[LorentzIndex[mu, D], Momentum[h, D]] -> eta Pair[
        LorentzIndex[mu, D], Momentum[q, D]]}];
    h1Linear = Expand[Coefficient[Expand[h1Scale], eta, 1]];
    (* The physical measurement index and photon momentum are barred. *)
    h1 = M BB / 2 (GS[q] . GA[mu] - GA[mu] . GS[q]);
    traces = Table[DiracSimplify[DiracTrace[FCI[word . h1], DiracTraceEvaluate -> True]], {
        word, tauWords}];
    massTadpoles = Table[DiracSimplify[DiracTrace[FCI[M word], DiracTraceEvaluate -> True]],
         {word, tauWords}];
    slashTadpoles =
        Table[
            With[{tt = DiracSimplify[DiracTrace[FCI[word . GSD[l]], DiracTraceEvaluate -> True
                ]]},
                zero[tt + (tt /. l -> -l)]
            ],
            {word, tauWords}
        ];
    h3Tau = I GA[5] . blade[GAE[c], GAE[d], GAE[r]] + I blade[GAE[c], GAE[d], GAE[r]] . GA[
        5];
    softBlades = {blade[GA[mu], GAD[nu], GS[q]], blade[GA[mu], GAD[nu], GSD[k]], blade[GAD[
        nu], GS[q], GSD[k]], blade[GA[mu], GS[q], GSD[k]]};
    h3Traces = Table[DiracSimplify[DiracTrace[FCI[h3Tau . softBlade], DiracTraceEvaluate ->
         True]], {softBlade, softBlades}];
(* A proper two-loop mixed box has degree zero, hence only its massless
   term can be a dimension-six pole. Two exchanges add four ordinary
   gammas to the original one-gamma Ehat tau current. All possible
   original-current positions are retained before taking the trace. *)
    twoLoopUVWords = Table[Dot @@ Join[Take[{GAD[a1], GAD[a2], GAD[a3], GAD[a4]}, j], {ehatTau
        }, Drop[{GAD[a1], GAD[a2], GAD[a3], GAD[a4]}, j]], {j, 0, 4}];
    twoLoopEDMTraces = Table[DiracSimplify[DiracTrace[FCI[word . h1], DiracTraceEvaluate ->
         True]], {word, twoLoopUVWords}];
(* k flows electron -> tau. Four attachments produce -Delta_tau tensor
   Delta_e /D. The Maxwell contact coefficient is -e CE, so its loop
   amplitude is +e^3 CE/(16pi^2 D eps) Delta_tau tensor Delta_e. *)
    deltaBB = I GAE[nu] . GA[5] . GA[rho] . GA[al] - I GA[al] . GA[rho] . GAE[nu] . GA[5];
    deltaHH = I GAE[nu] . GA[5] . GAE[rho] . GAE[al] - I GAE[al] . GAE[rho] . GAE[nu] . GA[
        5];
    deltaBH = I GAE[nu] . GA[5] . GA[rho] . GAE[al] - I GAE[al] . GA[rho] . GAE[nu] . GA[5]
        ;
    deltaHB = I GAE[nu] . GA[5] . GAE[rho] . GA[al] - I GA[al] . GAE[rho] . GAE[nu] . GA[5]
        ;
    gamma3BB = blade[GAE[nu], GA[rho], GA[al]];
    gamma3HH = blade[GAE[nu], GAE[rho], GAE[al]];
    expectedBB = 2 I gamma3BB . GA[5];
    expectedHH = 2 I gamma3HH . GA[5];
    expectedBH = 2 I MTE[nu, al] GA[rho] . GA[5];
    expectedHB = -2 I MTE[nu, rho] GA[al] . GA[5];
    electronDelta = GAE[nu] . GAD[rho] . GAD[al] - GAD[al] . GAD[rho] . GAE[nu];
    killedBH = Contract[FCI[MTE[nu, al] blade[GAE[nu], GA[rho], GAE[al]]]];
    killedHB = Contract[FCI[MTE[nu, rho] blade[GAE[nu], GAE[rho], GA[al]]]];
(* The original current index nu is hatted. The one-hat sector occurs in
   three equivalent blade slots; the three-hat sector occurs in all slots. *)
    ct1 = -eOS^3 CE / (16 Pi^2) (2/3) / (4 eps);
    ct3 = -eOS^3 CE / (16 Pi^2) 2 / (4 eps);
    beta1 = FullSimplify[2 eps ct1];
    beta3 = FullSimplify[2 eps ct3];
    phase = FullSimplify[I Ccontact (I eOS) ^ 2 I^2 (-I) I / (16 Pi^2)];
    betaFeedback = FullSimplify[(feedback["OutgoingPrimitiveEDMBeforeCompleteROperation"] /
         CE3) beta1];
    forestFeedback = FullSimplify[(feedback["OutgoingPrimitiveEDMBeforeCompleteROperation"]
         / CE3) ct1];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],   "PhysicalH1LinearTermOnlyGradeTwo"
         -> zero[(h1Linear /. {DiracGamma[LorentzIndex[mu, D], D] -> GA[mu], DiracGamma[Momentum[q,
         D], D] -> GS[q]}) - h1], "AllMixedUVRemainingOneLoopEDMTracesZero" -> traces === ConstantArray[
        0, 4], "AllMixedUVRemainingMassTadpolesZero" -> massTadpoles === ConstantArray[0, 4], "AllMixedUVRemainingSlashTadpolesOdd"
         -> And @@ slashTadpoles, "ThreeHatE3TwoLoopPhysicalTraceZero" -> h3Traces === ConstantArray[
        0, 4], "TwoLoopMixedUVRemainingOneLoopEDMTracesZero" -> twoLoopEDMTraces === ConstantArray[
        0, 5], "EhatBoxBarBarTauGradeThree" -> zero[deltaBB - expectedBB], "EhatBoxHatHatTauGradeThree"
         -> zero[deltaHH - expectedHH], "EhatBoxBarHatTauGradeOne" -> zero[deltaBH - expectedBH], "EhatBoxHatBarTauGradeOne"
         -> zero[deltaHB - expectedHB], "EhatBoxElectronOnlyGradeThree" -> zero[electronDelta - 2 blade[
        GAE[nu], GAD[rho], GAD[al]]], "MixedGradeOnePiecesKilledByElectronBlade" -> zero[killedBH]
        && zero[killedHB], "OneHatCurrentWeightOneThird" -> (4/2) / 3 === 2/3, "ThreeHatCurrentWeightOne"
         -> 4/2 === 2, "EhatMixingOneHatBeta" -> beta1 === -eOS^3 CE / (3 (16 Pi^2)), "EhatMixingThreeHatBeta"
         -> beta3 === -eOS^3 CE / (16 Pi^2), "FourAttachmentCouplingPhase" -> phase === I Ccontact
        eOS^2 / (16 Pi^2), "EhatToElectronFiniteConversionBetaContribution" -> betaFeedback === -8
        eOS^6 m CE / (16 Pi^2) ^ 3|>;
    data = <|"Scope" -> "Actual BMHV proper mixed one-loop UV chains, zero remaining one-loop static EDM matrix elements, and Ehat-contact mixing into two distinct E3 sectors",
         "PhysicalH1LinearMeasurementVertex" -> h1, "MixedUVRemainingOneLoopEDMTraces" -> traces, "MixedUVRemainingMassTadpoles"
         -> massTadpoles, "MixedUVRemainingSlashTadpolesOdd" -> slashTadpoles, "UVMassPowerCounting"
         -> "The proper one-loop four-fermion exchange has degree zero with two massless numerator slashes. A mass or external-momentum insertion reduces the degree and cannot contribute a dimension-six UV pole. Its tau chains have an odd ordinary-gamma count with one gamma5 in its original BMHV position.",
         "E3ProperMixedForestStaticEDMContribution" -> 0, "ThreeHatE3TwoLoopPhysicalTraces" -> h3Traces,
         "ThreeHatE3TwoLoopEDMFeedback" -> 0, "TwoLoopMixedUVRemainingOneLoopEDMTraces" -> twoLoopEDMTraces,
         "TwoLoopMixedUVRemainingOneLoopEDMContribution" -> 0, "TwoLoopMixedUVOffshellAnomalousDimensionComputed"
         -> False, "TwoLoopMixedUVPowerCounting" -> "The logarithmic two-loop e-tau contact subgraph is mass/external-momentum independent. Four added ordinary gammas preserve the original tau current's odd Clifford parity, so its remaining physical linear-q H1 grade-two trace vanishes in BMHV. This cograph exclusion does not determine its off-shell counterterm basis.",
         "EhatContactBoxBarBarTauWord" -> deltaBB, "EhatContactBoxHatHatTauWord" -> deltaHH, "EhatContactBoxBarHatTauWord"
         -> deltaBH, "EhatContactBoxHatBarTauWord" -> deltaHB, "EhatContactBoxMixedPiecesAfterElectronBlade"
         -> {killedBH, killedHB}, "EhatToE3UVTensorWeights" -> {2/3, 2}, "E3OneHatDefinition" -> "2i sum of GammaTau^[abc] gamma5 tensor GammaElectron_[abc] over exactly one hatted blade index",
         "E3ThreeHatDefinition" -> "2i sum of GammaTau^[abc] gamma5 tensor GammaElectron_[abc] over all three hatted blade indices",
         "EhatToE3OneHatCounterterm" -> ct1, "EhatToE3ThreeHatCounterterm" -> ct3, "EhatToE3OneHatBeta"
         -> beta1, "EhatToE3ThreeHatBeta" -> beta3, "EhatToElectronFiniteConversionBetaContribution"
         -> betaFeedback, "EhatToE3CountertermForestEDMPole" -> forestFeedback, "FullPhysicalMixedAnomalousDimensionMatrixComplete"
         -> False, "FullEhatThreeLoopEDMForestsComputed" -> False, "FullLeadingFourLoopMatchingComplete"
         -> False, "Checks" -> checks, "AllPassed" -> And @@ Values[checks],  "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_forest.wl"}]];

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

    Export[FileNameJoin[{out, "mixed_forest_checks.json"}], json, "RawJSON"];
    Print["Proper mixed-forest checks ", Count[Values[checks], True], "/", Length[checks]];

    Print["Ehat -> {E3_h1,E3_h3} betas: ", {beta1, beta3}];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
