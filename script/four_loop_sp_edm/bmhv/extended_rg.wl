(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Source-order Wilson-vector RGE with the independently completed BMHV
   evanescent poles and finite feedback.  The finite physical matching
   coefficient remains a coefficient, rather than an RG constraint.
   No axial/chiral-zero condition or rank-one reduction is assumed. *)

ClearAll["Global`*"];

erRoot = Nest[DirectoryName, $InputFileName, 4];

erOut = FileNameJoin[{erRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

erNames = {"mixed_contact.wl", "mixed_forest.wl", "mixed_forests_all_eps.wl", "evan13_mixed_source.wl",
     "evan_static_matching.wl"};

erPaths = FileNameJoin[{erOut, #}]& /@ erNames;

{erContact, erMixed, erForests, erSource15, erEvan} = Get /@ erPaths;

If[!And @@ (TrueQ[#["AllPassed"]]& /@ {erContact, erMixed, erForests, erSource15, erEvan})
    || !TrueQ[erEvan["StaticLeadingEvanescentMatchingComplete"]],
    Exit[2]
];

erTransfer = (m / M) (eOS^2 / (4 Pi^2)) ^ 3;

erK = eOS M CSP / (8 Pi^2);

erY = M CE;

erZ = (16 Pi^2) M CE3 / (64 eOS^3);

erR = FullSimplify[erForests["EhatMSRenormalizedFiniteDipoleMatrixElement"] / (erTransfer erY
    )];

erE3Finite = 24;

erEta15 = FullSimplify[(16 Pi^2) M / (64 eOS^3) * erSource15["SPToE3OneHatBetaGamma15"] / erK
    ];

erGammaSP = erEvan["DirectMSPhysicalSourceBetaPerP4"];

erBEvan = erEvan["FiniteTotalEvanescentPerP4"];

(* x=(deMS/T3,dtauR,M CE,16pi2 M CE3/(64e^3),K).
   OS masses and e are fixed; homogeneous higher-QED running is beyond
   this leading source order. The direct source ADM is read from actual
   static-leading R-subtracted poles. BSP is the finite source coefficient,
   including its calculated evanescent part. Complete derivative/EOM
   off-shell closure is not inferred from the static EDM projection. *)

erGamma = {{0, 0, 1/8, 0, erGammaSP}, {0, 0, 0, 0, 2}, {0, 0, 0, 0, 2/3}, {0, 0, -1/192, 0,
     1/128 + erEta15}, {0, 0, 0, 0, 0}};

erLogCoefficient = FullSimplify[A3 + erGammaSP / 2 + erR / 3 + 3/32 + 12 erEta15];

erH = {1, A3, erR, erE3Finite, BSP - erLogCoefficient lm};

erStaticTau = {0, 1, 0, 0, -lm};

erS = IdentityMatrix[5];
erS[[1, 3]] = erR;
erS[[1, 4]] = erE3Finite;

erGammaDG = FullSimplify[erS . erGamma . Inverse[erS]];

erHDG = FullSimplify[erH . Inverse[erS]];

erGammaPhysical = FullSimplify[erGammaDG[[1, 5]]];

erScaleResidual = FullSimplify[2 D[erH, lm] + erH . erGamma];

erScaleResidualDG = FullSimplify[2 D[erHDG, lm] + erHDG . erGammaDG];

erSourceResponse = {{1, -lm}, {A3, BSP - A3 lm}};

erSourceDeterminant = Factor[Det[erSourceResponse]];

erChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualCompletedFeedbackAndStaticEvanescentStagesPassed"
     -> And @@ (TrueQ[#["AllPassed"]]& /@ {erContact, erMixed, erForests, erSource15, erEvan}),
     "ActualSourceADMExtractedFromCompletedPoleAudit" -> erGammaSP === -191/864 - Zeta[3] / 2 &&
     TrueQ[erEvan["StaticLeadingEvanescentMatchingComplete"]], "EhatFiniteCoefficientExtractedFromActualROperation"
     -> erR === 23/576 + 3 Zeta[3] / 4, "E3CoordinateMatchesActualPhysicalTwoLoopPrefactor" ->
    Together[24 erTransfer erZ - 24 eOS^3 m CE3 / (16 Pi^2) ^ 2] === 0, "SourceToHattedCurrentBetaCoordinate"
     -> Together[M eOS CSP / (12 Pi^2) - 2 erK / 3] === 0, "ComputedRank3SourceToMixedContactBetaCoordinate"
     -> Together[(16 Pi^2) M / (64 eOS^3) * eOS^4 CSP / (16 Pi^2) ^ 2 - erK / 128] === 0, "ComputedRank5SourceToMixedContactBetaCoordinate"
     -> erEta15 === 1/3456, "HattedToMixedContactBetaCoordinate" -> Together[(16 Pi^2) M / (64
    eOS^3) * (-eOS^3 CE / (3 (16 Pi^2))) + erY / 192] === 0, "EhatOverallDipoleBetaCoordinate"
    -> Together[erForests["EhatMSPhysicalElectronDipoleBeta"] / erTransfer - erY / 8] === 0, "FullActualWilsonRowScaleIdentityForArbitraryFiniteBSP"
     -> And @@ (Together[#] === 0& /@ erScaleResidual), "StaticTauRowScaleIdentity" -> And @@ (
    Together[#] === 0& /@ (2 D[erStaticTau, lm] + erStaticTau . erGamma)), "PhysicalZeroFiniteConversionRemovesBothEvanescentMatrixElements"
     -> erHDG[[3]] === 0 && erHDG[[4]] === 0, "ConvertedHattedBetaCancelsActualMixedContactFeedback"
     -> erGammaDG[[1, 3]] === 0, "FiniteCoordinateShiftMatchesIndependentSourceAudit" -> Together[
    24 erEta15 + 2 erR / 3 + 3/16 - erEvan["FiniteEvanescentCoordinateShiftRunningPerP4"]] ===
    0, "ConvertedPhysicalSourceADMExactlyZeroFromComputedEntries" -> erGammaPhysical === 0 && erGammaPhysical
     === erEvan["PhysicalZeroEvanescentSchemeSourceBetaPerP4"], "ConvertedLogCoefficientUsesActualFullSourceEntry"
     -> Together[erLogCoefficient - A3 - erGammaPhysical / 2] === 0, "ConvertedRowSatisfiesActualScaleIdentityForArbitraryFiniteBSP"
     -> And @@ (Together[#] === 0& /@ erScaleResidualDG), "PhysicalFiniteSourceCoefficientIsNotForcedToZero"
     -> erHDG[[5]] === BSP - A3 lm, "ComputedLogCoefficientExactlyLocalDipoleTransfer" -> erLogCoefficient
     === A3, "StaticTauAndElectronSourceResponseHasDeterminantBSP" -> erSourceDeterminant === BSP,
     "ObservableContainsNoResidualEvanescentWilsonCoordinates" -> erHDG === {1, A3, 0, 0, BSP -
     A3 lm}|>;

erResult =
    <|
        "Scope" -> "Leading static source-order extended RGE with completed BMHV source poles and finite evanescent conversion; the physical-zero source ADM vanishes by calculation, while finite BSP remains an independent matching coefficient"
            ,
        "NormalizedWilsonCoordinates" -> {deMS / erTransfer, dtauR, erY, erZ, erK},
        "MSGammaMatrix" -> erGamma,
        "MSObservableRow" -> erH,
        "StaticTauRow" -> erStaticTau,
        "EhatActualFiniteFeedbackCoefficient" -> erR,
        "ActualDirectMSPhysicalSourceADM" -> erGammaSP,
        "ActualFiniteEvanescentPartOfBSP" -> erBEvan,
        "FiniteSourceMatchingDefinition" ->
            With[{finite = erBEvan},
                HoldForm[BSP == BSPPhysical + finite]
            ],
        "PhysicalZeroFiniteCoordinateConversion" -> erS,
        "ConvertedGammaMatrix" -> erGammaDG,
        "ConvertedObservableRow" -> erHDG,
        "ConvertedDirectPhysicalSourceADM" -> erGammaPhysical,
        "ComputedRank5DirectSourceMixedContactADM" -> erEta15,
        "KnownPhysicalSourceRGFiniteSchemeShift" -> Together[erGammaPhysical - erGammaSP],
        "PartialFiniteSchemeShiftBeforeRank5SourceContact" -> Together[2 erR / 3 + 3/16],
        "FullDerivativeEOMOffshellClosureComputed" -> False,
        "ActualMSObservableScaleResidual" -> erScaleResidual,
        "ActualConvertedObservableScaleResidual" -> erScaleResidualDG,
        "ReducedPhysicalFormula" -> HoldForm[de == T3 (xeDG + A3 (dtauR - K lm) + K BSP)],
        "StaticTauAndElectronSourceResponseMatrix" -> erSourceResponse,
        "StaticTauAndElectronSourceResponseDeterminant" -> erSourceDeterminant,
        "SoleEffectiveTauDipoleAtOneMatchedBoundaryRequires" -> HoldForm[xeDG + K BSP == 0]
            ,
        "SoleEffectiveTauDipoleAsAnOperatorIdentityRequires" -> HoldForm[BSP == 0 && xeDG ==
             0],
        "TotalDirectPhysicalSourceADMComputed" -> True,
        "PhysicalZeroSourceADMZeroComputed" -> True,
        "CompletedStaticLeadingEvanescentSourceMatching" -> True,
        "CompleteFourLoopFiniteBSPComputed" -> False,
        "UncanceledPhysicalSubtractionScaleDependence" -> False,
        "Checks" -> erChecks,
        "AllPassed" -> And @@ Values[erChecks]
    |>;

erResultPath = FileNameJoin[{erOut, "extended_rg.wl"}];

(* Exports: computed records *)

Put[erResult, erResultPath];

Export[FileNameJoin[{erOut, "extended_rg_checks.json"}], <|"AllPassed" -> And @@ Values[erChecks
    ], "Checks" -> erChecks,    "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["Extended physical source entry: ", erGammaPhysical];
Print["Extended RG checks: ", erChecks
    ];

If[!And @@ Values[erChecks],
    Exit[2]
];
