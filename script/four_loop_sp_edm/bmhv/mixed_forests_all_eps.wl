(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Exact E3 cograph forests and their nested radial pole relations.
   No four-tau chiral Ward condition is imposed. The source33 result refers
   only to its explicitly derived mixed-hard endpoint, not full matching. *)

ClearAll["Global`*"];

Module[{root, out, e3, e3Audit, contact, contactAudit, forest, forestAudit, ehat, ehatAudit,
     f3, ge, gs, spCT, hatCT, spSeries, hatSeries, bareHat, hatRprime, hatOverallCT, hatR, betaHatMS,
     betaHatDG, oneInner, twoInner, ctRadial, sourceBarePole, sourceRprimePole, sourceOverallCT,
     sourceMSBeta, sourceDGBeta, sourceNestedLog, checks, data, json, inputs},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    e3 = Get[FileNameJoin[{out, "mixed_feedback_all_eps.wl"}]];

    contact = Get[FileNameJoin[{out, "mixed_contact.wl"}]];
    
    forest = Get[FileNameJoin[{out, "mixed_forest.wl"}]];
    
    ehat = Get[FileNameJoin[{out, "trace_ehat_integrated.wl"}]];

    (* Calculation *)

    f3 = e3["ExactOutgoingDipoleCoefficient"];
    ge = eOS^6 m CE / (16 Pi^2) ^ 3;
    gs = eOS^7 m CSP / (16 Pi^2) ^ 4;
    spCT = FullSimplify[eOS^3 m / (16 Pi^2) ^ 2 f3 contact["MixedE3MSbarCountertermFromThisSubgraph"
        ]];
    hatCT = FullSimplify[eOS^3 m / (16 Pi^2) ^ 2 f3 forest["EhatToE3OneHatCounterterm"]];
    spSeries = FullSimplify[Normal[Series[spCT / gs, {eps, 0, 0}]], Assumptions -> M > 0 &&
         muScale > 0];
    hatSeries = FullSimplify[Normal[Series[hatCT / ge, {eps, 0, 0}]], Assumptions -> M > 0
        && muScale > 0];
(* The peer's raw physical Ehat series uses L=log(M^2/mu^2) and
   prefactor m CE(alpha/pi)^3 = 64 ge. *)
    bareHat = Expand[64 Normal[ehat["BareTransferPerMeCEAlphaPiCubed"]] /. L -> -lm];
    hatRprime = Normal[Series[bareHat + (hatSeries /. Log[muScale] -> (lm + 2 Log[M]) / 2),
         {eps, 0, 0}]];
    hatRprime = FullSimplify[hatRprime, Assumptions -> M > 0];
    hatOverallCT = -Coefficient[Expand[hatRprime], eps, -1] / eps;
    hatR = FullSimplify[hatRprime + hatOverallCT];
(* C_E has canonical mu^eps, e^6 C_E has mu^(7eps), and d_e has
   mu^eps. The overall physical MS beta is therefore 6eps delta d_e. *)
    betaHatMS = FullSimplify[6 eps hatOverallCT ge];
    betaHatDG = FullSimplify[betaHatMS + forest["EhatToElectronFiniteConversionBetaContribution"
        ]];
(* Ordered UV radial integrations. The massive lower bound is factored
   out. For Re eps>0 they are elementary convergent integrals. *)
    oneInner = Integrate[u ^ (-1 - 2 eps) Integrate[v ^ (-1 - eps), {v, u, Infinity}, Assumptions
         -> eps > 0 && u >= 1], {u, 1, Infinity}, Assumptions -> eps > 0];
    twoInner = Integrate[u ^ (-1 - 2 eps) Integrate[v ^ (-1 - 2 eps), {v, u, Infinity}, Assumptions
         -> eps > 0 && u >= 1], {u, 1, Infinity}, Assumptions -> eps > 0];
    ctRadial = Integrate[u ^ (-1 - 2 eps), {u, 1, Infinity}, Assumptions -> eps > 0];
(* The exact source E3 CT forest residue is +6 gs. Its opposite bare
   endpoint has radial ratio (1/2), giving -3 gs. No unknown primitive
   finite coefficient is inferred from this relation. *)
    sourceBarePole = -Coefficient[spSeries, eps, -1] FullSimplify[twoInner / (ctRadial / (2
         eps))] / eps;
    sourceRprimePole = FullSimplify[sourceBarePole + Coefficient[spSeries, eps, -1] / eps];

    sourceOverallCT = -sourceRprimePole;
    (* C_SP mu^(2eps) times e^7 mu^(7eps) minus d_e mu^eps ->8eps. *)
    sourceMSBeta = FullSimplify[8 eps sourceOverallCT gs];
    sourceDGBeta = FullSimplify[sourceMSBeta + eOS^3 m / (16 Pi^2) ^ 2 e3["Finite"] contact[
        "MixedE3BetaContributionFromThisSubgraph"]];
    sourceNestedLog = FullSimplify[4 Coefficient[sourceBarePole, eps, -1] + 2 Coefficient[spSeries,
         eps, -1]];
    
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],       "SourceE3ExactForestLaurent" -> FullSimplify[spSeries - (6 / eps - 9 + 12 Log[muScale^2
         / M^2]), Assumptions -> M > 0 && muScale > 0] === 0, "EhatE3ExactForestLaurent" -> FullSimplify[
        hatSeries - (-4 / eps + 6 - 8 Log[muScale^2 / M^2]), Assumptions -> M > 0 && muScale > 0] ===
         0, "OneLoopSubgraphBareToCTRadialRatioTwoThirds" -> FullSimplify[oneInner / (ctRadial / eps
        )] === 2/3, "TwoLoopSubgraphBareToCTRadialRatioOneHalf" -> FullSimplify[twoInner / (ctRadial
         / (2 eps))] === 1/2, "ActualEhatBarePoleMatchesIndependentNestedRadialRatio" -> Coefficient[
        bareHat, eps, -1] === (4) (2/3), "ActualEhatRprimePole" -> hatOverallCT === 4 / (3 eps), "ActualEhatRenormalizedFiniteHasNoExplicitMuLog"
         -> hatR === 23/9 + 48 Zeta[3], "ActualEhatMSBetaCanceledAfterE3DGFiniteConversion" -> betaHatDG
         === 0, "Source33EndpointOverallPhysicalPole" -> sourceOverallCT === -3 / eps, "Source33EndpointMSBetaCanceledAfterE3DGFiniteConversion"
         -> sourceDGBeta === 0, "Source33EndpointScaleLogsCancelAfterProperForest" -> sourceNestedLog
         === 0|>;
    data = <|
         "E3ExactOutgoingDipoleCoefficient" -> f3, "SourceToE3ExactCountertermForest" -> spCT, "SourceToE3CountertermForestLaurentPerPrefactor"
         -> spSeries, "SourceForestPrefactor" -> gs, "EhatToE3ExactCountertermForest" -> hatCT, "EhatToE3CountertermForestLaurentPerPrefactor"
         -> hatSeries, "EhatForestPrefactor" -> ge, "EhatBareLaurentPerPrefactor" -> bareHat, "EhatRprimeLaurentPerPrefactor"
         -> hatRprime, "EhatOverallPhysicalElectronDipoleCounterterm" -> ge hatOverallCT, "EhatMSRenormalizedFiniteDipoleMatrixElement"
         -> ge hatR, "EhatMSPhysicalElectronDipoleBeta" -> betaHatMS, "EhatPhysicalElectronDipoleBetaAfterE3DGConversion"
         -> betaHatDG, "OrderedUVRadialIntegrals" -> {oneInner, twoInner, ctRadial}, "Source33MixedHardEndpointBarePole"
         -> gs sourceBarePole, "Source33MixedHardEndpointRprimePole" -> gs sourceRprimePole, "Source33MixedHardEndpointOverallElectronDipoleCounterterm"
         -> gs sourceOverallCT, "Source33MixedHardEndpointMSPhysicalElectronDipoleBeta" -> sourceMSBeta,
         "Source33MixedHardEndpointPhysicalDipoleBetaAfterE3DGConversion" -> sourceDGBeta, "CanonicalMuPowers"
         -> <|"e" -> 1, "CSP" -> 2, "CE" -> 1, "CE3" -> 2, "de" -> 1|>, "FiniteSchemeInterpretation"
         -> "DG sets renormalized evanescent physical matrix elements to zero by finite operator-to-dipole conversions. It does not impose a naive singlet axial Ward identity; the anomaly and independent physical OSP mixing remain allowed.",
         "EhatROperationComputed" -> And @@ Values[checks], "EhatROperationScope" -> "All presently identified nonzero static EDM forests: one-loop Ehat-to-one-hat-E3 contact and overall electron dipole. The distinct two-loop mixed contact has a zero remaining one-loop EDM cograph. This is not complete off-shell operator closure.",
         "FullOffshellOperatorClosureComputed" -> False, "Source33OrderedEndpointRadialRelationComputed"
         -> And @@ Values[checks], "Source33PoleInferenceScope" -> "The known local mixed-hard counterterm times the actual E3 cograph fixes the ordered-endpoint pole relation. This does not integrate the full divergent Gamma33 angular primitive and does not claim all endpoint overlaps have been assigned.",
         "Source33MixedHardEndpointPoleComputed" -> False, "FullSource33SectorRenormalizationComputed"
         -> False, "FullSource33PrimitiveFiniteComputed" -> False, "FullLeadingFourLoopMatchingComplete"
         -> False, "Checks" -> checks, "AllPassed" -> And @@ Values[checks],   "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_forests_all_eps.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks",  "CanonicalMuPowers"}, key] ||
                            StringQ[value] || BooleanQ[value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "mixed_forests_all_eps_checks.json"}], json, "RawJSON"];
    Print["All-eps mixed forests checks ", Count[Values[checks], True], "/", Length[checks]
        ];
    Print["Ehat Rprime and R: ", {hatRprime, hatR}];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
