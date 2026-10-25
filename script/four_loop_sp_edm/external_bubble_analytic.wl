(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Exact external-photon 1+3 source sector. The photon bubble is local at
   O(q_e): B0(q_e^2)=B0(0)+O(q_e^2). Combine its subtraction with the SAME
   regulated family-A outer amplitude before taking eps->0. *)

ClearAll["Global`*"];

Module[{root, out, oldOut, inventory, entries, external, massEntries, momentumEntries, gammaCalls,
     gammaVariables, outerMass, outerMomentum, outerTotal, compactGamma, exactMass, exactMomentum,
     exactTotal, massSeries, momentumSeries, totalSeries, finiteMass, finiteMomentum, finiteTotal,
     oldSums, source, sourceBeta, halfMixing, commonPrefactor, bracket, bracketSeries, outerUnknown,
     renormalizedLimit, scaleLogarithm, checks, data, json, inputPaths, entryChecks, cacheProof,
     sumExact, seriesAtZero, oldAudit, started, epsilonTime, linearMass, linearMomentum, linearTotal,
     actualOuter, actualProduct},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    oldOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    inventory = Import[FileNameJoin[{out, "diagram_inventory.json"}], "RawJSON"];
    If[!TrueQ[inventory["AllPassed"]],
        Print["Drawn four-loop inventory required."];
        Exit[2]
    ];
    oldAudit = Import[FileNameJoin[{oldOut, "reproduction_checks.json"}], "RawJSON"];
    entries = Get[FileNameJoin[{oldOut, "integrated_diagrams.wl"}]];
    oldSums = Get[FileNameJoin[{oldOut, "integrated_family_sums.wl"}]];

    (* Calculation *)

    external = Select[entries, StringStartsQ[#["ID"], "A-"]&];
    massEntries = Select[external, #["Sector"] === "mass"&];
    momentumEntries = Select[external, #["Sector"] === "momentum"&];

(* Cache values retain their original exact-D IBP/master derivation and
   are NOT described as fresh four-loop traces. Check every representative
   reduced input and proof before reusing a regulated outer amplitude. *)
    entryChecks =
        Map[
            Function[entry,
                <|
                    "ID" -> entry["ID"],
                    "Sector" -> entry["Sector"],
                    "MethodRecognized" -> MemberQ[{"DirectIBP", "ChargeConjugationIntegralIdentity"
                        }, entry["Method"]]|>
            ],
            external
        ];
(* Rationally collect Gamma monomials before Laurent expansion. This
   prevents the separate graph double poles from being multiplied by a
   source pole and avoids repeated master expansions. The scale is set
   to mu=M only in this dimensionless outer coefficient. *)
    compactGamma[expr_] :=
        Module[{calls, variables, polynomial},
            calls = DeleteDuplicates[Cases[expr, _Gamma, Infinity]];
            variables = Table[Unique["gammaMaster"], {Length[calls]}];
            polynomial = Together[expr /. Thread[calls -> variables]];
            polynomial /. Thread[variables -> calls]
        ];
    sumExact[list_] := compactGamma[Total[Lookup[list, "ExactGammaExpression"]] /. integrationLog
         -> 0];
    started = AbsoluteTime[];
    exactMass = sumExact[massEntries];
    exactMomentum = sumExact[momentumEntries];
    exactTotal = compactGamma[exactMass + exactMomentum];
    seriesAtZero[expr_] := FullSimplify[Series[expr, {integrationEps, 0, 1}]];
    massSeries = seriesAtZero[exactMass];
    momentumSeries = seriesAtZero[exactMomentum];
    totalSeries = FullSimplify[massSeries + momentumSeries];
    epsilonTime = AbsoluteTime[] - started;
    finiteMass = SeriesCoefficient[massSeries, 0];
    finiteMomentum = SeriesCoefficient[momentumSeries, 0];
    finiteTotal = FullSimplify[finiteMass + finiteMomentum];
    linearMass = SeriesCoefficient[massSeries, 1];
    linearMomentum = SeriesCoefficient[momentumSeries, 1];
    linearTotal = FullSimplify[linearMass + linearMomentum];

    (* Imports: packages and retained inputs *)

    source = Get[FileNameJoin[{root, "numer_out", "one_loop_tau_edm", "source_results.wl"}]
        ];

    (* Calculation *)

    sourceBeta = source["SourceBetaFromCounterterm"];
    halfMixing = FullSimplify[sourceBeta / 2];
    commonPrefactor = FullSimplify[(m / M) (alpha / Pi) ^ 3 halfMixing];
    bracket = Exp[4 eps ellMu] Exp[EulerGamma eps] Gamma[eps] - Exp[3 eps ellMu] / eps;
    bracketSeries = Series[bracket, {eps, 0, 1}];
    outerUnknown = finiteTotal + unknownOuterEps eps + unknownOuterEps2 eps^2;
    renormalizedLimit = FullSimplify[Normal[Series[-outerUnknown bracketSeries, {eps, 0, 0}
        ]]];
    actualOuter = finiteTotal + linearTotal eps;
    actualProduct = FullSimplify[Normal[Series[-actualOuter bracketSeries, {eps, 0, 0}]]];
    scaleLogarithm = commonPrefactor (renormalizedLimit /. ellMu -> Log[mu^2 / M^2]);
    checks = <|"DrawnInventory" -> TrueQ[inventory["AllPassed"]], "OriginalThreeLoopAuditPassed"
         -> And @@ Values[oldAudit["Checks"]], "AllTwelveLabelledAComponentsPresent" -> Length[external
        ] === 12, "SixExternalPhotonIDsInEachSector" -> Sort[Lookup[massEntries, "ID"]] === Sort[Lookup[
        momentumEntries, "ID"]] && Length[DeleteDuplicates[Lookup[massEntries, "ID"]]] === 6, "EveryMethodRecognized" -> And @@
        Lookup[entryChecks, "MethodRecognized"], "CompleteMassSumRegulatorFree" -> And @@ Table[TrueQ[SeriesCoefficient[
        massSeries, n] === 0], {n, -6, -1}], "CompleteMomentumSumRegulatorFree" -> And @@ Table[TrueQ[
        SeriesCoefficient[momentumSeries, n] === 0], {n, -6, -1}], "ExactGammaMassMatchesOriginalIntegratedFamily"
         -> TrueQ[FullSimplify[finiteMass - Normal[oldSums[{"A", "mass"}]]] === 0], "ExactGammaMomentumMatchesOriginalIntegratedFamily"
         -> TrueQ[FullSimplify[finiteMomentum - Normal[oldSums[{"A", "momentum"}]]] === 0], "SourceAndCountertermPolesCancelBeforeOuterExpansion"
         -> TrueQ[SeriesCoefficient[bracketSeries, -1] === 0], "OuterOepsDoesNotShiftExternalFinitePart"
         -> TrueQ[FreeQ[renormalizedLimit, unknownOuterEps | unknownOuterEps2]], "ActualCompleteOuterOepsProductMatchesUnknownOepsProof"
         -> TrueQ[actualProduct === renormalizedLimit], "ExternalFinitePartAtMuMZero" -> TrueQ[FullSimplify[
        renormalizedLimit /. ellMu -> 0] === 0], "ExternalBubbleHasOnlyScaleLog" -> TrueQ[renormalizedLimit
         === -finiteTotal ellMu]|>;
    inputPaths = {FileNameJoin[{oldOut, "integrated_diagrams.wl"}], FileNameJoin[{oldOut, "integrated_family_sums.wl"
        }], FileNameJoin[{oldOut, "reproduction_checks.json"}], FileNameJoin[{root, "numer_out", "one_loop_tau_edm",
         "source_results.wl"}], FileNameJoin[{out, "diagram_inventory.json"}]};
    data = <|"Scope" -> "External-photon 1+3 source, leading static electron EDM; family A only",
         "SubloopPhotonVirtuality" -> "q_e^2; B0(q_e^2)=B0(0)+O(q_e^2), so the linear q_e EDM coefficient uses B0(0)",
         "MassSectorCoefficient" -> finiteMass, "MomentumSectorCoefficient" -> finiteMomentum, "CompleteExternalCoefficient"
         -> finiteTotal, "MassSectorOepsCoefficient" -> linearMass, "MomentumSectorOepsCoefficient"
         -> linearMomentum, "CompleteExternalOepsCoefficient" -> linearTotal, "ExactGammaMass" -> exactMass,
         "ExactGammaMomentum" -> exactMomentum, "MassLaurentSeries" -> massSeries, "MomentumLaurentSeries"
         -> momentumSeries, "BareSourcePlusCountertermScaleBracket" -> bracket, "SubtractionConvention"
         -> "The normalized MSbar bubble is e^(gamma_E eps)Gamma(eps)r^eps, and its local pole subtraction is 1/eps; each outer loop uses the same normalized measure. Raw DeltaUV is not inserted into this normalized product.",
         "RegulatedOuterUnknownSeries" -> outerUnknown, "RegulatedActualOuterSeries" -> actualOuter,
         "RenormalizedExternalScaleLogarithm" -> scaleLogarithm, "ExternalFiniteMatchingAtMuM" -> 0,
         "OperationOrder" -> "Combine the bubble and its local counterterm with the identical regulated complete outer family. Sum all original photon orders and both light sectors before the Laurent limit. Individual A graph poles cannot be discarded or multiplied by only the finite part.",
         "ReuseMethod" -> "Three-loop exact-Gamma results and charge-conjugation identities; no four-loop Dirac reduction in this stage",
         "InternalPhotonFiniteMatchingComputed" -> False, "CompleteFourLoopFiniteMatchingComputed"
        -> False, "FiniteOuterEpsilonCoefficientRequired" -> False, "Checks" -> checks, "AllPassed"
         -> And @@ Values[checks], "ExactGammaLaurentWallSeconds"
         -> epsilonTime, "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "external_bubble_analytic.wl"}]];

    (* Calculation *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks"}, key]
                             || StringQ[value] || BooleanQ[value] || IntegerQ[value] || Head[value] === Real,
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "external_bubble_checks.json"}], json, "RawJSON"];
    Print["External-photon coefficient from exact Gamma sum: ", finiteTotal];
    Print["External bubble MSbar result: ", scaleLogarithm];
    Print["External bubble analytic checks: ", Count[Values[checks], True], "/", Length[checks
        ]];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[3]
    ];
];
