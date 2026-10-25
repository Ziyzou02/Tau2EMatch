(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent all-epsilon Gamma masters of the actually reduced Ehat matrix.
   This is the bare local Ehat three-loop matrix. Forest subtractions are
   not inferred from mere cancellation of an overall Laurent coefficient. *)

ClearAll["Global`*"];

emRoot = Nest[DirectoryName, $InputFileName, 4];

emOut = FileNameJoin[{emRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

emInput = FileNameJoin[{emOut, "trace_ehat_ibp_results.wl"}];

emMasterSource = FileNameJoin[{emRoot, "script", "three_loop_tau_edm", "master_integrals.wl"
    }];

(* Imports: packages and retained inputs *)

emData = Get[emInput];
Get[emMasterSource];

(* Calculation *)

emMasterName[indices_] :=
    Switch[indices,
        {0, 0, 0, 1, 1, 1},
            "TadpoleProduct",
        {0, 1, 1, 1, 1, 0},
            "Basketball",
        _,
            $Failed
    ];

emMasterPhase[indices_] :=
    I^3 (-1) ^ Total[indices];

emCalls = DeleteDuplicates[Cases[Total[Values[emData["ReducedSectors"]]], h_[basis_, indices__Integer
    ] /;
    SymbolName[h] === "j", Infinity]];

emSeriesRules =
    Table[
        With[{indices = Rest[List @@ call]},
            call -> emMasterPhase[indices] FourLoop`ThreeLoopEDMMasters`MasterSeries[emMasterName[
                indices], eps, 2, L]
        ],
        {call, emCalls}
    ];

emExactRules =
    Table[
        With[{indices = Rest[List @@ call]},
            call ->
                emMasterPhase[indices]
                    Switch[emMasterName[indices],
                        "TadpoleProduct",
                            FourLoop`ThreeLoopEDMMasters`TadpoleProductExact[1, eps],
                        "Basketball",
                            FourLoop`ThreeLoopEDMMasters`BasketballExact[1, eps]
                    ]
        ],
        {call, emCalls}
    ];

emSectorSeries = Association[KeyValueMap[#1 -> FullSimplify[Series[(#2 /. d -> 4 - 2 eps) /.
     emSeriesRules, {eps, 0, 2}]]&, emData["ReducedSectors"]]];

emTotalSeries = FullSimplify[emSectorSeries["Mass"] + 2 emSectorSeries["Momentum"]];

emExact = Together[Total[emData["ReducedSectors"] /@ {"Mass", "Mass"}]];

emCombinedReduced = Together[emData["ReducedSectors"]["Mass"] + 2 emData["ReducedSectors"][
    "Momentum"]];

emExact = Exp[3 EulerGamma eps - 3 eps L] ((emCombinedReduced /. d -> 4 - 2 eps) /. emExactRules
    );

emPoles = Association[ToString[#] -> FullSimplify[SeriesCoefficient[emTotalSeries, #]]& /@
    Range[-3, -1]];

emFinite = FullSimplify[SeriesCoefficient[emTotalSeries, 0]];

emNext = FullSimplify[SeriesCoefficient[emTotalSeries, 1]];

emNext2 = FullSimplify[SeriesCoefficient[emTotalSeries, 2]];

emBareTransfer = FullSimplify[-emTotalSeries / 32];

emChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualIBPInputsAudited"
     -> And @@ Values[emData["Checks"]], "OnlyTwoIndependentGammaMasters" -> Length[emCalls] ===
     2 && And @@ (emMasterName[Rest[List @@ #]] =!= $Failed& /@ emCalls), "NoUnevaluatedIntegralCalls"
     -> FreeQ[emTotalSeries, _j], "LaurentThroughEpsilonSquaredComputed" -> Head[emTotalSeries]
     === SeriesData && emTotalSeries[[5]] >= 3, "AllLaurentCoefficientsReal" -> FreeQ[Normal[emTotalSeries
    ], Complex], "BothMassAndPhysicalPIntegralsRetained" -> Sort[Keys[emSectorSeries]] === {"Mass",
     "Momentum"}|>;

emResult = <|"Scope" -> "Actual raw Ehat three-loop bare matrix from allD BMHV traces, all210 global moments, exact6-denominator IBP, independent Gamma masters",
     "MSbarLogConvention" -> "L=log(M^2/mu^2); eachloop normalized by exp(gammaE eps), totalmasspower M^-6eps",
     "SectorSeries" -> emSectorSeries, "RawMassPlusTwiceMomentumSeries" -> emTotalSeries, "ExactGammaExpression"
     -> emExact, "PoleCoefficients" -> emPoles, "FiniteCoefficient" -> emFinite, "EpsilonCoefficient"
     -> emNext, "EpsilonSquaredCoefficient" -> emNext2, "BareTransferPerMeCEAlphaPiCubed" -> emBareTransfer,
     "PhaseAndProjectionMatch" -> "Tree prefactor +e^6 CE with closedminus included in raw tau trace; masterWick phases i^3(-1)^sum(indices). Static EDM extraction -2me(Cm+2Cp), with e^6/(16pi^2)^3=(alpha/pi)^3/64, gives de_bare=me CE(alpha/pi)^3[-(Cm+2Cp)/32].",
     "Checks" -> emChecks, "RawPoleFree" -> And @@ (# === 0& /@ Values[emPoles]), "RSubtractedPhysicalEhatMatrixComputed"
     -> False, "CompleteFourLoopMatching" -> False|>;

(* Exports: computed records *)

Put[emResult, FileNameJoin[{emOut, "trace_ehat_integrated.wl"}]];

Export[FileNameJoin[{emOut, "trace_ehat_integration_checks.json"}], <|"AllPassed" -> And @@
     Values[emChecks], "Checks" -> emChecks,    "PoleCoefficients" -> Association[KeyValueMap[#1 -> ToString[#2, InputForm]&, emPoles]
    ], "FiniteCoefficient" -> ToString[emFinite, InputForm], "CompleteFourLoopMatching" -> False
    |>, "RawJSON"];

Print["Ehat bare master integration: ", emChecks];

Print["Ehat bare poles: ", emPoles];
Print["Ehat bare finite: ", emFinite];

If[!And @@ Values[emChecks],
    Exit[3]
];
