(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Massless Ehat angular propagator block from the actually projected and
   globally averaged massive raw Ehat numerator. M=0 is used for this UV
   block only; its possible massless IR poles are not discarded. *)

ClearAll["Global`*"];

(* Calculation *)

epRoot = Nest[DirectoryName, $InputFileName, 4];

epOut = FileNameJoin[{epRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

epInput = FileNameJoin[{epOut, "trace_ehat_scalar_results.wl"}];

(* Imports: packages and retained inputs *)

epData = Get[epInput];

(* Calculation *)

epAverages = Association[KeyValueMap[#1 -> Together[#2 /. M -> 0]&, epData["AveragedSectors"
    ]]];

epZ = Array[z, 5];

epRules = {xx -> epZ[[1]], yy -> epZ[[2]], xy -> (1 - epZ[[1]] - epZ[[2]]) / 2, ll -> epZ[[
    3]], xl -> (epZ[[5]] - epZ[[3]] - epZ[[1]]) / 2, yl -> (epZ[[4]] - epZ[[5]] + epZ[[1]] - 1)
     / 2};

epConvert[expr_] :=
    Module[{r, nr, dr},
        r = Together[expr /. epRules];
        nr = CoefficientRules[Expand[Numerator[r]], epZ];
        dr = CoefficientRules[Expand[Denominator[r]], epZ];
        If[Length[dr] =!= 1,
            Print["Nonmonomial Ehat p-family denominator"];
            Abort[]
        ];
        Total[Last[#] / Last[First[dr]] EhatPIntegral[First[First[dr]] - First[#]]& /@ nr]
    ];

epInverse[expr_] :=
    expr /. EhatPIntegral[indices_List] :> Times @@ MapThread[Power, {epZ, -indices}];

epFamily = Association[KeyValueMap[#1 -> epConvert[#2]&, epAverages]];

epInverseChecks = Association[KeyValueMap[#1 -> Together[epInverse[epFamily[#1]] - (#2 /. epRules
    )] === 0&, epAverages]];

epCalls = DeleteDuplicates[Cases[Total[Values[epFamily]], _EhatPIntegral, Infinity]];

epGram = {xx, xy, xl, yy, yl, ll};

epDimension = And @@ Values[Association[KeyValueMap[#1 -> Together[(#2 /. Thread[epGram ->
    lam epGram]) - lam ^ -6 #2] === 0&, epAverages]]];

epChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "BothFiveCoordinateInverseReconstructions" -> And @@ Values[epInverseChecks
    ], "RawIntegrandHomogeneousDimensionMinus12" -> epDimension, "AllDMasslessRawTraceVanishesAtD4"
     -> Together[Total[Values[epAverages]] /. D -> 4] === 0, "BothMassAndPhysicalPJetsRetained"
     -> Sort[Keys[epFamily]] === {"Mass", "Momentum"}, "NoMassOrUncontractedTensorsRemain" -> FreeQ[
    epFamily, M | Pair | Momentum | LorentzIndex | DiracGamma | epsBar]|>;

epResult = <|"Scope" -> "Actual massless bare Ehat angular p-block at fixed K before UV/IR separation or R* operation",
     "AveragedSectorsMassless" -> epAverages, "PFamilySectors" -> epFamily, "IntegralIndices" ->
     (First /@ epCalls), "DenominatorOrder" -> {"k1^2", "(k1-K)^2", "ell^2", "(ell+K)^2", "(ell+k1)^2"
    }, "FixedInvariant" -> HoldForm[K^2 == 1], "SourceMatrixWeights" -> "Local Ehat mixed-current single closed trace; canonical three tau measurement positions and all six electron orders summed; physical total18 after proven partner2 and Bose1/2",
     "PossibleMasslessIRPolesDiscarded" -> False, "UVIRSeparationComputed" -> False, "InverseReconstructionChecks"
     -> epInverseChecks, "Checks" -> epChecks, "CompleteFourLoopMatching" -> False|>;

epResultPath = FileNameJoin[{epOut, "trace_ehat_pblock_scalar.wl"}];

(* Exports: computed records *)

Put[epResult, epResultPath
    ];

Export[FileNameJoin[{epOut, "trace_ehat_pblock_scalar_checks.json"}], <|"AllPassed" -> And
    @@ Values[epChecks], "Checks" -> epChecks,    "IntegralCount" -> Length[epCalls], "CompleteFourLoopMatching" -> False|>, "RawJSON"
    ];

Print["Ehat p-block scalar checks ", Count[Values[epChecks], True], "/", Length[epChecks],
    "; integrals=", Length[epCalls]];

If[!And @@ Values[epChecks],
    Exit[3]
];
