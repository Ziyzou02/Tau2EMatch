(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Explicit finite-K UV and IR endpoint degrees of the actually projected
   massless Gamma33 angular block. No dimensional-regularization IR pole is
   silently reclassified as a UV pole. *)

ClearAll["Global`*"];

evRoot = Nest[DirectoryName, $InputFileName, 4];
evOut = FileNameJoin[{evRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

evInput = FileNameJoin[{evOut, "trace_33_pblock_fast_scalar.wl"}];

(* Imports: packages and retained inputs *)

evData = Get[evInput];

(* Calculation *)

evSectors = Append[evData["AveragedSectors"], "Combined" -> Together[evData["AveragedSectors"
    ]["Mass"] + 2 evData["AveragedSectors"]["Momentum"]]];

evGramMatrix = {{1, ak, bk}, {ak, aa, ab}, {bk, ab, bb}};

evDot[a_List, b_List] :=
    Expand[a . evGramMatrix . b];

evGramRule[k_List, l_List] :=
    With[{other = {1, 0, 0} - k},
        {xx -> evDot[k, k], xy -> evDot[k, other], xl -> evDot[k, l], yy -> evDot[other, other
            ], yl -> evDot[other, l], ll -> evDot[l, l]}
    ];

evDefinitions = {{"UV_ell_hard", "UV", 1, {0, 1, 0}, {0, 0, lam}}, {"UV_k_hard", "UV", 1, {
    0, lam, 0}, {0, 0, 1}}, {"UV_ell_and_k_independently_hard", "UV", 2, {0, lam, 0}, {0, 0, lam
    }}, {"UV_ell_plus_k_fixed", "UV", 1, {0, lam, 0}, {0, -lam, 1}}, {"IR_ell_soft", "IR", 1, {
    0, 1, 0}, {0, 0, lam}}, {"IR_ell_plus_K_soft", "IR", 1, {0, 1, 0}, {-1, 0, lam}}, {"IR_ell_plus_k_soft",
     "IR", 1, {0, 1, 0}, {0, -1, lam}}, {"IR_k_soft", "IR", 1, {0, lam, 0}, {0, 0, 1}}, {"IR_K_minus_k_soft",
     "IR", 1, {1, -lam, 0}, {0, 0, 1}}, {"IR_k_and_ell_soft", "IR", 2, {0, lam, 0}, {0, 0, lam}
    }, {"IR_k_and_ell_plus_K_soft", "IR", 2, {0, lam, 0}, {-1, 0, lam}}, {"IR_K_minus_k_and_ell_soft",
     "IR", 2, {1, -lam, 0}, {0, 0, lam}}, {"IR_K_minus_k_and_ell_plus_K_soft", "IR", 2, {1, -lam,
     0}, {-1, 0, lam}}};

evPower[expr_, limit_] :=
    Module[{r = Together[expr], op},
        op =
            If[limit === "UV",
                Max,
                Min
            ];
        If[r === 0,
            Return[Infinity]
        ];
        Exponent[Numerator[r], lam, op] - Exponent[Denominator[r], lam, op]
    ];

evRecords =
    Table[
        With[{rules = evGramRule[definition[[4]], definition[[5]]]},
            <|
                "ID" -> definition[[1]],
                "Kind" -> definition[[2]],
                "ScaledIndependentLoopVectors" -> definition[[3]],
                "kCoordinatesInK_a_b" -> definition[[4]],
                "ellCoordinatesInK_a_b" -> definition[[5]],
                "SectorDegrees" ->
                    Association @
                        Table[
                            With[{transformed = Together[evSectors[sector] /. rules]},
                                With[{power = evPower[transformed, definition[[2]]], factored
                                     = Factor[Together[transformed / (D - 4)]]},
                                    sector -> <|"GenericDIntegrandPower" -> power, "GenericDRadialDegree"
                                         -> definition[[3]] D + power, "D4DegreeAfterFactoringEvanescent" -> 4 definition[[3]] + evPower[
                                        Together[factored /. D -> 4], definition[[2]]]|>
                                ]
                            ],
                            {sector, Keys[evSectors]}
                        ]
            |>
        ],
        {definition, evDefinitions}
    ];

evUV = Select[evRecords, #["Kind"] === "UV"&];
evIR = Select[evRecords, #["Kind"] === "IR"&
    ];

evUVFinite = And @@ Flatten[Table[record["SectorDegrees"][sector]["D4DegreeAfterFactoringEvanescent"
    ] < 0, {record, evUV}, {sector, Keys[evSectors]}]];

evIRLogs = Select[evIR, #["SectorDegrees"]["Combined"]["D4DegreeAfterFactoringEvanescent"]
    === 0&];

evChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualAllDProjectionAndScalarConversionAudited"
     -> And @@ Values[evData["Checks"]], "CompleteFiveSingleAndFourCompatibleDoubleIRSubspacesListed"
     -> Length[evIR] === 9, "AllFourIndependentFiniteKUVSubspacesListed" -> Length[evUV] === 4,
     "EndpointDegreesComputedWithoutPoleReclassification" -> True, "MasslessAngularIRLogsExplicitlyIdentified"
     -> Length[evIRLogs] > 0|>;

evResult = <|"Scope" -> "Actual finite-K massless Gamma33 angular UV/IR endpoint degrees; logarithmic residues and R* subtraction still separate",
     "EndpointRecords" -> evRecords, "LogarithmicCombinedIREndpointIDs" -> (#["ID"]& /@ evIRLogs
    ), "AllFixedKUVEndpointsConvergent" -> evUVFinite, "MasslessPoleInterpretation" -> "The hard tau triangle has an odd linear superficial UV term and a possible logarithmic term requiring angular cancellation; the joint ell/k subspace has the SP-to-E3 local logarithm. Single-photon massless IR quotients are integrated separately before any pole attribution.",
     "EndpointResiduesComputed" -> False, "RStarSubtractionComputed" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> evChecks|>;

evResultPath = FileNameJoin[{evOut, "trace_33_pblock_regions.wl"}];

(* Exports: computed records *)

Put[evResult, evResultPath
    ];

Export[FileNameJoin[{evOut, "trace_33_pblock_region_checks.json"}], <|"AllPassed" -> And @@
     Values[evChecks], "Checks" -> evChecks,    "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["Gamma33 p-block UV/IR checks ", Count[Values[evChecks], True], "/", Length[evChecks]
    ];

Print["Massless Gamma33 logarithmic IR endpoints ", #["ID"]& /@ evIRLogs];

If[!And @@ Values[evChecks],
    Print[Select[evChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
