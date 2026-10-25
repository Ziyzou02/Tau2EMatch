(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent clean LiteRed kernel: no FeynCalc is loaded here. *)

ClearAll["Global`*"];

eiRoot = Nest[DirectoryName, $InputFileName, 4];

eiOut = FileNameJoin[{eiRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

eiInputPath = FileNameJoin[{eiOut, "trace_ehat_scalar_results.wl"}];

(* Imports: packages and retained inputs *)

eiScalar = Get[eiInputPath];

(* Calculation *)

eiVendor = FileNameJoin[{eiRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

eiBasis = FileNameJoin[{eiRoot, "numer_out", "three_loop_tau_edm", "litered_basis", "edmVac"
    }];

(* Imports: packages and retained inputs *)

Get[eiVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k1, k2}, Vector];

(* Imports: packages and retained inputs *)

Get[eiBasis];
ExecuteDefinitions[edmVac];

(* Calculation *)

eiTemp = FileNameJoin[{eiRoot, ".tmp_bmhv_ehat_ibp"}];

If[!DirectoryQ[eiTemp],
    CreateDirectory[eiTemp]
];

eiRootParts = FileNameSplit[ExpandFileName[eiRoot]];
eiTempParts = FileNameSplit[ExpandFileName[
    eiTemp]];

If[Length[eiTempParts] <= Length[eiRootParts] || Take[eiTempParts, Length[eiRootParts]] =!=
     eiRootParts,
    Print["Unsafe IBP cache directory."];
    Exit[2]
];

SetOptions[IBPReduce, Directory -> eiTemp];

eiReduced =
    Association @
        Table[
            eiStart = AbsoluteTime[];
            eiInput = eiScalar["VacuumSectors"][sector] /. {D -> d, M -> 1} /. EhatIntegral[
                a_List] :> Apply[j, Prepend[a, edmVac]];
            eiResult = TimeConstrained[IBPReduce[eiInput], 600, $Aborted];
            If[MemberQ[{$Failed, $Aborted}, eiResult],
                Print["Ehat IBP failed or timed out: ", sector];
                Exit[3]
            ];

            (* Exports: computed records *)

            Put[eiResult, FileNameJoin[{eiOut, "trace_ehat_" <> ToLowerCase[sector] <> "_reduced.wl"
                }]];
            Print["Ehat IBP ", sector, " seconds=", AbsoluteTime[] - eiStart];
            sector -> eiResult,
            {sector, {"Mass", "Momentum"}}
        ];

eiCalls = DeleteDuplicates[Cases[Total[Values[eiReduced]], _j, Infinity]];

eiKnown = MIs[edmVac];

eiChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "NoFeynCalcKernelPollution"
     -> !MemberQ[$Packages, "FeynCalc`"], "ActualPinnedLiteRedBasisLoaded" -> Length[Ds[edmVac]
    ] === 6, "BothLightJetsReduced" -> Length[eiReduced] === 2, "OnlyIndependentlyDerivedExistingMasters"
     -> SubsetQ[eiKnown, eiCalls], "NoFailedReductionMarker" -> FreeQ[eiReduced, $Failed | $Aborted
    ], "UnitMassApplied" -> FreeQ[eiReduced, M]|>;

eiResult = <|"Scope" -> "Actual raw Ehat six-denominator IBP reduction; not yet R-subtracted physical matrix",
     "ReducedSectors" -> eiReduced, "RemainingMasterIndices" -> (Rest[List @@ #]& /@ eiCalls),
    "KnownMasters" -> eiKnown, "Checks" -> eiChecks, "RSubtractedMatrixComputed" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Put[eiResult, FileNameJoin[{eiOut, "trace_ehat_ibp_results.wl"}]];

Export[FileNameJoin[{eiOut, "trace_ehat_ibp_checks.json"}], <|"AllPassed" -> And @@ Values[
    eiChecks], "Checks" -> eiChecks,    "WolframVersion" -> $Version, "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Ehat IBP checks: ", eiChecks];

If[!And @@ Values[eiChecks],
    Exit[4]
];
