(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact massless Ehat p-block reduction in the independently solved
   five-coordinate Gamma propagator family. No FeynCalc kernel loaded. *)

ClearAll["Global`*"];

ebRoot = Nest[DirectoryName, $InputFileName, 4];
ebOut = FileNameJoin[{ebRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

ebInputPath = FileNameJoin[{ebOut, "trace_ehat_pblock_scalar.wl"}];

(* Imports: packages and retained inputs *)

ebData = Get[ebInputPath
    ];

(* Calculation *)

ebVendor = FileNameJoin[{ebRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[ebVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k, K}, Vector, {d}, Number];
sp[K] = 1;

ebBasis = FileNameJoin[{ebOut, "trace_33_pblock_basis", "hv33Prop"}];

(* Imports: packages and retained inputs *)

Get[ebBasis];
ExecuteDefinitions[
    hv33Prop];

(* Calculation *)

ebTemp = FileNameJoin[{ebRoot, ".tmp_bmhv_ehat_pblock_ibp"}];
If[!DirectoryQ[ebTemp],
    CreateDirectory[ebTemp]
];

ebRootParts = FileNameSplit[ExpandFileName[ebRoot]];
ebTempParts = FileNameSplit[ExpandFileName[
    ebTemp]];

If[Length[ebTempParts] <= Length[ebRootParts] || Take[ebTempParts, Length[ebRootParts]] =!=
     ebRootParts,
    Exit[4]
];

SetOptions[IBPReduce, Directory -> ebTemp];

ebReduced =
    Association @
        Table[
            ebStart = AbsoluteTime[];
            ebInput = ebData["PFamilySectors"][sector] /. D -> d /. EhatPIntegral[indices_List
                ] :> Apply[j, Prepend[indices, hv33Prop]];
            ebResult = TimeConstrained[IBPReduce[ebInput], 600, $Aborted];
            If[MemberQ[{$Failed, $Aborted}, ebResult],
                Print["Ehat p-block reduction failed ", sector];
                Exit[5]
            ];
            Print["Ehat p-block IBP ", sector, " seconds=", AbsoluteTime[] - ebStart];
            sector -> Together[ebResult],
            {sector, {"Mass", "Momentum"}}
        ];

ebCalls = DeleteDuplicates[Cases[Total[Values[ebReduced]], _j, Infinity]];

ebChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "CleanNoFeynCalcKernel"
    -> !MemberQ[$Packages, "FeynCalc`"], "ScalarConversionChecksPassed" -> And @@ Values[ebData[
    "Checks"]], "BothPhysicalLightJetsReduced" -> Sort[Keys[ebReduced]] === {"Mass", "Momentum"
    }, "OnlyDiscoveredMastersRemain" -> SubsetQ[MIs[hv33Prop], ebCalls], "NoFailedMarker" -> FreeQ[
    ebReduced, $Failed | $Aborted]|>;

ebResult = <|"Scope" -> "Actually reduced massless bare Ehat p-block; UV and IR poles not yet separated",
     "ReducedSectors" -> ebReduced, "CombinedReduced" -> Together[ebReduced["Mass"] + 2 ebReduced[
    "Momentum"]], "RemainingMasters" -> ebCalls, "Checks" -> ebChecks, "UVIRSeparationComputed"
     -> False, "CompleteFourLoopMatching" -> False|>;

ebResultPath = FileNameJoin[{ebOut, "trace_ehat_pblock_ibp.wl"}];

(* Exports: computed records *)

Put[ebResult, ebResultPath
    ];

Export[FileNameJoin[{ebOut, "trace_ehat_pblock_ibp_checks.json"}], <|"AllPassed" -> And @@
    Values[ebChecks], "Checks" -> ebChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"
    ];

Print["Ehat p-block IBP checks ", Count[Values[ebChecks], True], "/", Length[ebChecks]];

If[!And @@ Values[ebChecks],
    Exit[6]
];
