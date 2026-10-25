(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Clean pinned LiteRed kernel for the five-coordinate massless propagator
   block. No master count or value is supplied to the sector solver. *)

ClearAll["Global`*"];

ciRoot = Nest[DirectoryName, $InputFileName, 4];

ciOut = FileNameJoin[{ciRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

ciVendor = FileNameJoin[{ciRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[ciVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k, K}, Vector, {d}, Number];
sp[K] = 1;

ciBasisDirectory = FileNameJoin[{ciOut, "trace_33_pblock_basis"}];

ciBasisPath = FileNameJoin[{ciBasisDirectory, "hv33Prop"}];

If[FileExistsQ[ciBasisPath],

    (* Imports: packages and retained inputs *)

    Get[ciBasisPath];
    ExecuteDefinitions[hv33Prop],
    If[!DirectoryQ[ciBasisDirectory],
        CreateDirectory[ciBasisDirectory]
    ];
    NewDsBasis[hv33Prop, {sp[k], sp[k - K], sp[l], sp[l + K], sp[l + k]}, {l, k}, Directory
         -> ciBasisDirectory, GenerateIBP -> True, AnalyzeSectors -> True, FindSymmetries -> True];

    DiskSave[hv33Prop]
];

ciRecords = {};

Do[

    (* Calculation *)

    ciStart = AbsoluteTime[];
    Print["Γ33 p-block solving ", sector];
    ciResult = TimeConstrained[SolvejSector[sector, TimeConstrained -> 300, MaxDepth -> 4,
        DiskSave -> True, DiskRecover -> True, Fermatica`UseFermat -> False], 330, $Aborted];
    AppendTo[ciRecords, <|"Sector" -> ToString[sector, InputForm], "Seconds" -> AbsoluteTime[
        ] - ciStart, "Result" -> ToString[ciResult, InputForm], "Succeeded" -> IntegerQ[ciResult] &&
         ciResult >= 0|>];
    DiskSave[hv33Prop];

    (* Exports: computed records *)

    Export[FileNameJoin[{ciOut, "trace_33_pblock_ibp_progress.json"}], ciRecords, "RawJSON"
        ];
    Print["Γ33 p-block sector result: ", ciResult],
    {sector, UniqueSectors[hv33Prop]}
];

ciBasisChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "CleanNoFeynCalcKernel"
     -> !MemberQ[$Packages, "FeynCalc`"], "TwoLoopMasslessPropagatorBlock" -> Length[LMs[hv33Prop
    ]] === 2 && Length[Ds[hv33Prop]] === 5, "ExternalVirtualityFixedToOne" -> sp[K] === 1, "AllActualSectorSearchesSucceeded"
     -> And @@ Lookup[ciRecords, "Succeeded"]|>;

ciBasisResult = <|"Scope" -> "Actual five-coordinate massless propagator IBP basis; not an evaluated four-loop coefficient",
     "DenominatorOrder" -> {"k^2", "(k-K)^2", "ell^2", "(ell+K)^2", "(ell+k)^2"}, "UniqueSectors"
     -> UniqueSectors[hv33Prop], "MasterIntegrals" -> MIs[hv33Prop], "SectorSolveRecords" -> ciRecords,
     "Checks" -> ciBasisChecks|>;

ciBasisResultPath = FileNameJoin[{ciOut, "trace_33_pblock_ibp_basis.wl"}];

(* Exports: computed records *)

Put[ciBasisResult,
     ciBasisResultPath];

Export[FileNameJoin[{ciOut, "trace_33_pblock_ibp_basis_checks.json"}], <|"AllPassed" -> And
     @@ Values[ciBasisChecks], "Checks" -> ciBasisChecks  |>, "RawJSON"
    ];

If[!And @@ Values[ciBasisChecks],
    Exit[3]
];

(* Calculation *)

If[Environment["BMHV_PBLOCK_IBP_STAGE"] =!= "reduce",
    Exit[0]
];

ciPrefix =

    (* Calculation *)

    If[Environment["BMHV_PBLOCK_IBP_INPUT"] === "fast",
        "trace_33_pblock_fast",
        "trace_33_pblock"
    ];

ciScalarPath = FileNameJoin[{ciOut, ciPrefix <> "_scalar.wl"}];

(* Imports: packages and retained inputs *)

ciScalar = Get[ciScalarPath
    ];

(* Calculation *)

ciTemp = FileNameJoin[{ciRoot, ".tmp_bmhv_33_pblock_ibp"}];
If[!DirectoryQ[ciTemp],
    CreateDirectory[ciTemp]
];

ciRootParts = FileNameSplit[ExpandFileName[ciRoot]];
ciTempParts = FileNameSplit[ExpandFileName[
    ciTemp]];

If[Length[ciTempParts] <= Length[ciRootParts] || Take[ciTempParts, Length[ciRootParts]] =!=
     ciRootParts,
    Exit[4]
];

SetOptions[IBPReduce, Directory -> ciTemp];

ciReduced =
    Association @
        Table[
            ciStart = AbsoluteTime[];
            ciInput = ciScalar["PFamilySectors"][sector] /. D -> d /. HV33PIntegral[indices_List
                ] :> Apply[j, Prepend[indices, hv33Prop]];
            ciResult = TimeConstrained[IBPReduce[ciInput], 600, $Aborted];
            If[MemberQ[{$Failed, $Aborted}, ciResult],
                Print["p-block reduction failed ", sector];
                Exit[5]
            ];
            Print["Γ33 p-block IBP ", sector, " seconds=", AbsoluteTime[] - ciStart];
            sector -> Together[ciResult],
            {sector, {"Mass", "Momentum"}}
        ];

ciCalls = DeleteDuplicates[Cases[Total[Values[ciReduced]], _j, Infinity]];

ciChecks = Join[ciBasisChecks, <|"BothPhysicalLightJetsReduced" -> Sort[Keys[ciReduced]] ===
     {"Mass", "Momentum"}, "OnlyDiscoveredMastersRemain" -> SubsetQ[MIs[hv33Prop], ciCalls], "NoFailedMarker"
     -> FreeQ[ciReduced, $Failed | $Aborted]|>];

ciData = <|"Scope" -> "Actual all-D raw Γ33 p-block reduced to independently discovered massless propagator masters",
     "ReducedSectors" -> ciReduced, "CombinedReduced" -> Together[ciReduced["Mass"] + 2 ciReduced[
    "Momentum"]], "RemainingMasters" -> ciCalls, "Checks" -> ciChecks, "CompleteFourLoopMatching"
     -> False|>;

ciResultPath = FileNameJoin[{ciOut, ciPrefix <> "_ibp.wl"}];

(* Exports: computed records *)

Put[ciData, ciResultPath];

Export[FileNameJoin[{ciOut, ciPrefix <> "_ibp_checks.json"}], <|"AllPassed" -> And @@ Values[
    ciChecks], "Checks" -> ciChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Γ33 p-block IBP masters: ", ciCalls];
If[!And @@ Values[ciChecks],
    Exit[6]
];
