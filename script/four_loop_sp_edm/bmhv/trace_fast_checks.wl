(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Exact comparison of determinant expansion and antisymmetric substitution. *)

ClearAll["Global`*"];

(* Calculation *)

tfRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

tfSrc = FileNameJoin[{tfRoot, "script", "four_loop_sp_edm", "bmhv"}];

tfOut = FileNameJoin[{tfRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

tfCurrentPath = FileNameJoin[{tfOut, "trace_projected33.wl"}];

tfReferencePath = FileNameJoin[{tfOut, "trace_projected33_expanded_reference.wl"}];

(* Imports: packages and retained inputs *)

tfCurrent = Get[tfCurrentPath];
tfReference = Get[tfReferencePath];

(* Calculation *)

tfChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ExactMassProjectionEqualityInSymbolicD"
     -> Together[tfCurrent["ProjectedCombinedSectors"]["Mass"] - tfReference["ProjectedCombinedSectors"
    ]["Mass"]] === 0, "ExactMomentumProjectionEqualityInSymbolicD" -> Together[tfCurrent["ProjectedCombinedSectors"
    ]["Momentum"] - tfReference["ProjectedCombinedSectors"]["Momentum"]] === 0, "ExactMassPlusTwiceMomentumEquality"
     -> Together[tfCurrent["MassPlusTwiceMomentum"] - tfReference["MassPlusTwiceMomentum"]] ===
     0, "AllSixElectronBladeRecordsIdentical" -> tfCurrent["Records"] === tfReference["Records"
    ]|>;

(* Exports: computed records *)

Export[FileNameJoin[{tfOut, "trace_fast_checks.json"}], <|"AllPassed" -> And @@ Values[tfChecks
    ], "Checks" -> tfChecks,    "ObservedStageSeconds" ->
    <|"ExpandedMass" -> 48.0301713, "ExpandedMomentum" -> 1001.4462959, "IndexSubstitutionMass"
     -> 13.7283015, "IndexSubstitutionMomentum" -> 342.7963294|>, "CompleteFourLoopMatching" ->
     False|>, "RawJSON"];

Print["BMHV exact fast projection audit: ", tfChecks];

If[!And @@ Values[tfChecks],
    Exit[2]
];
