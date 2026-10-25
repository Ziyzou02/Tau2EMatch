(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* New analytic-index LiteRed basis: the h² denominator is first and has
   an independent power shift rho. Integer old-sector rules are not used.
   Stages init/solve/reduce are independently resumable and bounded. *)

ClearAll["Global`*"];

siRoot = Nest[DirectoryName, $InputFileName, 4];

siOut = FileNameJoin[{siRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

siVendor = FileNameJoin[{siRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

siScalarPath = FileNameJoin[{siOut, "trace_ehat_scalar_results.wl"}];

(* Imports: packages and retained inputs *)

siScalar = Get[siScalarPath];

(* Calculation *)

siMasterPath = FileNameJoin[{siOut, "evan13_shifted_masters.wl"}];

(* Imports: packages and retained inputs *)

siCandidates = Get[siMasterPath];

Get[siVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k1, k2}, Vector, {d, rho}, Number];

siDirectory = FileNameJoin[{siOut, "evan13_shifted_basis"}];

If[!DirectoryQ[siDirectory],
    CreateDirectory[siDirectory]
];

siBasisPath = FileNameJoin[{siDirectory, "evan15Shift"}];

siStage = Replace[Environment["BMHV_EVAN13_SHIFT_STAGE"], Except[_String] -> "init"];

siPermutation = {3, 1, 2, 4, 5, 6};
siInverse = Ordering[siPermutation];

siTargetCalls = DeleteDuplicates[Cases[Total[Values[siScalar["VacuumSectors"]]], EhatIntegral[
    a_List] :> a, Infinity]];

siInputs = Association @ Table[sector -> (siScalar["VacuumSectors"][sector] /. {D -> d, M ->
     1} /. EhatIntegral[a_List] :> Apply[j, Prepend[a[[siPermutation]], evan15Shift]]), {sector,
     {"Mass", "Momentum"}}];

siInverseChecks = Association @ Table[sector -> TrueQ[Together[(siInputs[sector] /. j[evan15Shift,
     a__Integer] :> EhatIntegral[{a}[[siInverse]]]) - (siScalar["VacuumSectors"][sector] /. {D
    -> d, M -> 1})] === 0], {sector, {"Mass", "Momentum"}}];

If[siStage === "init" || !FileExistsQ[siBasisPath],
    NewDsBasis[evan15Shift, {sp[k1 + k2], sp[k1], sp[k2], sp[l] - 1, sp[l + k1] - 1, sp[l +
         k1 + k2] - 1}, {l, k1, k2}, PowerShifts -> {rho, 0, 0, 0, 0, 0}, Directory -> siDirectory,
         GenerateIBP -> True, AnalyzeSectors -> True, FindSymmetries -> True];
    DiskSave[evan15Shift],

    (* Imports: packages and retained inputs *)

    Get[siBasisPath];
    ExecuteDefinitions[evan15Shift]
];

siRequiredSectors = DeleteDuplicates[jSector[Apply[j, Prepend[#[[siPermutation]], evan15Shift
    ]]]& /@ siTargetCalls];

siIndependentSeed = {2, 1, 1, 2, 1, 1};

siIBPSeed = IBP[evan15Shift, Sequence @@ siIndependentSeed];

siChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "NoFeynCalcKernelPollution"
     -> !MemberQ[$Packages, "FeynCalc`"], "BothActualScalarInputsInverseReconstructed" -> And @@
     Values[siInverseChecks], "All438ActualTargetsRetained" -> Length[siTargetCalls] === 438, "ActualPowerShiftRhoIndependentOfDimension"
     -> PowerShifts[evan15Shift] === {rho, 0, 0, 0, 0, 0} && rho =!= d, "ShiftedHFirstDenominator"
     -> Ds[evan15Shift][[1]] === sp[k1 + k2], "NineIBPIdentitiesGenerated" -> Length[siIBPSeed]
     === 9, "IBPContainsActualAnalyticShift" -> !FreeQ[siIBPSeed, rho], "AnalyticShiftRetainedAtIntegerHIndexZero"
     -> !FreeQ[IBP[evan15Shift, 0, 0, 0, 1, 1, 1], rho] && !MemberQ[ZeroSectors[evan15Shift], js[
    evan15Shift, 0, 0, 0, 1, 1, 1]]|>;

siTargetResult = <|"Scope" -> "Actual raw Ehat vacuum targets reordered for a new analytic-index h² family",
     "ReorderedDenominators" -> Ds[evan15Shift], "PowerShifts" -> PowerShifts[evan15Shift], "IndexPermutationOldToNew"
     -> siPermutation, "InversePermutation" -> siInverse, "TargetCount" -> Length[siTargetCalls
    ], "RequiredSectors" -> siRequiredSectors, "UniqueSectors" -> UniqueSectors[evan15Shift], "Inputs"
     -> siInputs, "ShiftedSectorConvention" -> "The sign sector records the INTEGER part of the analytic index. Integer n_h=0 still means total exponentrho, not a pinch. Actual LiteRed AnalyzeSectors uses BitOr(nonzeroShiftFlags,integerSector) to test zero sectors; the h line is therefore retained even for sector flag0.",
     "IndependentSeed" -> siIndependentSeed, "NineActualShiftedSeedIBPs" -> siIBPSeed, "InverseReconstructionChecks"
     -> siInverseChecks, "CandidateMastersOnly" -> siCandidates, "CompleteShiftedMasterListEstablished"
     -> False, "Checks" -> siChecks, "AllPassed" -> And @@ Values[siChecks],    "BasisFile" -> siBasisPath|>;

(* Exports: computed records *)

Put[siTargetResult, FileNameJoin[{siOut, "evan13_shifted_targets.wl"}]];

Export[FileNameJoin[{siOut, "evan13_shifted_targets_checks.json"}], <|"Scope" -> siTargetResult[
    "Scope"], "Checks" -> siChecks, "AllPassed" -> And @@ Values[siChecks],   
      "CompleteShiftedMasterListEstablished"
     -> False|>, "RawJSON"];

Print["EVAN13_SHIFTED_TARGET_CHECKS=", siChecks];

Print["EVAN13_SHIFTED_UNIQUE_SECTORS=", UniqueSectors[evan15Shift]];

If[!TrueQ[And @@ Values[siChecks]],
    Exit[3]
];

(* Calculation *)

If[siStage === "init",
    Exit[0]
];

siLogPath = FileNameJoin[{siOut, "evan13_shifted_sector_outcomes.wl"}];

siLog =
    If[FileExistsQ[siLogPath],

        (* Imports: packages and retained inputs *)

        Get[siLogPath],
        {}
    ];

If[siStage === "solve",
    Do[

        (* Calculation *)

        If[AnyTrue[siLog, #1["Sector"] === sector && #1["Outcome"] === "ReturnedRulesOrMasters"&
            ],
            Continue[]
        ];
        Print["EVAN13_SHIFTED_SOLVE ", sector];
        siStart = AbsoluteTime[];
        siResult = TimeConstrained[SolvejSector[sector, TimeConstrained -> 60, MaxDepth ->
            4, DiskSave -> True], 120, $Aborted];
        siOutcome =
            Which[
                siResult === $Failed,
                    "InnerSolveFailedOrTimedOut",
                siResult === $Aborted,
                    "OuterTimeLimit",
                True,
                    "ReturnedRulesOrMasters"
            ];
        AppendTo[siLog, <|"Sector" -> sector, "Seconds" -> AbsoluteTime[] - siStart, "Outcome"
             -> siOutcome, "ActualReturn" -> siResult, "InnerTimeLimitSeconds" -> 60, "OuterTimeLimitSeconds"
             -> 120|>];

        (* Exports: computed records *)

        Put[siLog, siLogPath];
        DiskSave[evan15Shift];
        Export[
            FileNameJoin[{siOut, "evan13_shifted_sector_outcomes.json"}],
            Map[
                Function[row,
                    Join[KeyDrop[row, {"Sector", "ActualReturn"}], <|"Sector" -> ToString[row[
                        "Sector"], InputForm], "ActualReturn" -> ToString[row["ActualReturn"], InputForm]|>]
                ],
                siLog
            ],
            "RawJSON"
        ];
        Print["EVAN13_SHIFTED_OUTCOME ", Last[siLog]];,
        {sector, UniqueSectors[evan15Shift]}
    ];

    (* Exports: computed records *)

    Put[MIs[evan15Shift], FileNameJoin[{siOut, "evan13_shifted_candidate_ibp_masters.wl"}]]
        ;
    Exit[0]
];

If[siStage === "reduce",

    (* Calculation *)

    siReduced =
        Association @
            Table[
                Print["EVAN13_SHIFTED_REDUCE ", sector];
                siStart = AbsoluteTime[];
                siValue = TimeConstrained[IBPReduce[siInputs[sector], Directory -> siDirectory
                    ], 600, $Aborted];

                (* Exports: computed records *)

                Put[siValue, FileNameJoin[{siOut, "evan13_shifted_" <> ToLowerCase[sector]
                    <> "_reduced.wl"}]];
                Print["EVAN13_SHIFTED_REDUCTION_SECONDS ", sector, " ", AbsoluteTime[] - siStart
                    ];
                sector -> siValue,
                {sector, {"Mass", "Momentum"}}
            ];
    siRemaining = DeleteDuplicates[Cases[Total[Values[siReduced]], _j, Infinity]];

    (* Exports: computed records *)

    Put[<|"ReducedSectors" -> siReduced, "RemainingIntegralCalls" -> siRemaining, "DeclaredIBPMasters"
         -> MIs[evan15Shift], "SectorOutcomes" -> siLog, "FullReductionValidated" -> False, "CompleteFourLoopMatching"
         -> False|>, FileNameJoin[{siOut, "evan13_shifted_ibp_results.wl"
        }]];
    Print["EVAN13_SHIFTED_REMAINING ", siRemaining]
];
