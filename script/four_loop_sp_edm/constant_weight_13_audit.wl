(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independently integrate the actual new internal 1+3 records with their
   source bubble replaced by a unit weight. This checks routing, phase and
   matching normalization without reading old integrated family outputs. *)

ClearAll["Global`*"];

weightRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

weightOut = FileNameJoin[{weightRoot, "numer_out", "four_loop_sp_edm"}];

weightOldOut = FileNameJoin[{weightRoot, "numer_out", "three_loop_tau_edm"}];

weightVendor = FileNameJoin[{weightRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source"}];

$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{weightVendor, "LiteRed2026.m"}]];
$LiteRedToDo = False;

(* Calculation *)

LiteRed`$LiteRedMonitor = False;

SetDim[d];
Declare[{l, k1, k2}, Vector, {d}, Number];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{weightOldOut, "litered_basis", "edmVac"}]];
ExecuteDefinitions[edmVac];

Get[FileNameJoin[{weightRoot, "script", "three_loop_tau_edm", "master_integrals.wl"}]];

weightData = Get[FileNameJoin[{weightOut, "vacuum_13_family.wl"}]];

(* Calculation *)

weightInputRecords = weightData["InternalRecords"];

weightBubbleCheck = And @@ Flatten[Table[Take[ind, -4] === {1, 1, 0, 0}, {record, weightInputRecords
    }, {ind, record["FourLoopIndices"]}]];

If[!weightBubbleCheck,
    Print["Source bubble is not unit powered."];
    Exit[2]
];

weightInput =
    Table[
        weightKernel = Expand[record["FourLoopIntegralSum"] / weightData["BareSourcePrefactor"
            ]];
        weightKernel = weightKernel /. FourLoop`ThreeLoopEDMAmplitude`M -> 1 /. FourLoop`FourLoopSPWeighted`eOS
             -> 1 /. D -> d;
        weightKernel /. FourLoop`FourLoopSPVacuum`Integral[ind_List] :> Apply[j, Prepend[Take[
            ind, 6], edmVac]],
        {record, weightInputRecords}
    ];

weightTemporary = CreateDirectory[];

weightTemporaryParts = FileNameSplit[ExpandFileName[weightTemporary]];

weightTempRootParts = FileNameSplit[ExpandFileName[$TemporaryDirectory]];

If[Length[weightTemporaryParts] <= Length[weightTempRootParts] || Take[weightTemporaryParts,
     Length[weightTempRootParts]] =!= weightTempRootParts,
    Exit[9]
];

SetOptions[IBPReduce, Directory -> weightTemporary];

weightElapsed = AbsoluteTiming[weightReduced = IBPReduce[weightInput]][[1]];

weightMatchingFactors =
    (
            If[#["Sector"] === "mass",
                    -1/32,
                    -1/16
                ] #["IntegralMultiplicity"]&
        ) /@ weightInputRecords;

weightTotal = Collectj[weightMatchingFactors . weightReduced, Together];

weightMIs = MIs[edmVac];

weightRemaining = DeleteDuplicates[Cases[weightTotal, _j, Infinity]];

weightCoefficients = Together[Coefficient[weightTotal, #] /. d -> 4 - 2 weightEps]& /@ weightMIs;

weightDepth =
    Max[
        0,
        Sequence @@
            (
                If[# === 0,
                        0,
                        Exponent[Denominator[#], weightEps, Min] - Exponent[Numerator[#], weightEps,
                             Min]
                    ]& /@ weightCoefficients
            )
    ];

weightMasterExact = {I FourLoop`ThreeLoopEDMMasters`TadpoleProductExact[1, weightEps], -I FourLoop`ThreeLoopEDMMasters`BasketballExact[
    1, weightEps]};

weightMasterSeries = {I FourLoop`ThreeLoopEDMMasters`MasterSeries["TadpoleProduct", weightEps,
     weightDepth, 0], -I FourLoop`ThreeLoopEDMMasters`MasterSeries["Basketball", weightEps, weightDepth,
     0]};

weightSeries = FullSimplify[Series[weightCoefficients . weightMasterSeries, {weightEps, 0,
    0}]];

weightFinite = FullSimplify[SeriesCoefficient[weightSeries, 0]];

weightPoleFree = And @@ Table[FullSimplify[SeriesCoefficient[weightSeries, n]] === 0, {n, -
    6, -1}];

weightRecords = MapThread[<|"ID" -> #1["ID"], "Sector" -> #1["Sector"], "IntegralMultiplicity"
     -> #1["IntegralMultiplicity"], "OriginalIDsRepresented" -> #1["OriginalIDsRepresented"], "ActualSourceBubbleRemovedInput"
     -> #2, "NewlyReducedExactD" -> #3, "MatchingFactorWithMultiplicity" -> #4|>&, {weightInputRecords,
     weightInput, weightReduced, weightMatchingFactors}];

(* Benchmark comparison is made only after saving the actual recalculation. *)

weightResults = <|"Scope" -> "New18internal source records with a unit source weight, independently reduced and integrated",
     "NoOldIntegratedFamilyOutputAsInput" -> True, "Records" -> weightRecords, "TotalExactDMatchingKernel"
     -> weightTotal, "ExactGammaTotalAtUnitScale" -> Exp[3 EulerGamma weightEps] weightCoefficients
     . weightMasterExact, "EpsilonSeries" -> weightSeries, "FiniteInternalCoefficient" -> weightFinite,
     "MaximumRequiredMasterDepth" -> weightDepth, "IndependentReductionSeconds" -> weightElapsed|>;

(* Exports: computed records *)

Put[weightResults, FileNameJoin[{weightOut, "constant_weight_13_audit.wl"}]];

(* Imports: packages and retained inputs *)

weightBenchmark = Get[FileNameJoin[{weightOldOut, "analytic_result.wl"}]];

(* Calculation *)

weightExpected = Normal[weightBenchmark["InternalMass"] + weightBenchmark["InternalMomentum"
    ]];

weightChecks = <|"All18ActualNewRecords" -> Length[weightRecords] === 18, "AllBubblePowersRemovedExactly"
     -> weightBubbleCheck, "OnlyKnownOldMastersRemain" -> SubsetQ[weightMIs, weightRemaining],
    "AllCouplingsAndMassStripped" -> FreeQ[weightTotal, FourLoop`ThreeLoopEDMAmplitude`M | FourLoop`FourLoopSPWeighted`eOS
     | FourLoop`FourLoopSPWeighted`cSP], "TotalPolesCancel" -> weightPoleFree, "PostCalculationInternalC3Check"
     -> FullSimplify[weightFinite - weightExpected] === 0, "ResultReal" -> FreeQ[weightFinite,
    _Complex]|>;

(* Exports: computed records *)

Export[FileNameJoin[{weightOut, "constant_weight_13_checks.json"}], <|"Scope" -> weightResults[
    "Scope"], "IndependentReductionSeconds" -> weightElapsed, "ActualNewRecordCount" -> Length[
    weightRecords], "MaximumRequiredMasterDepth" -> weightDepth, "FiniteInternalCoefficient" ->
     ToString[weightFinite, InputForm], "PostCalculationExpected" -> ToString[weightExpected, InputForm
    ], "Checks" -> weightChecks, "AllPassed" -> And @@ Values[weightChecks]|>, "RawJSON"];

DeleteDirectory[weightTemporary, DeleteContents -> True];

Print["Constant-weight internal transfer: ", weightFinite, "; checks ", weightChecks];

If[!And @@ Values[weightChecks],
    Exit[4]
];
