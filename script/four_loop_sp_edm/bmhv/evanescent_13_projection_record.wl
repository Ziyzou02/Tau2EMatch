(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Read-only coverage diagnostic for the actual corrected projection.
   This writer does not rerun or relabel the numerator calculation. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

p13Root = Nest[DirectoryName, $InputFileName, 4];

p13Out = FileNameJoin[{p13Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

p13Source = FileNameJoin[{p13Root, "script", "four_loop_sp_edm", "bmhv", "evanescent_13.wl"
    }];

p13ResultPath = FileNameJoin[{p13Out, "evan13_projected.wl"}];

(* Imports: packages and retained inputs *)

p13Data = Get[p13ResultPath];

p13Subloop = Get[FileNameJoin[{p13Out, "evan13_subloop.wl"}]];

(* Calculation *)

p13ExpectedDelta[order_] :=
    If[order === {1, 2},
        M^2 - A (1 - A) xx - B (1 - B) yy - 2 B (1 - A) zz,
        M^2 - A (1 - A) yy - B (1 - B) xx - 2 B (1 - A) zz
    ];

p13Projected = Flatten[Lookup[p13Data["Records"], {"ProjectedLinearNumerator", "ProjectedLinearDenominator"
    }]];

p13Checks = <|"WriterNoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  
        "AllSixTauPhotonOrdersPresent" -> Sort[Lookup[p13Subloop["SixOrderLinearQRankFiveRecords"
    ], "PhotonOrder"]] === Sort[Permutations[{0, 1, 2}]], "AllSixElectronOrdersPresent" -> Sort[
    Lookup[p13Data["ElectronGradeRecords"], "Order"]] === Permutations[Range[3]], "TwoOtherPhotonOrderGroupsPresent"
     -> Sort[Lookup[p13Data["Records"], "OtherOrder"]] === {{1, 2}, {2, 1}}, "CorrectPhysicalMomentumTriangleDeltas"
     -> And @@ Map[Together[#["TriangleDelta"] - p13ExpectedDelta[#["OtherOrder"]]] === 0&, p13Data[
    "Records"]], "AllFourProjectedNumeratorAndDenominatorKernelsPresent" -> Length[p13Projected
    ] === 4, "NoUnevaluatedDiracTracesOrGammaMatrices" -> FreeQ[p13Projected, _DiracTrace | _DiracGamma
    ], "NoFreeLorentzIndices" -> FreeQ[p13Projected, _LorentzIndex]|>;

p13Record = <|"Scope" -> "Actual corrected bare leading BMHV Gamma15 mass-plus-twice-p projection; no outer integration or evanescent forest subtraction is claimed",
     "Checks" -> p13Checks, "AllPassed" -> And @@ Values[p13Checks],     "ActualPhysicsSource" -> p13Source,   
     
     "DiscardedFirstMappingUsed" -> False, "CompleteEvanescent13FiniteFeedback" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Export[FileNameJoin[{p13Out, "evan13_projected_checks.json"}], p13Record, "RawJSON"];

Print["EVAN13_PROJECTION_RECORD_CHECKS=", p13Checks];

If[!TrueQ[And @@ Values[p13Checks]],
    Exit[2]
];
