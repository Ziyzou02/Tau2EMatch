(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Scalar postprocessing of the actual four-dimensional coefficient of D-4.
   ChangeDimension makes the light trace use SP rather than SPD. Their physical
   invariant values are identified explicitly at this boundary. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

root3s = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

out3s = FileNameJoin[{root3s, "numer_out", "four_loop_sp_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{root3s, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

data3s = Get[FileNameJoin[{out3s, "rank3_22_uv_kernel.wl"}]];

sub3s = Get[FileNameJoin[{out3s, "rank3_22_subloops.wl"}]];

(* Calculation *)

k13s = FourLoop`ThreeLoopEDMAmplitude`k1;

k23s = FourLoop`ThreeLoopEDMAmplitude`k2;

rules3s = {Pair[Momentum[k13s], Momentum[k13s]] -> x, Pair[Momentum[k23s], Momentum[k23s]]
    -> y, Pair[Momentum[k13s], Momentum[k23s]] -> z, Pair[Momentum[k23s], Momentum[k13s]] -> z};

slope3s = Together[ExpandScalarProduct[data3s["D4Slope"]] /. rules3s];

ward3s = {av1 -> z av5 + y av6, av2 -> x av3 + z av4};

wardSlope3s = Together[slope3s /. ward3s];

coef3s = Association @ Table[ToString[ff, InputForm] -> Together[Coefficient[slope3s, ff]],
     {ff, {av1, av2, av3, av4, av5, av6}}];

wardCoef3s = Association @ Table[ToString[ff, InputForm] -> Together[Coefficient[wardSlope3s,
     ff]], {ff, {av3, av4, av5, av6}}];

checks3s = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "SourceKernelChecksPassed"
     -> And @@ Values[data3s["Checks"]], "PureScalarAfterDimensionBoundary" -> FreeQ[slope3s, _Pair
     | _Momentum | _LorentzIndex], "AllSixCoefficientsReconstruct" -> Together[slope3s - Total[
    MapThread[#1 #2&, {{av1, av2, av3, av4, av5, av6}, Values[coef3s]}]]] === 0, "BothWardConstraintsApplied"
     -> FreeQ[wardSlope3s, av1 | av2]|>;

results3s = <|"Scope" -> "Actual scalar D-4 slope of rank3 formal-reading-point primitive UV sewing; triangle/outer subdivergences and finite NDR conversion remain separate",
     "D4Slope" -> slope3s, "CoefficientAV1ToAV6" -> coef3s, "WardReducedD4Slope" -> wardSlope3s,
     "WardReducedCoefficientAV3ToAV6" -> wardCoef3s, "WardConstraintsAnnihilateKernel" -> wardSlope3s
     === 0, "FullD22ConversionComputed" -> False, "Checks" -> checks3s|>;

(* Exports: computed records *)

Put[results3s, FileNameJoin[{out3s, "rank3_22_uv_scalar.wl"}]];

(* Calculation *)


(* Exports: computed records *)

Export[FileNameJoin[{out3s, "rank3_22_uv_scalar_checks.json"}], <|"Checks" -> checks3s, "AllPassed"
     -> And @@ Values[checks3s], "WardConstraintsAnnihilateKernel" -> wardSlope3s === 0|>, "RawJSON"];

Print["Rank3 UV scalar checks ", checks3s];

Print["Ward reduced D4 slope: ", wardSlope3s];

If[!And @@ Values[checks3s],
    Exit[2]
];
