(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Compact finite-4D summary of the explicitly conditional sewn 2+2 kernel.
   This postprocessing does not establish its outer pole/evanescent audit. *)

summaryRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

summaryOut = FileNameJoin[{summaryRoot, "numer_out", "four_loop_sp_edm"}];

(* Imports: packages and retained inputs *)

summaryData = Get[FileNameJoin[{summaryOut, "sewn_22_scalar.wl"}]];

(* Calculation *)

summaryTable = Map[Together[(#["Mass"] + 2 #["Momentum"]) / I /. D -> 4]&, summaryData["KernelCoefficientTable"
    ]];

summaryResult = <|"Scope" -> "Finite-4D scalar kernel coefficients for Cm+2Cp, with the universal I removed; complete matching status remains conditional",
     "LightSectorCombination" -> HoldForm[Cm + 2 Cp], "CoefficientTable" -> summaryTable, "NoOuterIntegralEvaluated"
     -> True|>;

(* Exports: computed records *)

Put[summaryResult, FileNameJoin[{summaryOut, "sewn_22_finite4_kernel.wl"}]];

(* Calculation *)

summaryPort3 = KeyTake[summaryTable, {"FP[3]*SS[3]", "F1[3]*PS[3]", "F2[3]*PS[3]"}];

summaryChecks = <|"All9KernelProductsRetained" -> Length[summaryTable] === 9, "Port3Photon1Photon2ExchangeSymmetry"
     -> And @@ (Together[(# /. {x -> y, y -> x}) - #] === 0& /@ Values[summaryPort3])|>;

(* Exports: computed records *)

Export[FileNameJoin[{summaryOut, "sewn_22_finite4_checks.json"}], <|"Scope" -> summaryResult[
    "Scope"], "Checks" -> summaryChecks, "AllPassed" -> And @@ Values[summaryChecks]|>, "RawJSON"];

Print["Finite-4D 22 kernel port 3: ", summaryPort3];

Print["Finite-4D summary checks: ", summaryChecks];

If[!And @@ Values[summaryChecks],
    Exit[1]
];
