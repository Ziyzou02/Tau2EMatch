(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* POST-COMPUTATION comparison only. This file is not called by the amplitude,
   scalarization, IBP, master-integration or run_all pipelines. *)

comparisonRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

comparisonOut = FileNameJoin[{comparisonRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

comparisonAudit = Import[FileNameJoin[{comparisonOut, "reproduction_checks.json"}], "RawJSON"
    ];

If[!And @@ Values[comparisonAudit["Checks"]],
    Print["Complete computed audit is required first"];
    Exit[2]
];

comparisonActual = Get[FileNameJoin[{comparisonOut, "analytic_result.wl"}]];

comparisonFamilies = Get[FileNameJoin[{comparisonOut, "integrated_family_sums.wl"}]];

(* Calculation *)

comparisonChecks = <|"ExternalInsertionMass" -> FullSimplify[Normal[comparisonFamilies[{"A",
     "mass"}]] - (3 Zeta[3] / 2 - 19/12)] === 0, "ExternalInsertionMomentum" -> FullSimplify[Normal[
    comparisonFamilies[{"A", "momentum"}]] - (Zeta[3] / 2 - 1/6)] === 0, "InternalInsertionMass"
     -> FullSimplify[Normal[comparisonActual["InternalMass"]] - (9 Zeta[3] / 4 - 1)] === 0, "InternalInsertionMomentum"
     -> FullSimplify[Normal[comparisonActual["InternalMomentum"]] - (Zeta[3] / 2 - 5/24)] === 0,
     "Total" -> FullSimplify[comparisonActual["a"] - (19 Zeta[3] / 4 - 71/24)] === 0|>;

(* Exports: computed records *)

Export[FileNameJoin[{comparisonOut, "literature_comparison.json"}], <|"Stage" -> "Only after all computed diagrams and independent audits are complete",
     "Reference" -> "Ema:2022wxd, arXiv:2207.01679, Eq. (6)", "ReferenceURL" -> "https://arxiv.org/pdf/2207.01679v1",
     "Checks" -> comparisonChecks, "AllPassed" -> And @@ Values[comparisonChecks], "KnownCoefficientWasNotCalculationInput"
     -> True|>, "RawJSON"];

Print["Post-computation literature comparison: ", comparisonChecks];

If[!And @@ Values[comparisonChecks],
    Exit[3]
];
