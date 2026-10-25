(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Conservative bounded numerical status of the current dipole-reduced 1+3 class. *)

ClearAll["Global`*"];

(* Calculation *)

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];


(* Imports: packages and retained inputs *)

audit = Import[FileNameJoin[{out, "analytic_checks.json"}], "RawJSON"];
ast = Import[FileNameJoin[
    {out, "codegen_exact_checks.json"}], "RawJSON"];

    (* Imports: packages and retained inputs *)

    runs = Import[FileNameJoin[{out, "reference_numerical_runs.json"
    }], "RawJSON"];

    (* Calculation *)

    gauss = SelectFirst[runs, #["File"] === "stable_gauss_24_64.toml"&];
    mc = SelectFirst[
    runs, #["File"] === "stable_halton_8192_64.toml"&];
    lo = SelectFirst[runs, #["File"] === "stable_halton_8192_16.toml"&
    ];
    gb = gauss["Data"];
    mb = mc["Data"];

conversion = Get[FileNameJoin[{out, "soft_conversion.wl"}]]["ConversionCandidateValue"];

(* Calculation *)

central = gb[
    "estimate"];
    sigma = mb["standard_error"];
    error = 3/100;


checks = <|"AnalyticSubClass36ChecksPassed" -> TrueQ[audit["AllPassed"]], "ExactRational105GeneratedValuesPassed"
     -> TrueQ[ast["AllPassed"]] && ast["ExactCoefficientValuesChecked"] === 105, "TwoAlgorithmsAgreeWithinThreeRandomizedStandardErrors" -> Abs[central
     - mb["estimate"]] <= 3 sigma, "ConservativeRefinementErrorCoversB16ToB64Change" -> error >=
     Abs[central - lo["Data"]["estimate"]], "ConservativeRefinementErrorExceedsThreeMCStandardErrors"
     -> error >= 3 sigma|>;


result = <|"Scope" -> "Finite nativeD4 1+3 integral plus independently derived ordinary-soft D conversion, within the current local-dipole trace prescription. This is not complete four-tau matching.",
     "NativeIntegralCentralValue" -> central, "NativeIntegralNumericalRefinementError" -> N[error
    ], "ReducedF13CentralValue" -> N[central + conversion, 16], "ReducedF13NumericalRefinementError"
     -> N[error], "ExactDimensionalConversion" -> ToString[conversion, InputForm], "DimensionalConversionNumeric50Digits"
     -> ToString[N[conversion, 50], InputForm], "RandomizedB64Estimate" -> mb["estimate"], "RandomizedB64StandardError"
     -> sigma, "LowerB16RandomizedEstimate" -> lo["Data"]["estimate"], "UncertaintyMeaning" ->
    "The quoted0.03 is a conservative numerical refinement estimate covering the B16->64 shift and3randomized standard errors. It is not a rigorous bound, not1sigma, and does not cover missing gamma5/evanescent terms or higher orders.",
     "IntegrationOrder" -> "Tauell and commonradial scale are integrated symbolically; ordinarysoft residues are subtracted with exactly zero integratedFeynman/angle residue. Julia performs a deterministic GaussLegendre B-subintegration followed by GaussLegendre orrandomizedHalton integration over the fourremaining finiteparameters. B order is varied separately.",
     "WorkingPrecision" -> "Float64 with exactrational generatedcoefficients, endpointreflected polynomial evaluation, boundedlarge-ratio shapes, and160bit BigFloat fallback in the verysmall photon-ratio sector.",
     "CurrentASTGenerationValidated" -> True, "CompleteFourLoopAnalyticMatching" -> False, "FullFourTauClosedGamma5EvanescentClosureProved"
     -> False, "CompleteNamedConstantClosedEvaluation" -> False, "ReferenceRuns" -> {KeyDrop[gauss,
     {"Data"}], KeyDrop[mc, {"Data"}]}, "Checks" -> checks, "AllPassed" -> And @@ (TrueQ /@ Values[checks]
    )|>;

(* Exports: computed records *)

Put[result, FileNameJoin[{out, "numerical_summary.wl"}]];

Export[FileNameJoin[{out, "numerical_summary.json"}], Join[result, <||>], "RawJSON"];

Print["Reduced F13 = ", result["ReducedF13CentralValue"], " +/- ", N[error], " (numerical refinement); fullphysicalCSPmatching remains open."
    ];
    Print["Numerical summary checks ", Count[Values[checks], True], "/", Length[checks]];
    If[
    !TrueQ[result["AllPassed"]],
    Exit[3]
];
