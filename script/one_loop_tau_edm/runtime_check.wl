(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Verify the actual clean-kernel runtime and package init autoload. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, checks, paths},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "FeynCalcLoaded" -> MemberQ[
        $Packages, "FeynCalc`"], "FeynHelpersAutoloaded" -> MemberQ[FeynCalc`$LoadAddOns, "FeynHelpers"
        ] && Length[DownValues[FeynCalc`PaXEvaluate]] > 0, "CleanAssumptions" -> $Assumptions === True
        |>;
    paths = <|"FeynCalcInit" -> FileNameTake[FindFile["FeynCalc`"]],
        "FeynHelpers" -> "FeynHelpers.m", "PackageX" -> "OneLoop.m"|>;


    (* Exports: computed records *)

    Export[FileNameJoin[{out, "runtime.json"}], <|"WolframVersion" -> $Version, "FeynCalcVersion"
         -> FeynCalc`$FeynCalcVersion, "FeynHelpersVersion" -> FeynCalc`$FeynHelpersVersion, "AutomaticallyLoadedAddOns" -> FeynCalc`$LoadAddOns, "Paths" -> paths, "Checks" -> checks, "AllPassed" -> And @@ Values[checks]|>, "RawJSON"];
    Print["Runtime checks: ", checks];
    If[!And @@ Values[checks],
        Exit[2]
    ];
];
