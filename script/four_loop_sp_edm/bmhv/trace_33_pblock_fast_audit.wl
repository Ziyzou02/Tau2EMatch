(* Optional exact all-D comparison of the fast and standard Gamma33 tensors. *)
ClearAll["Global`*"];
paRoot = Nest[DirectoryName, $InputFileName, 4];
paOut = FileNameJoin[{paRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];
paStandardPath = FileNameJoin[{paOut, "trace_33_pblock_projected.wl"}];
paRetainedPath = FileNameJoin[{paOut, "retained_standard_pblock", "trace_33_pblock_projected.wl"}];
paReferencePath = If[Environment["BMHV_PBLOCK_AUDIT_SCOPE"] === "production" || !FileExistsQ[paStandardPath],
    paRetainedPath, paStandardPath];
paFastPath = FileNameJoin[{paOut, "trace_33_pblock_fast_projected.wl"}];
If[!And @@ (FileExistsQ /@ {paReferencePath, paFastPath}),
    Print["Both fast and standard tensor expressions are required for this optional comparison."];
    Exit[3]
];
paSlow = Get[paReferencePath];
paFast = Get[paFastPath];
paEqualities = Association @ Table[sector ->
    Together[paSlow["ProjectedSectors"][sector] - paFast["ProjectedSectors"][sector]] === 0,
    {sector, {"Mass", "Momentum"}}];
paChecks = <|
    "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
    "AllDActualMassProjectionMatchesStandardFeynCalc" -> paEqualities["Mass"],
    "AllDActualPProjectionMatchesStandardFeynCalc" -> paEqualities["Momentum"],
    "BothRawD4LimitsZero" -> TrueQ[paSlow["LiteralD4Zero"]] && TrueQ[paFast["LiteralD4Zero"]],
    "SamePhysicalMomentumRoutingAndWeights" -> paSlow["RoutingSign"] === paFast["RoutingSign"] &&
        {paSlow["HardPhotonOrderWeight"], paSlow["ElectronOrderWeight"],
         paFast["HardPhotonOrderWeight"], paFast["ElectronOrderWeight"]} === {2, 1/6, 2, 1/6}
|>;
paData = <|"Scope" -> "Optional exact comparison against standard FeynCalc expressions",
    "AllPassed" -> And @@ (TrueQ /@ Values[paChecks]), "Checks" -> paChecks,
    "SectorAllDEqualities" -> paEqualities, "StandardReferencePath" -> paReferencePath,
    "CompleteFourLoopMatching" -> False|>;
paOutput = FileNameJoin[{paOut, "trace_33_pblock_fast_audit_checks.json"}];
If[Check[Export[paOutput, paData, "RawJSON"], $Failed] === $Failed, Exit[4]];
Print["Fast/standard Gamma33 tensor comparison: ", paChecks];
If[!TrueQ[paData["AllPassed"]], Exit[3]];
