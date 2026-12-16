(* This is the only stage that reads the production proper-time results.
   Direct amplitudes must already have been computed and pass their own checks. *)
ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
mcIntegration = mcRead["integrals"];
mcIndependent = mcRead["momentum"];
mcDirect = mcIndependent["Configurations"]["TwoAxis"];
mcAncRoot = Nest[DirectoryName, $InputFileName, 4];
mcReferenceFolder = FileNameJoin[{mcAncRoot, "numer_out", "four_photon_matching"}];
mcReferenceRead[name_String, required_List] := Module[{path, data},
    path = FileNameJoin[{mcReferenceFolder, name <> "_results.wl"}];
    If[!FileExistsQ[path], Print["Missing comparison result: ", path]; Exit[2]];
    data = Get[path];
    (* Production records contain coefficients. Only check reports require AllPassed. *)
    If[!AssociationQ[data] || !TrueQ[Lookup[data, "AllPassed", True]] ||
        !AllTrue[required, KeyExistsQ[data, #] && FreeQ[data[#], _Missing | $Failed | Indeterminate] &],
        Print["Failed comparison input: ", path]; Exit[2]];
    data
];
mcRefDipole = mcReferenceRead["dipole", {"PanelAAllEpsilon", "DeltaDMSbar", "PanelBAllEpsilon"}];
mcRefContact = mcReferenceRead["contact", {"PanelCAllEpsilon", "Direct22AllEpsilon",
    "Exchange22AllEpsilon", "PanelDAllEpsilon"}];
mcRefMatching = mcReferenceRead["matching", {"PanelBCFinite", "Cgamma4"}];

mcTargets = <|
    "PanelAAllEpsilon" -> mcRefDipole["PanelAAllEpsilon"],
    "DeltaDMSbar" -> mcRefDipole["DeltaDMSbar"],
    "PanelBAllEpsilon" -> mcRefDipole["PanelBAllEpsilon"],
    "PanelCAllEpsilon" -> mcRefContact["PanelCAllEpsilon"],
    "Direct22AllEpsilon" -> mcRefContact["Direct22AllEpsilon"],
    "Exchange22AllEpsilon" -> mcRefContact["Exchange22AllEpsilon"],
    "PanelDAllEpsilon" -> mcRefContact["PanelDAllEpsilon"],
    "PanelBCFinite" -> mcRefMatching["PanelBCFinite"],
    "Cgamma4" -> mcRefMatching["Cgamma4"]
|>;
mcResiduals = Association[Table[key -> FullSimplify[
    FunctionExpand[mcDirect[key] - mcTargets[key]], Assumptions -> eps > 0],
    {key, Keys[mcTargets]}]];
mcChecks = Join[<|
    "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
    "IndependentCalculationDidNotReadProductionInputs" ->
        TrueQ[mcIndependent["ProductionInputsUsed"] === False],
    "PanelAFiniteMatchesEmaEq3" -> mcZero[mcSeries[mcDirect["PanelAAllEpsilon"]] +
        eOS^3 dR / (96 Pi^2 M^3)]|>,
    Association[KeyValueMap[(#1 -> mcZero[#2]) &, mcResiduals]]];
mcReferenceHashes = Association[Table[name -> IntegerString[
    FileHash[FileNameJoin[{mcReferenceFolder, name <> "_results.wl"}], "SHA256"], 16, 64],
    {name, {"dipole", "contact", "matching"}}]];
mcWrite["comparison", <|"ResidualsDirectMinusProperTime" -> mcResiduals,
    "ReferenceSHA256" -> mcReferenceHashes,
    "ComparedTo" -> "numer_out/four_photon_matching",
    "Cgamma4Independent" -> mcDirect["Cgamma4"]|>, mcChecks];

mcRows = Prepend[Table[{key, ToString[mcDirect[key], InputForm],
    ToString[mcResiduals[key], InputForm]}, {key, Keys[mcTargets]}],
    {"quantity", "direct_momentum_result", "difference_from_proper_time"}];
mcStream = OpenWrite[FileNameJoin[{mcOut, "comparison.tsv"}], CharacterEncoding -> "UTF-8"];
WriteString[mcStream, StringRiffle[StringRiffle[#, "\t"] & /@ mcRows, "\n"], "\n"];
Close[mcStream];
