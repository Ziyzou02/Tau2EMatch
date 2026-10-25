(* Fresh vacuum-family IBP reduction. No historical reduction tables are read. *)
(* Imports *)
BeginPackage["BMHVVacuumReduction`"];
LoadLiteRed::usage = "LoadLiteRed[] loads the project LiteRed2 source (BMHV_LITERED_SOURCE overrides its path).";
ReduceFamily::usage = "ReduceFamily[family, propagators, loopMomenta, targets, outputDirectory, optionsAssociation] builds and solves a new basis and reduces the targets. Options: Dimension, SectorSeconds, ReductionSeconds, MaxDepth.";
Begin["`Private`"];
sourceRoot = Nest[DirectoryName, $InputFileName, 3];
LoadLiteRed[] := Module[{override, entry},
    If[Length[DownValues[LiteRed`NewDsBasis]] > 0, Return[True]];
    override = Environment["BMHV_LITERED_SOURCE"];
    entry = If[StringQ[override] && override =!= "", ExpandFileName[override],
        FileNameJoin[{sourceRoot, "script", "three_loop_tau_edm", "vendor",
            "rnlg-LiteRed2-f029531", "Source", "LiteRed2026.m"}]];
    If[!FileExistsQ[entry], Return[Failure["LiteRedUnavailable", <|"RequiredPath" -> entry|>]]];
    Global`$LiteRedToDo = False;
    Get[entry];
    Global`$LiteRedToDo = False;
    If[Length[DownValues[LiteRed`NewDsBasis]] === 0, Return[Failure["LiteRedDidNotLoad", <|"Path" -> entry|>]]];
    True
];

(* Calculation *)
ReduceFamily[family_Symbol, propagators_List, momenta_List, targets_List,
    directory_String, settings_Association : <||>] := Module[
    {loaded, output, attempt, basisDirectory, scratch, dimension, sectorSeconds, reductionSeconds,
     depth, sectorRecords = {}, sectors, seconds, result, reduced, rules, masters, record,
     canonicalTargets, canonicalPropagators},
    loaded = LoadLiteRed[];
    If[FailureQ[loaded], Return[loaded]];
    output = ExpandFileName[directory];
    If[!DirectoryQ[output], CreateDirectory[output, CreateIntermediateDirectories -> True]];
    (* IBPReduce may cache intermediate reductions in its Directory. Every
       invocation receives fresh directories, even when the wrapper resumes
       previously generated diagram coefficients. *)
    attempt = FileNameJoin[{output, "attempt-" <> CreateUUID[]}];
    CreateDirectory[attempt];
    basisDirectory = FileNameJoin[{attempt, "basis"}];
    scratch = FileNameJoin[{attempt, "scratch"}];
    CreateDirectory[scratch];
    dimension = Lookup[settings, "Dimension", Global`d];
    sectorSeconds = Lookup[settings, "SectorSeconds", 300];
    reductionSeconds = Lookup[settings, "ReductionSeconds", 600];
    depth = Lookup[settings, "MaxDepth", 4];
    (* Heads passed before loading LiteRed are normalized by name, not by a
       historical table or a prescribed reduction result. *)
    canonicalTargets = targets /. (head_Symbol[args___] /; SymbolName[head] === "j") :>
        LiteRed`j[args];
    Vectors`SetDim[dimension];
    Types`Declare[momenta, Vectors`Vector];
    canonicalPropagators = propagators /. (head_Symbol[args___] /; SymbolName[head] === "sp") :>
        Vectors`sp[args];
    canonicalPropagators = canonicalPropagators /. Power[v_?Vectors`VecQ, 2] :> Vectors`sp[v];
    If[canonicalTargets === {}, Return[<|"Family" -> family, "Dimension" -> dimension,
        "Targets" -> {}, "Reduced" -> {}, "Rules" -> {}, "Masters" -> {},
        "Diagnostics" -> <|"TargetCount" -> 0, "HistoricalReductionTablesUsed" -> False|>|>]];
    SetOptions[LiteRed`IBPReduce, Directory -> scratch];
    Print["BMHV_IBP_CREATE ", family, " targets=", Length[canonicalTargets]];
    LiteRed`NewDsBasis[family, canonicalPropagators, momenta, Directory -> basisDirectory,
        LiteRed`GenerateIBP -> True, LiteRed`AnalyzeSectors -> True, LiteRed`FindSymmetries -> True];
    LiteRed`DiskSave[family];
    sectors = LiteRed`UniqueSectors[family];
    Do[
        Print["BMHV_IBP_SECTOR ", sector];
        seconds = First[AbsoluteTiming[result = TimeConstrained[
            LiteRed`SolvejSector[sector, TimeConstrained -> sectorSeconds,
                LiteRed`MaxDepth -> depth, LiteRed`DiskSave -> True], sectorSeconds + 30, $TimedOut]]];
        AppendTo[sectorRecords, <|"Sector" -> ToString[sector, InputForm],
            "Seconds" -> seconds, "Result" -> ToString[result, InputForm]|>];
        Export[FileNameJoin[{output, "sector_progress.json"}], sectorRecords, "RawJSON"],
        {sector, sectors}
    ];
    LiteRed`DiskSave[family];
    Print["BMHV_IBP_REDUCE ", Length[canonicalTargets], " integrals"];
    seconds = First[AbsoluteTiming[reduced = TimeConstrained[
        LiteRed`IBPReduce[canonicalTargets], reductionSeconds, $TimedOut]]];
    If[MemberQ[{$Failed, $Aborted, $TimedOut}, reduced],
        Return[Failure["ReductionIncomplete", <|"Result" -> ToString[reduced, InputForm],
            "OutputDirectory" -> output, "AttemptDirectory" -> attempt, "SectorRecords" -> sectorRecords|>]]];
    masters = LiteRed`MIs[family];
    rules = Thread[canonicalTargets -> reduced];
    record = <|"Family" -> family, "Dimension" -> dimension, "Targets" -> canonicalTargets,
        "Reduced" -> reduced, "Rules" -> rules, "Masters" -> masters,
        "Diagnostics" -> <|"TargetCount" -> Length[canonicalTargets], "ReductionSeconds" -> seconds,
            "Sectors" -> sectorRecords, "AttemptDirectory" -> attempt,
            "HistoricalReductionTablesUsed" -> False|>|>;
    Put[record, FileNameJoin[{output, "reduction.wl"}]];
    record
];
End[];
EndPackage[];
