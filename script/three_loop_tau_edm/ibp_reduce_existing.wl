(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Reduce all completed vacuum files using the computed, pinned LiteRed basis.
   This driver is idempotent and does not repeat symbolic rule generation. *)

ibpRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

ibpOut = FileNameJoin[{ibpRoot, "numer_out", "three_loop_tau_edm"}];

ibpVendor = FileNameJoin[{ibpRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{ibpVendor, "LiteRed2026.m"}]];

(* Calculation *)

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{ibpOut, "litered_basis", "edmVac"}]];

ExecuteDefinitions[edmVac];

(* Calculation *)

ibpTemporary = CreateDirectory[];

ibpTemporaryParts = FileNameSplit[ExpandFileName[ibpTemporary]];

ibpTemporaryRootParts = FileNameSplit[ExpandFileName[$TemporaryDirectory]];

If[Length[ibpTemporaryParts] <= Length[ibpTemporaryRootParts] || Take[ibpTemporaryParts, Length[
    ibpTemporaryRootParts]] =!= ibpTemporaryRootParts,
    Print["Unsafe IBP temporary directory: ", ibpTemporary];
    Exit[4]
];

SetOptions[IBPReduce, Directory -> ibpTemporary];

ibpBasisFiles = Sort[FileNames["*", FileNameJoin[{ibpOut, "litered_basis"}]]];


ibpVacuumManifestPath = FileNameJoin[{ibpOut, "vacuum_family.json"}];
ibpVacuumManifest = Import[ibpVacuumManifestPath, "RawJSON"];

ibpVacuumRecords = Lookup[ibpVacuumManifest, "Results", {}];
If[ ibpVacuumRecords === {} ||
    !AllTrue[ibpVacuumRecords, Function[entry, With[{path = FileNameJoin[{ibpOut, Lookup[entry, "Output", ""]}]},
        FileNameTake[Lookup[entry, "Output", ""]] === Lookup[entry, "Output", ""] && FileExistsQ[path] ]]],
    Print["Vacuum inputs are absent; run vacuum_family.wl first"]; Exit[4]];

ibpFiles = FileNameJoin[{ibpOut, #["Output"]}]& /@ ibpVacuumRecords;

ibpResults = {};

Do[

    (* Imports: packages and retained inputs *)

    ibpExpr = Get[file];

    (* Calculation *)

    ibpMassSymbol =
        If[FreeQ[ibpExpr, FourLoop`ThreeLoopEDMAmplitude`M],
            M,
            FourLoop`ThreeLoopEDMAmplitude`M
        ];
    ibpOriginalIntegrals = DeleteDuplicates[Cases[ibpExpr, _FourLoop`VacuumFamily`Integral,
         Infinity]];
    ibpMassDimensionPassed =
        And @@
            Table[
                ibpCoefficient = Coefficient[ibpExpr, ibpOriginalIntegral];
                Together[ibpMassSymbol D[ibpCoefficient, ibpMassSymbol] - (2 Total[ibpOriginalIntegral
                    [[1]]] - 13) ibpCoefficient] === 0,
                {ibpOriginalIntegral, ibpOriginalIntegrals}
            ];
    If[!ibpMassDimensionPassed,
        Print["Unexpected mass dimension in ", file];
        Exit[2]
    ];
    ibpUnit = ibpExpr /. D -> d /. FourLoop`ThreeLoopEDMAmplitude`M -> 1 /. M -> 1;
    ibpInput = ibpUnit /. FourLoop`VacuumFamily`Integral[a_List] :> Apply[j, Prepend[a, edmVac
        ]];
    ibpSeconds = AbsoluteTiming[ibpReduced = IBPReduce[ibpInput]][[1]];
    ibpRemaining = DeleteDuplicates[Cases[ibpReduced, _j, Infinity]];

    (* Exports: computed records *)

    Put[ibpReduced, FileNameJoin[{ibpOut, FileBaseName[file] <> "_reduced.wl"}]];
    AppendTo[ibpResults, <|"Input" -> FileNameTake[file], "Output" -> (FileBaseName[file] <> "_reduced.wl"), "Seconds" -> ibpSeconds, "RemainingIntegrals"
         -> ToString[ibpRemaining, InputForm], "OnlyKnownMasters" -> SubsetQ[MIs[edmVac], ibpRemaining
        ], "UnitMassApplied" -> FreeQ[ibpReduced, M | FourLoop`ThreeLoopEDMAmplitude`M], "MassDimensionPassed"
         -> ibpMassDimensionPassed, "MassPowerBeforeDimensionalScale" -> "3D-13 = -1-6eps"|>];
    Export[FileNameJoin[{ibpOut, "ibp_litered_reduction.json"}], ibpResults, "RawJSON"];
    Print["Reduced ", FileNameTake[file], " in ", ibpSeconds, " s"];,
    {file, ibpFiles}
];

DeleteDirectory[ibpTemporary, DeleteContents -> True];
