(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual symbolic IBP reduction. LiteRed2 is loaded from the pinned local vendor
   tree, without writing global Mathematica Applications or shortcut files. *)

ibpRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

ibpOut = FileNameJoin[{ibpRoot, "numer_out", "three_loop_tau_edm"}];

ibpVendor = FileNameJoin[{ibpRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source"}];

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{ibpVendor, "LiteRed2026.m"}]];

(* Calculation *)

Global`$LiteRedToDo = False;

(* Exports: computed records *)

Export[FileNameJoin[{ibpOut, "ibp_toolchain.json"}], <|"Tool" -> "LiteRed2", "Version" -> $LiteRedVersion,
     "OfficialRepository" -> "https://github.com/rnlg/LiteRed2", "Commit" -> "f02953115f0433d80318a92f3bc0b56a9bf51ce9",
     "EntryPoint" -> "Source/LiteRed2026.m", "WolframVersion" -> $Version, "SystemID"
     -> $SystemID, "NoExternalCAS" -> True, "PhysicsInputs" -> "Six-denominator vacuum integrals only; no known final EDM coefficient or prescribed master count"
    |>, "RawJSON"];

SetDim[d];

Declare[{l, k1, k2}, Vector, {d}, Number];

(* Calculation *)

ibpDirectory = FileNameJoin[{ibpOut, "litered_basis"}];

If[!DirectoryQ[ibpDirectory],
    CreateDirectory[ibpDirectory]
];

ibpTemporary = CreateDirectory[];

ibpTemporaryParts = FileNameSplit[ExpandFileName[ibpTemporary]];

ibpTemporaryRootParts = FileNameSplit[ExpandFileName[$TemporaryDirectory]];

If[Length[ibpTemporaryParts] <= Length[ibpTemporaryRootParts] || Take[ibpTemporaryParts, Length[
    ibpTemporaryRootParts]] =!= ibpTemporaryRootParts,
    Print["Unsafe IBP temporary directory: ", ibpTemporary];
    Exit[4]
];

SetOptions[IBPReduce, Directory -> ibpTemporary];

Print["Loaded LiteRed2: ", $LiteRedVersion, " on ", $Version];

NewDsBasis[edmVac, {sp[k1], sp[k2], sp[k1 + k2], sp[l] - 1, sp[l + k1] - 1, sp[l + k1 + k2]
     - 1}, {l, k1, k2}, Directory -> ibpDirectory, GenerateIBP -> True, AnalyzeSectors -> True,
     FindSymmetries -> True];

DiskSave[edmVac];

Print["Unique sectors: ", UniqueSectors[edmVac]];

ibpSectorLog = {};

Do[
    Print["Solving ", sector];
    secTime = AbsoluteTiming[secResult = SolvejSector[sector, TimeConstrained -> 300, MaxDepth
         -> 4, DiskSave -> True]][[1]];
    AppendTo[ibpSectorLog, <|"Sector" -> ToString[sector, InputForm], "Seconds" -> secTime,
         "Result" -> ToString[secResult, InputForm]|>];

    (* Exports: computed records *)

    Export[FileNameJoin[{ibpOut, "ibp_litered_progress.json"}], ibpSectorLog, "RawJSON"];
    Print["Sector completed in ", secTime, " s; result ", secResult];,
    {sector, UniqueSectors[edmVac]}
];

DiskSave[edmVac];

(* Exports: computed records *)

Put[MIs[edmVac], FileNameJoin[{ibpOut, "ibp_master_integrals.wl"}]];

Print["Masters: ", MIs[edmVac]];

(* Calculation *)

ibpVacuumManifestPath = FileNameJoin[{ibpOut, "vacuum_family.json"}];
ibpVacuumManifest = Import[ibpVacuumManifestPath, "RawJSON"];

ibpVacuumRecords = Lookup[ibpVacuumManifest, "Results", {}];
If[ ibpVacuumRecords === {} ||
    !AllTrue[ibpVacuumRecords, Function[entry, With[{path = FileNameJoin[{ibpOut, Lookup[entry, "Output", ""]}]},
        FileNameTake[Lookup[entry, "Output", ""]] === Lookup[entry, "Output", ""] && FileExistsQ[path] ]]],
    Print["Vacuum inputs are absent; run vacuum_family.wl first"]; Exit[4]];

ibpInputFiles = FileNameJoin[{ibpOut, #["Output"]}]& /@ ibpVacuumRecords;

ibpResults = {};

Do[

    (* Imports: packages and retained inputs *)

    ibpExpr = Get[file];

    (* Calculation *)

    ibpUnit = ibpExpr /. D -> d /. FourLoop`ThreeLoopEDMAmplitude`M -> 1 /. M -> 1;
    ibpInput = ibpUnit /. FourLoop`VacuumFamily`Integral[a_List] :> Apply[j, Prepend[a, edmVac
        ]];
    ibpSeconds = AbsoluteTiming[ibpReduced = IBPReduce[ibpInput]][[1]];
    ibpRemaining = DeleteDuplicates[Cases[ibpReduced, _j, Infinity]];

    (* Exports: computed records *)

    Put[ibpReduced, FileNameJoin[{ibpOut, FileBaseName[file] <> "_reduced.wl"}]];
    AppendTo[ibpResults, <|"Input" -> FileNameTake[file], "Seconds" -> ibpSeconds, "RemainingIntegrals"
         -> ToString[ibpRemaining, InputForm], "OnlyKnownMasters" -> SubsetQ[MIs[edmVac], ibpRemaining
        ]|>];
    Export[FileNameJoin[{ibpOut, "ibp_litered_reduction.json"}], ibpResults, "RawJSON"];
    Print["Reduced ", FileNameTake[file], " in ", ibpSeconds, " s"];,
    {file, ibpInputFiles}
];

(* Check the total-derivative identities independently supplied by our family
   builder at all positive input indices and at selected unpinched seeds. *)

(* Imports: packages and retained inputs *)

ibpRaw = Get[FileNameJoin[{ibpOut, "vacuum_ibp_identities.wl"}]];

(* Calculation *)

ibpSeeds = Union[Cases[Get /@ ibpInputFiles, FourLoop`VacuumFamily`Integral[a_List] :> a, Infinity
    ], {{1, 1, 1, 1, 1, 1}, {2, 1, 1, 2, 1, 1}, {1, 2, 1, 1, 2, 1}}];

ibpSeeds = Select[ibpSeeds, Min[#] > 0&];

ibpIdentityChecks =
    Flatten[
        Table[
            ibpIdentity = expr /. Thread[ibpRaw["Indices"] -> seed] /. D -> d /. FourLoop`ThreeLoopEDMAmplitude`M
                 -> 1 /. M -> 1;
            ibpIdentity = ibpIdentity /. FourLoop`VacuumFamily`Integral[a_List] :> Apply[j,
                 Prepend[a, edmVac]];
            Together[IBPReduce[ibpIdentity]] === 0,
            {seed, ibpSeeds},
            {expr, ibpRaw["IBPLeftHandSidesEqualZero"]}
        ]
    ];

(* Exports: computed records *)

Export[FileNameJoin[{ibpOut, "ibp_identity_checks.json"}], <|"PositiveIndexSeeds" -> ibpSeeds,
     "IdentityCount" -> Length[ibpIdentityChecks], "Passed" -> Count[ibpIdentityChecks, True],
    "AllPassed" -> And @@ ibpIdentityChecks,
     "Purpose" -> "Independent total-derivative checks at the actual input powers"
    |>, "RawJSON"];

If[!And @@ ibpIdentityChecks,
    Print["IBP identity validation failed"];
    Exit[3]
];

Print["Independent IBP identities passed: ", Length[ibpIdentityChecks]];

DeleteDirectory[ibpTemporary, DeleteContents -> True];
