(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Complete only missing B-family scalar projections with collective light
   numerator contraction. The selected representatives are computed by the collective contraction.
   The base and collective algorithms were compared exactly on B-123 m/p. *)

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, base, fast, input, amplitudes,
     recordPath, entries, targets, amp, id, sector, key, file, res, seconds, previous, previousScalar,
     valid, equal, scalarQ, entry},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    base = FileNameJoin[{root, "script", "three_loop_tau_edm", "optimized_projection.wl"}];

    fast = FileNameJoin[{root, "script", "three_loop_tau_edm", "fast_light_projection.wl"}]
        ;
    input = FileNameJoin[{out, "unintegrated_amplitudes.wl"}];


    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    Get[base];
    Get[fast];
    amplitudes = Get[input];

    (* Calculation *)

    recordPath = FileNameJoin[{out, "scalarization_B.json"}];
    entries =
        If[FileExistsQ[recordPath],

            (* Imports: packages and retained inputs *)

            Import[recordPath, "RawJSON"]["Results"],
            {}
        ];
    targets = {{"B-312", "Momentum"}, {"B-321", "Mass"}, {"B-321", "Momentum"}};
    scalarQ[value_] := !MemberQ[{Null, $Failed, $Aborted}, value] && FreeQ[value, _DiracTrace
         | _DiracGamma | _LorentzIndex | _FourLoop`ThreeLoopEDMAmplitude`EpsD] && FreeQ[value, FourLoop`ThreeLoopEDMAmplitude`p
         | FourLoop`ThreeLoopEDMAmplitude`q | FourLoop`ThreeLoopEDMAmplitude`m];
    Do[
        {id, sector} = target;
        key = id <> "_" <> ToLowerCase[sector];
        file = FileNameJoin[{out, key <> ".wl"}];
        previous = SelectFirst[entries, #["Key"] === key&, Missing["Absent"]];

        previousScalar =
            If[FileExistsQ[file],

                (* Imports: packages and retained inputs *)

                Get[file],
                Missing["Absent"]
            ];
        amp = SelectFirst[amplitudes, #["ID"] === id&];
        Print["Computing collective ", key];
        {seconds, res} = AbsoluteTiming[FourLoop`FastLightProjection`FastLightProjectEDM[amp[
            "Hard" <> sector], sector]];
        valid = scalarQ[res];
        equal =
            If[!MissingQ[previousScalar],

                (* Calculation *)

                Together[ExpandScalarProduct[res - previousScalar]] === 0,
                Null
            ];
        If[!valid || (equal =!= Null && !TrueQ[equal]),
            Print["Collective scalar check failed ", key];
            Exit[2]
        ];

        (* Exports: computed records *)

        Put[res, file];

        (* Calculation *)

        entry = <|"Key" -> key, "ID" -> id, "Sector" -> sector, "Seconds" -> seconds, "LeafCount"
             -> LeafCount[res], "ScalarCheckPassed" -> True, "Algorithm" -> "FastLight collective numerator contraction", "ExactPreviousAlgorithmEquality"
             -> equal|>;
        entries = Append[Select[entries, #["Key"] =!= key&], entry];

        (* Exports: computed records *)

        Export[recordPath, <|"WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion,
             "PersonalInitializationDisabled" -> MemberQ[$CommandLine, "-noinit"], "Family" -> "B", "CompletedProjections"
             -> Length[entries], "Results" -> entries|>, "RawJSON"];
        Print["Completed collective ", key, " in ", seconds, " seconds"],
        {target, targets}
    ];
];
