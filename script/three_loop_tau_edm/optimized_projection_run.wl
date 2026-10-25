(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact regression against the legacy A-123 projector and a formerly timed-out
   B-123 example. Production all-family work is compute_family.wl. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

Module[{root, out, input, algorithm, amplitudes, records = {}, amp, seconds, result, valid,
     equal, export, output},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    input = FileNameJoin[{out, "unintegrated_amplitudes.wl"}];
    algorithm = FileNameJoin[{root, "script", "three_loop_tau_edm", "optimized_projection.wl"
        }];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    Get[algorithm];

    (* Calculation *)


    (* Imports: packages and retained inputs *)

    amplitudes = Get[input];

    (* Exports: computed records *)

    export[] := Export[FileNameJoin[{out, "optimized_validation.json"}], <|"WolframVersion"
         -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "PersonalInitializationDisabled" -> MemberQ[
        $CommandLine, "-noinit"], "Results" -> records, "Scope" -> "D-dimensional unintegrated scalar projectors; no loop integration"
        |>, "RawJSON"];
    Do[
        amp = SelectFirst[amplitudes, #["ID"] === id&];
        Print["START ", id, " ", sector];
        {seconds, result} = AbsoluteTiming[TimeConstrained[FourLoop`OptimizedProjection`OptimizedProjectEDM[
            amp["Hard" <> sector], sector], 300, $Aborted]];
        valid = result =!= $Aborted && FreeQ[result, _LorentzIndex | _DiracTrace | _DiracGamma
             | _FourLoop`ThreeLoopEDMAmplitude`EpsD] && FreeQ[result, FourLoop`ThreeLoopEDMAmplitude`p
            | FourLoop`ThreeLoopEDMAmplitude`q | FourLoop`ThreeLoopEDMAmplitude`m];
(* Recompute the legacy path instead of assuming the production file still
   contains a legacy output: production may overwrite an equivalent file. *)
        equal =
            If[valid && id === "A-123",
                Together[result - FourLoop`ThreeLoopEDMAmplitude`ProjectEDM[amp["Hard" <> sector
                    ], sector]] === 0,
                Null
            ];
        output = FileNameJoin[{out, "optimized_" <> id <> "_" <> ToLowerCase[sector] <> ".wl"
            }];
        If[valid,

            (* Exports: computed records *)

            Put[result, output]
        ];
        AppendTo[
            records,
            <|
                "ID" -> id,
                "Sector" -> sector,
                "Seconds" -> seconds,
                "ScalarCheckPassed" -> valid,
                "LegacyA123ExactEquality" -> equal,
                "LeafCount" -> LeafCount[result]|>
        ];
        export[];
        Print[Last[records]];
        If[!valid || (id === "A-123" && !TrueQ[equal]),
            Exit[2]
        ],
        {id, {"A-123", "B-123"}},
        {sector, {"Mass", "Momentum"}}
    ];
];
