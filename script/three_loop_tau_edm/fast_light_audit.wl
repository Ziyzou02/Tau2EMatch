(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact comparison to successful production scalar files before adoption. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

Module[{root, out, input, amp, seconds, res, old, records = {}, valid, eq, file},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "optimized_projection.wl"}]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "fast_light_projection.wl"}]];
    input = Get[FileNameJoin[{out, "unintegrated_amplitudes.wl"}]];

    (* Calculation *)

    amp = SelectFirst[input, #["ID"] === "B-123"&];
    Do[

        (* Imports: packages and retained inputs *)

        old = Get[FileNameJoin[{out, "B-123_" <> ToLowerCase[sector] <> ".wl"}]];
        {seconds, res} = AbsoluteTiming[FourLoop`FastLightProjection`FastLightProjectEDM[amp[
            "Hard" <> sector], sector]];

        (* Calculation *)

        valid = FreeQ[res, _LorentzIndex | _DiracGamma | _DiracTrace | _FourLoop`ThreeLoopEDMAmplitude`EpsD
            ];
        eq = Together[ExpandScalarProduct[res - old]] === 0;
        file = FileNameJoin[{out, "fast_light_B-123_" <> ToLowerCase[sector] <> ".wl"}];
        If[valid && eq,

            (* Exports: computed records *)

            Put[res, file]
        ];
        AppendTo[records, <|"Sector" -> sector, "Seconds" -> seconds, "PureScalar" -> valid,
             "ExactProductionEquality" -> eq, "LeafCount" -> LeafCount[res]|>];
        Print[Last[records]];

        (* Exports: computed records *)

        Export[FileNameJoin[{out, "fast_light_audit.json"}], <|"WolframVersion" -> $Version,
             "FeynCalcVersion" -> $FeynCalcVersion, "Dimension" -> "symbolic D", "Diagram" -> "B-123",
            "Results" -> records, "ProductionAlgorithmChanged" -> False|>, "RawJSON"],
        {sector, {"Mass", "Momentum"}}
    ];
];
