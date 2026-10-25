(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Reproduce only the current-derived dipole-reduced 1+3 sub-class.
   Full closed gamma5/evanescent four-tau matching is a separate scope. *)

ClearAll["Global`*"];

Module[{root, src, output, exe, julia, stages, records = {}, result, script, started},

    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    src = FileNameJoin[{root, "script", "four_loop_sp_edm"}];
    output = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "finite13"}];
    exe = First[$CommandLine];
    julia = Environment["FOURLOOP_JULIA"];
    If[!StringQ[julia] || StringLength[julia] === 0,
        julia = "julia"
    ];

    stages = {"finite13_derive.wl", "finite13_tau_parametric.wl", "finite13_soft_residues.wl",
         "finite13_soft_integrate.wl", "finite13_dimensional_conversion.wl", "finite13_soft_unaveraged.wl",
         "finite13_native_soft_check.wl", "finite13_native_soft_integrate.wl", "finite13_codegen.wl",
         "finite13_codegen_checks.jl", "finite13_audit.wl"};
    Do[
        script = FileNameJoin[{src, stage}];
        started = AbsoluteTime[];
        result =
            RunProcess[
                If[FileExtension[stage] === "wl",
                    {exe, "-noinit", "-noprompt", "-script", script},
                    {julia, "--startup-file=no", "--project=" <> src, script}
                ],
                ProcessDirectory -> root
            ];
        Print[result["StandardOutput"]];
        If[result["StandardError"] =!= "",
            Print[result["StandardError"]]
        ];
        AppendTo[records, <|"Stage" -> stage, "ExitCode" ->
            result["ExitCode"], "Seconds" -> AbsoluteTime[] - started|>];
        If[result["ExitCode"] =!= 0 || StringContainsQ[result["StandardOutput"], {"Syntax::",
             "Get::noopen", "Export::"}],

            (* Exports: computed records *)

            Export[FileNameJoin[{output, "run_finite13.json"}], <|"AllPassed" -> False, "Stages"
                 -> records|>, "RawJSON"];
            Exit[2]
        ],
        {stage, stages}
    ];

    (* Exports: computed records *)

    Export[FileNameJoin[{output, "run_finite13.json"}], <|"AllPassed" -> True, "Scope" -> "Analyticdipole-reduced1+3 route andexactAST-codegen checks only; finitequadrature/refinement separate",
         "Stages" -> records, "WolframVersion" -> $Version|>,
         "RawJSON"];
    Print["Native finite quadrature: julia --startup-file=no --project=script/four_loop_sp_edm script/four_loop_sp_edm/finite13_stable.jl gauss 24 64 (or halton 8192 64)."
        ];
];
