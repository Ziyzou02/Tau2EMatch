(* Run all stages: fresh -noinit kernels in batch mode; current notebook kernel. *)
With[{directory = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]]},
    Get[FileNameJoin[{directory, "setup.wl"}]]
];
fpPipelineRoot = fpRoot;
fpPipelineCode = fpCode;
fpPipelineKernel = First[$CommandLine];
fpPipelineRun[name_String] := Module[{result},
    Print["Running ", name];
    If[$FrontEnd =!= Null,
        Get[FileNameJoin[{fpPipelineCode, name}]];
        Return[Null]
    ];
    result = RunProcess[{fpPipelineKernel, "-noinit", "-noprompt", "-script",
        FileNameJoin[{fpPipelineCode, name}]}, All, ProcessDirectory -> fpPipelineRoot];
    Print[result["StandardOutput"]];
    If[result["StandardError"] =!= "", Print[result["StandardError"]]];
    If[result["ExitCode"] =!= 0, fpStop[result["ExitCode"]]]
];
Scan[fpPipelineRun, {"constant_field.wl", "dipole.wl", "contact.wl", "assemble.wl"}];
