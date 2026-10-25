(* Run calculation stages in independent kernels. *)
pipelineRoot = Nest[DirectoryName, $InputFileName, 3];
pipelineCode = DirectoryName[$InputFileName];
pipelineKernel = First[$CommandLine];
pipelineRun[name_String] := Module[{result},
    Print["Running ", name];
    result = RunProcess[{pipelineKernel, "-noinit", "-noprompt", "-script", FileNameJoin[{pipelineCode, name}]}, All, ProcessDirectory -> pipelineRoot];
    Print[result["StandardOutput"]];
    If[result["StandardError"] =!= "", Print[result["StandardError"]]];
    If[result["ExitCode"] =!= 0, Exit[result["ExitCode"]]];
];

Scan[pipelineRun, {"runtime_check.wl", "diagram_inventory.wl", "source_vertex.wl", "soft_triangle.wl", "qed_self_energy.wl", "qed_vertex.wl"}];
If[Environment["ONE_LOOP_RG_ONLY"] =!= "1",
    pipelinePython = Environment["ONE_LOOP_PYTHON"];
    If[!StringQ[pipelinePython] || pipelinePython === "", pipelinePython = "python"];
    pipelineCommand = {pipelinePython, FileNameJoin[{pipelineCode, "finite_crosscheck.py"}]};
    pipelineMpmath = Environment["ONE_LOOP_MPMATH_PATH"];
    If[StringQ[pipelineMpmath] && pipelineMpmath =!= "", pipelineCommand = Join[pipelineCommand, {"--mpmath-path", pipelineMpmath}]];
    pipelineResult = RunProcess[pipelineCommand, All, ProcessDirectory -> pipelineRoot];
    Print[pipelineResult["StandardOutput"]];
    If[pipelineResult["StandardError"] =!= "", Print[pipelineResult["StandardError"]]];
    If[pipelineResult["ExitCode"] =!= 0, Exit[pipelineResult["ExitCode"]]];
];
pipelineRun["renormalization_audit.wl"];
