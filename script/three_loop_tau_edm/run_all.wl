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

SetEnvironment["FOURLOOP_PREPARE_ONLY" -> "1"];
pipelineRun["derive.wl"];
SetEnvironment["FOURLOOP_PREPARE_ONLY" -> "0"];
Scan[pipelineRun, {"vertex_checks.wl", "regions.wl", "ward_checks.wl", "charge_conjugation_checks.wl", "evaluate_master_integrals.wl"}];
SetEnvironment["FOURLOOP_FAMILY" -> ""];
pipelineRun["compute_family.wl"];
SetEnvironment["FOURLOOP_FAMILY" -> "A"];
pipelineRun["compute_family.wl"];
SetEnvironment["FOURLOOP_FAMILY" -> ""];
Scan[pipelineRun, {"vacuum_family.wl", "ibp_litered.wl", "ibp_reduce_existing.wl", "integrate_projections.wl", "validate_result.wl"}];
