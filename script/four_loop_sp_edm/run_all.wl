(* Retained entry for the four-loop pipeline; no general analytic-IBP alternatives.
   FOURLOOP_STAGE=prepare, symbolic, assemble (default), or all.
   all reruns prerequisites and quadrature and can be expensive. For a read-only
   plan use: python -B script/reproduce.py --plan *)
ClearAll["Global`*"];
pipelineRoot = Nest[DirectoryName, $InputFileName, 3];
pipelineMode = Environment["FOURLOOP_STAGE"];
If[!StringQ[pipelineMode] || pipelineMode === "", pipelineMode = "assemble"];
pipelineStage = Lookup[<|"prepare" -> "four-loop-kernels", "symbolic" -> "bmhv-symbolic", "assemble" -> "assembly", "all" -> "all"|>, pipelineMode, Missing["Stage"]];
If[MissingQ[pipelineStage], Print["FOURLOOP_STAGE must be prepare, symbolic, assemble or all; the general IBP alternative is not scheduled."]; Exit[2]];
pipelinePython = Environment["BMHV_PYTHON"];
If[!StringQ[pipelinePython] || pipelinePython === "", pipelinePython = "python"];
If[!StringQ[Environment["BMHV_WOLFRAM"]] || Environment["BMHV_WOLFRAM"] === "",
    SetEnvironment["BMHV_WOLFRAM" -> First[$CommandLine]]];
pipelineResult = RunProcess[{pipelinePython, "-B", FileNameJoin[{pipelineRoot, "script", "reproduce.py"}], "--run", pipelineStage}, All, ProcessDirectory -> pipelineRoot];
Print[pipelineResult["StandardOutput"]];
If[pipelineResult["StandardError"] =!= "", Print[pipelineResult["StandardError"]]];
Exit[pipelineResult["ExitCode"]];
