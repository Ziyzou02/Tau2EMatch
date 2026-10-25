(* Generate the final F4a/r5 targets from the actual newly reduced F4b masters.
   Mapping is identical to combine4.wl and uses the generated reduction output. *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
If[! FileExistsQ["ibp/F4b/r1_reduction.m"], Print["Missing F4b/r1 reduction"]; Exit[2]];
{mB, rB} = Get["ibp/F4b/r1_reduction.m"];
If[! AllTrue[mB, #[[10]] == 0 && #[[11]] == 0 &], Print["F4b master with ISP power"]; Exit[8]];
images = Union[({#[[5]], #[[6]], #[[3]], #[[4]], #[[2]], #[[9]], #[[8]], #[[7]], 0, 0} &) /@ mB];
Export["ibp/F4a/r5_integrals.txt", StringRiffle[(StringRiffle[ToString /@ #, ","] &) /@ images, "\n"] <> "\n", "Text"];
Print["F4a/r5 master-image targets: ", Length[images]];
