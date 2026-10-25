(* list the V3 (two-loop vacuum, three unit-mass lines) integrals needed by fl2 data files (same mapping as
   src/eval_fl2.wl).  usage: wolframscript -file src/v3_needed.wl <out.txt> <data1.m> [<data2.m> ...] *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
Get["src/eval_keys.wl"];
args = Rest[$ScriptCommandLine]; out = First[args]; files = Rest[args];
data = Join @@ (Get /@ files);
needed = Union[Cases[(data[[All, 2]] /. kCT[_] -> 0 /. kL1[_] -> 0) /. kJ2 -> j2, _V, Infinity]];
Print["files: ", files]; Print["needed V3 integrals: ", Length[needed], " ", needed];
Export[out, StringRiffle[(StringRiffle[ToString /@ (List @@ #), ","] &) /@ needed, "\n"], "Text"];
