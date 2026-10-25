(* Evaluate fl2 exports.  usage: wolframscript -file src/eval_fl2.wl <data.m> [<data2.m> ...]
   Prints, per projection label, the Laurent series (MSbar: e^{2 gamma eps} two-loop, e^{gamma eps} one-loop keys).
   V3 integrals: FIRE tables ibp/V3/v3_reduction.m if present; otherwise the list of needed V3 integrals is written
   to ibp/V3/needed.txt and the script stops. *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
Get["src/eval_keys.wl"];
files = Rest[$ScriptCommandLine];
data = Join @@ (Get /@ files);
labels = Union[data[[All, 1]]];
(* first pass: collect V *)
(* keys in the data files are inert: kJ2[s,{m,a},..], kCT[a], kL1[a] *)
needed = Union[Cases[(data[[All, 2]] /. kCT[_] -> 0 /. kL1[_] -> 0) /. kJ2 -> j2, _V, Infinity]];
If[needed =!= {} && ! FileExistsQ["ibp/V3/v3_reduction.m"],
  Export["ibp/V3/needed.txt", StringRiffle[(StringRiffle[ToString /@ (List @@ #), ","] &) /@ needed, "\n"], "Text"];
  Print["needed V3 integrals: ", Length[needed], " -> run FIRE"]; Exit[2]];
If[FileExistsQ["ibp/V3/v3_reduction.m"],
  {vmasters, vrules} = Get["ibp/V3/v3_reduction.m"];
  vrules = Dispatch[vrules /. j[V3, a__] :> V[a]];
  vmasters = vmasters /. j[V3, a__] :> V[a],
  vrules = {}; vmasters = {}];
(* master values: V[a,b,0]-type -> products of tadpoles; V[1,1,1] -> S111 symbolic *)
mval[V[a_, b_, c_]] := Which[c == 0, T1[a] T1[b], b == 0, T1[a] T1[c], a == 0, T1[b] T1[c], {a, b, c} == {1, 1, 1}, S111, True, Missing[]];
S111ser = 3/(2 ep^2) + 9/(2 ep) + s0 + s1 ep + s2 ep^2;
ser[x_, L_, n_] := Normal[Series[Exp[L EulerGamma ep] (x /. d -> 4 - 2 ep), {ep, 0, n}]];
res = Association[];
Do[
  rows = Select[data, #[[1]] == lb &];
  twoL = Total[Cases[rows, {_, k_kJ2, c_} :> c k]] /. kJ2 -> j2 /. vrules;
  twoL = twoL /. V[a__] :> mval[V[a]];
  If[! FreeQ[twoL, Missing], Print["unknown master in ", lb]];
  oneL = Total[Cases[rows, {_, k : (_kCT | _kL1), c_} :> c k]] /. {kCT -> T1, kL1 -> T1};
  s2L = If[twoL === 0, 0, Normal[Series[Exp[2 EulerGamma ep] (twoL /. d -> 4 - 2 ep /. S111 -> S111ser Exp[-2 EulerGamma ep]), {ep, 0, 0}]]];
  s1v = If[oneL === 0, 0, ser[oneL, 1, 0]];
  tot = Collect[Expand[(s2L + s1v) /. zr], ep, Simplify];
  res[lb] = tot;
  Print[lb, ":  two-loop = ", Collect[Expand[s2L /. zr], ep, Simplify]];
  Print[lb, ":  CT/1-loop = ", Collect[Expand[s1v /. zr], ep, Simplify]];
  Print[lb, ":  total = ", tot];
, {lb, labels}];
Put[res, StringReplace[First[files], ".m" -> "_eval.m"]];
