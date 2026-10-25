(* Post-processing of freshly captured zmd_onshell.wl stdout (FeynCalc on-shell UV poles of the 1PI dipole-insertion vertex).
   Plain Mathematica, no FeynCalc: spinor structures are replaced by symbols
   V = ubar(p2) gamma^mu u(p), U = ubar(p2) u(p), pm = p^mu, p2m = p2^mu, x = p.p2.
   Tree structure T = ubar i sigma^{mu nu} q_nu u = 2 m V - U (pm + p2m).  *)
args = Rest[$ScriptCommandLine];
If[Length[args] > 1, Print["Usage: zmd_post.wl [fresh on-shell stdout file]"]; Exit[2]];
source = If[Length[args] == 1, First[args], FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "logs", "zmd_onshell.log"}]];
If[! FileExistsQ[source], Print["Missing fresh zmd_onshell output; run: python run.py --stage zmd --execute"]; Exit[2]];
lines = ReadList[source, String];
lines = Select[lines, StringStartsQ[#, "InputForm["] &];
Print["nlines ", Length[lines]];
conv[s_] := Module[{e},
  e = ToExpression[StringReplace[s, {"InputForm[" ~~ x__ ~~ "]" ~~ EndOfString :> x}]];
  e = e /. {Dot[Spinor[__], DiracGamma[__], Spinor[__]] -> V, Dot[Spinor[__], Spinor[__]] -> U};
  e = e /. {Pair[LorentzIndex[mu, D], Momentum[p, D]] -> pm, Pair[LorentzIndex[mu, D], Momentum[p2, D]] -> p2m,
            Pair[Momentum[p, D], Momentum[p2, D]] -> x};
  e];
exprs = conv /@ lines[[1 ;; 3]];
Print["free symbols ", Union[Cases[exprs, _Symbol, Infinity]]];
(* express pm = (P + Q)/2, p2m = (P - Q)/2 with P = p+p2, Qm = p2 - p ; U P = 2 m V - T *)
toT[e_] := Module[{f},
  f = e /. {pm -> (PP - QQ)/2, p2m -> (PP + QQ)/2};
  f = Expand[f] /. {U PP -> 2 m V - T};
  Collect[Expand[f], {V, T, U QQ}, Simplify]];
res = toT /@ exprs;
Do[Print["diagram ", {"A", "B", "C"}[[k]], ": ", InputForm[res[[k]]]], {k, 3}];
sum = Collect[Expand[Total[res]], {V, T, U QQ}, Simplify];
Print["sum: ", InputForm[sum]];
pole[e_] := Simplify[Coefficient[Normal[Series[e (D - 4), {D, 4, 0}]], D, 0] /. D -> 4];
(* pole coefficients in units of e^2 Q^2/(16 pi^2 eps), D = 4 - 2 eps:  1/(D-4) = -1/(2 eps) *)
unit = e^2 Q^2/(16 Pi^2);
Do[Print["pole/(e^2Q^2/(16pi^2 eps)) ", {"A", "B", "C", "sum"}[[k]], ": ",
   InputForm[Simplify[Collect[Expand[pole[Join[res, {sum}][[k]]] (-1/2)/unit], {V, T, U QQ}, Simplify]]]], {k, 4}];
