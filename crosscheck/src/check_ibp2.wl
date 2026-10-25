(* Cross-check of the FIRE reduction (no LiteRed) and of the master values: reducible F4a integrals evaluated
   (a) directly with pySecDec and (b) from their FIRE reduction onto the masters with the values of
   results/masters_values.m (Bessel/ring/analytic masters + pySecDec KITE).  Usage: wolframscript -file src/check_ibp.wl *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
{mc, rc} = Get["ibp/F4a/chk2_reduction.m"];
Get["results/masters_values.m"];
cls[t_List] := Which[
   MemberQ[{{0,1,1,1,1,0,0,0}, {1,0,1,1,1,0,0,0}, {1,1,1,0,1,0,0,0}, {1,1,1,1,0,0,0,0}}, t], "A0^4",
   MemberQ[{{0,1,0,1,1,0,1,1}, {0,1,1,0,1,1,1,0}, {0,1,1,1,0,1,0,1}, {1,0,0,1,1,0,1,1}, {1,0,1,0,1,1,1,0},
            {1,0,1,1,0,1,0,1}, {1,1,0,0,1,0,1,1}, {1,1,0,1,0,0,1,1}, {1,1,1,0,0,0,1,1}}, t], "A0*Ta",
   t === {1,1,0,1,1,0,1,1}, "RING",
   MemberQ[{{1,1,1,0,1,0,1,0}, {1,1,1,1,0,0,0,1}}, t], "BAN5",
   MemberQ[{{1,1,1,0,2,0,1,0}, {1,1,1,2,0,0,0,1}, {1,1,2,0,1,0,1,0}, {1,1,2,1,0,0,0,1}, {1,2,1,0,1,0,1,0},
            {1,2,1,1,0,0,0,1}}, t], "BAN5d",
   t === {1,1,1,1,1,0,0,0}, "A0*BAN4",
   t === {1,1,1,1,1,0,1,1}, "KITE", True, "UNKNOWN"];
val[j[F4a, a__]] := Sum[m[cls[{a}[[1 ;; 8]]], n] ep^n, {n, -6, 4}];
ev[int_] := Module[{r = Expand[int /. rc], s},
  s = Sum[Normal[Series[(Coefficient[r, mm] /. d -> 4 - 2 ep) val[mm], {ep, 0, 0}]], {mm, mc}];
  s = Expand[s /. mnum];
  Table[{n, N[Coefficient[s, ep, n], 14], Cases[Coefficient[s, ep, n], _m, Infinity]}, {n, -4, 0}]];
Do[Print[int, ": ", ev[int]], {int, {j[F4a, 2, 2, 1, 1, 1, 0, 1, 1, 0, 0], j[F4a, 2, 2, 2, 1, 1, 0, 1, 1, 0, 0], j[F4a, 2, 2, 1, 2, 1, 0, 1, 1, 0, 0], j[F4a, 2, 2, 2, 2, 2, 0, 1, 1, 0, 0]}}];
(* KITE coefficient in each reduction (pySecDec errors of KITE propagate with these weights) *)
Do[Print["KITE weight in ", int, ": ", Normal[Series[Coefficient[Expand[int /. rc], j[F4a, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0]] /. d -> 4 - 2 ep, {ep, 0, 2}]]],
   {int, {j[F4a, 1, 1, 2, 1, 1, 0, 1, 1, 0, 0], j[F4a, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0]}}];
