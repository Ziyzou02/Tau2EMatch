(* Joint determination of the KITE Laurent coefficients K_n = m[KITE, n] (n = -3..0; K_{-4} = 1/6) from
   independent evaluations of different integrands:
     - pySecDec direct KITE (secdec/J19_result.json; geometric and iterative sector decomposition)
     - pySecDec direct j[1,1,2,1,1,0,1,1] (KITEd3) and j[1,1,1,1,1,1,1,1] (TOP), related to KITE by the FIRE reduction
     - Gegenbauer D=4 value of the finite j[2,2,1,1,1,0,1,1] (F1)
   Each datum: value_n = sum_m w_{n m} K_m + rest_n, rest from the non-KITE masters (results/masters_values.m).
   Weighted least squares; prints the individual determinations, the fit, chi^2 and the fitted errors. *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
Get["results/masters_values.m"];
{mc1, rc1} = Get["ibp/F4a/chk_reduction.m"];
{mc2, rc2} = Get["ibp/F4a/chk2_reduction.m"];
kite = j[F4a, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0];
cls[t_List] := Which[
   MemberQ[{{0,1,1,1,1,0,0,0}, {1,0,1,1,1,0,0,0}, {1,1,1,0,1,0,0,0}, {1,1,1,1,0,0,0,0}}, t], "A0^4",
   MemberQ[{{0,1,0,1,1,0,1,1}, {0,1,1,0,1,1,1,0}, {0,1,1,1,0,1,0,1}, {1,0,0,1,1,0,1,1}, {1,0,1,0,1,1,1,0},
            {1,0,1,1,0,1,0,1}, {1,1,0,0,1,0,1,1}, {1,1,0,1,0,0,1,1}, {1,1,1,0,0,0,1,1}}, t], "A0*Ta",
   t === {1,1,0,1,1,0,1,1}, "RING",
   MemberQ[{{1,1,1,0,1,0,1,0}, {1,1,1,1,0,0,0,1}}, t], "BAN5",
   MemberQ[{{1,1,1,0,2,0,1,0}, {1,1,1,2,0,0,0,1}, {1,1,2,0,1,0,1,0}, {1,1,2,1,0,0,0,1}, {1,2,1,0,1,0,1,0},
            {1,2,1,1,0,0,0,1}}, t], "BAN5d",
   t === {1,1,1,1,1,0,0,0}, "A0*BAN4", True, "UNKNOWN"];
val[j[F4a, a__]] := Sum[m[cls[{a}[[1 ;; 8]]], n] ep^n, {n, -6, 4}];
Kser = Sum[K[n] ep^n, {n, -4, 4}];
relation[int_, rc_, mc_] := Module[{r = Expand[int /. rc], ck, rest},
  ck = Coefficient[r, kite] /. d -> 4 - 2 ep;
  rest = Sum[If[mm === kite, 0, Normal[Series[(Coefficient[r, mm] /. d -> 4 - 2 ep) val[mm], {ep, 0, 0}]]], {mm, mc}];
  Expand[Normal[Series[ck Kser, {ep, 0, 0}]] + (rest /. mnum)]];
rKd3 = relation[j[F4a, 1, 1, 2, 1, 1, 0, 1, 1, 0, 0], rc1, mc1];
rTop = relation[j[F4a, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0], rc1, mc1];
rF1 = relation[j[F4a, 2, 2, 1, 1, 1, 0, 1, 1, 0, 0], rc2, mc2];
rd[file_] := Module[{s = Import[file, "RawJSON"], t}, t = First[Values[s["sums"]]];
   Association[(ToExpression[StringReplace[#, {"(" -> "", ",)" -> "", ")" -> ""}]] -> {t[#][[1, 1]], t[#][[2, 1]]}) & /@ Keys[t]]];
j19 = rd["secdec/J19_result.json"]; j19it = rd["secdec/J19it_result.json"]; kd3 = rd["secdec/KITEd3_result.json"]; top = rd["secdec/TOP_result.json"];
(* Recomputed scalar; the numerical uncertainty contains an explicitly assigned quadrature allowance. *)
f1 = Import["results/gegen_F1.json", "RawJSON"];
f1val = f1["minkowski"]; f1err = f1["absolute_error"];
eqs = {};
Do[AppendTo[eqs, {K[n] - 0, j19[n], "J19 direct eps^" <> ToString[n]}], {n, -3, 0}];
Do[AppendTo[eqs, {K[n] - 0, j19it[n], "J19 iterative-decomposition eps^" <> ToString[n]}], {n, -3, 0}];
Do[AppendTo[eqs, {Coefficient[rKd3, ep, n], kd3[n], "KITEd3 eps^" <> ToString[n]}], {n, -2, 0}];
Do[AppendTo[eqs, {Coefficient[rTop, ep, n], top[n], "TOP eps^" <> ToString[n]}], {n, -2, 0}];
AppendTo[eqs, {Coefficient[rF1, ep, 0], {f1val, f1err}, "F1 Gegenbauer eps^0"}];
eqs = eqs /. K[-4] -> 1/6;
unk = {K[-3], K[-2], K[-1], K[0]};
Print["relations (value = linear form in K):"];
Do[Print["  ", e[[3]], ": ", N[e[[2]], 15], "  =  ", Expand[e[[1]]]], {e, eqs}];
A = Table[Coefficient[e[[1]], u], {e, eqs}, {u, unk}];
b = Table[e[[2, 1]] - (e[[1]] /. Thread[unk -> 0]), {e, eqs}];
sig = Table[e[[2, 2]], {e, eqs}];
Wm = DiagonalMatrix[1/sig^2];
cov = Inverse[Transpose[A].Wm.A];
sol = cov.Transpose[A].Wm.b;
chi2 = (A.sol - b).Wm.(A.sol - b);
Print["fit: ", Table[{unk[[i]], NumberForm[sol[[i]], 15], ScientificForm[Sqrt[cov[[i, i]]], 2]}, {i, 4}]];
Print["chi2 = ", chi2, " for ", Length[eqs] - 4, " d.o.f.;  pulls: ", Table[{eqs[[i, 3]], (A[[i]].sol - b[[i]])/sig[[i]]}, {i, Length[eqs]}]];
Put[{unk, sol, cov, chi2}, "results/kite_fit.m"];
(* export: errors inflated by sqrt(chi2'/dof') computed without the J19 eps^0 datum (K_0 does not enter B_SP) *)
sel = Select[Range[Length[eqs]], eqs[[#, 3]] =!= "J19 direct eps^0" &];
A2 = A[[sel]]; b2 = b[[sel]]; s2 = sig[[sel]]; W2 = DiagonalMatrix[1/s2^2];
cov2 = Inverse[Transpose[A2].W2.A2]; sol2 = cov2.Transpose[A2].W2.b2;
chi22 = (A2.sol2 - b2).W2.(A2.sol2 - b2); dof2 = Length[sel] - 4;
infl = Max[1, Sqrt[chi22/dof2]];
Print["without J19 eps^0: chi2 = ", chi22, " / ", dof2, " dof; inflation ", infl];
Print["exported: ", Table[{unk[[i]], NumberForm[sol2[[i]], 15], ScientificForm[infl Sqrt[cov2[[i, i]]], 2]}, {i, 4}]];
Export["results/kite_fit.json", <|"K-4" -> {1/6., 0.}, Sequence @@ Table[("K" <> ToString[i - 4]) -> {sol2[[i]], infl Sqrt[cov2[[i, i]]]}, {i, 4}],
   "chi2" -> chi22, "dof" -> dof2, "inflation" -> infl|>, "JSON"];
