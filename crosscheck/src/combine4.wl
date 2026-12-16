(* Four-loop C_SP -> d_e matching coefficient in MS0 (pole-only subtraction), conventions of conventions.md.
   Input : results/four_all.m (src/collect4.py), FIRE reductions ibp/F4a/<tag>_reduction.m, ibp/F3/<tag>_reduction.m,
           numeric F4a master Laurent coefficients results/masters_values.m (symbols m[class, n]).
   Normalisation: B_SP = (a1 - I b2)/128 for Qt^4 Qe^3 = -1 (see ../conventions.md, three-loop T = (I/64)(a1 - I b2)).
   MSbar: four-loop integrals e^{4 gamma eps} J4 (bare 1+3, 2+2), CT1-inserted three-loop e^{3 gamma eps} J3,
   CT2-inserted two-loop e^{2 gamma eps} J2 (CT2 coefficients contain e^{2 gamma eps} of the subgraph).
   Usage: wolframscript -file src/combine4.wl <F4a tag> <F3 tag> *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
args = $ScriptCommandLine;
tag4 = If[Length[args] >= 2, args[[2]], "r1"]; tag3 = If[Length[args] >= 3, args[[3]], "r1"];
t0 = AbsoluteTime[];
(* several reduction tags may be given comma-separated (tables of disjoint target sets with the same masters) *)
loadRed[fam_, tags_] := Module[{lst = Get["ibp/" <> fam <> "/" <> # <> "_reduction.m"] & /@ StringSplit[tags, ","]},
  {Union @@ (First /@ lst), Join @@ (Last /@ lst)}];
{m4, r4} = loadRed["F4a", tag4];
{m3, r3} = loadRed["F3", tag3];
(* 2+2 sector: F4b family reduced in F4b (ibp/F4b/r1); the F4b masters carry no ISP and are mapped onto F4a
   integrals by the momentum relabelling of src/prepare_f4b_images.wl: F4a lines (1..8) = F4b lines (4,5,2,3,1,8,7,6) *)
{mB, rB} = loadRed["F4b", "r1"]; rdB = Dispatch[rB];
If[! AllTrue[mB, #[[10]] == 0 && #[[11]] == 0 &], Print["F4b master with ISP power"]; Exit[8]];
mB2A = (# -> j[F4a, #[[5]], #[[6]], #[[3]], #[[4]], #[[2]], #[[9]], #[[8]], #[[7]], 0, 0]) & /@ mB;
If[Length[m4] =!= 24, Print["unexpected F4a master count ", Length[m4], ": ", m4]];
modeArg = If[Length[args] >= 4, args[[4]], "all"];
data = If[MemberQ[{"a1", "a2", "t1", "t2", "t3", "t4"}, modeArg], Get["results/four_all_" <> modeArg <> ".m"],
          If[modeArg === "load", {}, Get["results/four_all.m"]]];
Print["rows ", Length[data], "  F4a masters ", Length[m4], "  F3 masters ", Length[m3], "  t=", AbsoluteTime[] - t0];
rd4 = Dispatch[r4]; rd3 = Dispatch[r3];
(* check that every integral is covered by the reduction tables *)
ints4 = Union[Cases[data, {_, _, _, _, F4a, idx_, _} :> j[F4a, Sequence @@ idx]]];
ints3 = Union[Cases[data, {_, _, _, _, F3, idx_, _} :> j[F3, Sequence @@ idx]]];
miss4 = Select[ints4, (# /. rd4) === # && ! MemberQ[m4, #] &];
miss3 = Select[ints3, (# /. rd3) === # && ! MemberQ[m3, #] &];
intsB = Union[Cases[data, {_, _, _, _, F4b, idx_, _} :> j[F4b, Sequence @@ idx]]];
missB = Select[intsB, (# /. rdB) === # && ! MemberQ[mB, #] &];
missB2A = Select[Values[mB2A], (# /. rd4) === # && ! MemberQ[m4, #] &];
Print["integrals F4b ", Length[intsB], " missing ", Length[missB], "; F4b-master images not reducible in F4a: ", missB2A];
miss3 = Join[miss3, missB, missB2A];
Print["integrals F4a ", Length[ints4], " missing ", Length[miss4], "; F3 ", Length[ints3], " missing ", Length[miss3]];
If[Length[miss4] + Length[miss3] > 0, Print["MISSING: ", Take[Join[miss4, miss3], UpTo[10]]]; Exit[3]];

(* F4a master classes (../conventions.md) *)
cls[j[F4a, a__]] := Module[{t = {a}[[1 ;; 8]]},
  Which[
   MemberQ[{{0,1,1,1,1,0,0,0}, {1,0,1,1,1,0,0,0}, {1,1,1,0,1,0,0,0}, {1,1,1,1,0,0,0,0}}, t], "A0^4",
   MemberQ[{{0,1,0,1,1,0,1,1}, {0,1,1,0,1,1,1,0}, {0,1,1,1,0,1,0,1}, {1,0,0,1,1,0,1,1}, {1,0,1,0,1,1,1,0},
            {1,0,1,1,0,1,0,1}, {1,1,0,0,1,0,1,1}, {1,1,0,1,0,0,1,1}, {1,1,1,0,0,0,1,1}}, t], "A0*Ta",
   t === {1,1,0,1,1,0,1,1}, "RING",
   MemberQ[{{1,1,1,0,1,0,1,0}, {1,1,1,1,0,0,0,1}}, t], "BAN5",
   MemberQ[{{1,1,1,0,2,0,1,0}, {1,1,1,2,0,0,0,1}, {1,1,2,0,1,0,1,0}, {1,1,2,1,0,0,0,1}, {1,2,1,0,1,0,1,0},
            {1,2,1,1,0,0,0,1}}, t], "BAN5d",
   t === {1,1,1,1,1,0,0,0}, "A0*BAN4",
   t === {1,1,1,1,1,0,1,1}, "KITE",
   True, (Print["UNCLASSIFIED master ", t]; Exit[4])]];
classes = {"A0^4", "A0*Ta", "RING", "BAN5", "BAN5d", "A0*BAN4", "KITE"};
nmax = 8;
mval4 = Association[(# -> Sum[m[#, n] ep^n, {n, -6, nmax}]) & /@ classes];
(* analytic F3 masters and F2 integrals *)
A0 = -Gamma[-1 + ep];
M2 = Gamma[ep] Gamma[1 - ep]^2 Gamma[-2 + 3 ep] Gamma[-1 + 2 ep]^2/(Gamma[2 - ep] Gamma[-2 + 4 ep]);
mval3[j[F3, 1, 1, 1, 0, 0, 0]] := A0^3;
mval3[j[F3, x__]] := M2 /; MemberQ[{{0,1,1,1,0,1}, {1,0,1,1,1,0}, {1,1,0,0,1,1}}, {x}];
mval3[x_] := (Print["UNKNOWN F3 master ", x]; Exit[5]);
VE[a_, b_, c_] := Gamma[a+b+c-dd] Gamma[a+c-dd/2] Gamma[b+c-dd/2] Gamma[dd/2-c]/(Gamma[a] Gamma[b] Gamma[dd/2] Gamma[a+b+2c-dd]);
jF2[a_, b_, c_] := If[a <= 0 || b <= 0, 0, (-1)^(a+b+c) VE[a, b, c]] /. dd -> 4 - 2 ep;

order = 0;
serEp[x_, n_] := Normal[Series[x, {ep, 0, n}]];
(* amplitude of one group of rows -> Laurent series in ep up to ep^order (symbolic m[class,n]) *)
groupSeries[rows_, fam_, Lfac_] := Module[{byInt, lin, tot = 0, msts},
  If[rows === {}, Return[0]];
  If[! AllTrue[rows, #[[5]] === fam &], Print["family mismatch in group"]; Exit[6]];
  (* sum coefficients per integral, then reduce each integral once *)
  byInt = GroupBy[rows, (j[fam, Sequence @@ #[[6]]] &) -> (#[[7]] &), Total];
  msts = If[fam === F3, m3, m4];
  lin = Which[
    fam === F4a, Total[KeyValueMap[#2 (#1 /. rd4) &, byInt]],
    fam === F3, Total[KeyValueMap[#2 (#1 /. rd3) &, byInt]],
    fam === F4b, Expand[Total[KeyValueMap[#2 (#1 /. rdB) &, byInt]] /. mB2A] /. rd4];
  lin = Collect[lin, msts, Together];
  Do[Module[{cf = Coefficient[lin, mst], v},
     If[cf =!= 0,
       cf = Together[cf /. d -> 4 - 2 ep];
       v = If[fam === F3, mval3[mst], mval4[cls[mst]]];
       tot += serEp[serEp[cf, order + 7] * serEp[Exp[Lfac EulerGamma ep], order + 12] * v, order]]],
   {mst, msts}];
  If[! FreeQ[lin /. Thread[msts -> 0], j], Print["non-master integrals left after reduction"]; Exit[7]];
  Expand[tot]];
ct2Series[rows_] := Module[{tot = 0},
  Do[If[r[[5]] === F2, tot += serEp[Together[r[[7]] /. d -> 4 - 2 ep] Exp[2 EulerGamma ep] jF2 @@ r[[6]], order]], {r, rows}];
  Expand[tot]];

projs = {"a1", "a2", "t1", "t2", "t3", "t4"};
(* optional 4th argument: comma-separated projections to compute and save (results/combine4_res_<pj>.m);
   "load" = read all saved projections instead of computing *)
mode = If[Length[args] >= 4, args[[4]], "all"];
todo = Which[mode === "all", projs, mode === "load", {}, True, StringSplit[mode, ","]];
sel[sec_, kinds_, pj_] := Select[data, #[[1]] === sec && MemberQ[kinds, #[[3]]] && #[[4]] === pj &];
res = <||>;
Do[
  res[{"13bare", pj}] = groupSeries[sel["13", {"bare"}, pj], F4a, 4];
  res[{"13ct", pj}] = groupSeries[sel["13", {"ct"}, pj], F3, 3];
  res[{"22ST", pj}] = groupSeries[sel["22", {"ST"}, pj], F4b, 4];
  res[{"22DT", pj}] = groupSeries[sel["22", {"DT"}, pj], F4b, 4];
  res[{"CT2_13", pj}] = ct2Series[sel["CT2", {"13"}, pj]];
  res[{"CT2_22", pj}] = ct2Series[sel["CT2", {"22"}, pj]];
  Put[Association[(# -> res[{#, pj}]) & /@ {"13bare", "13ct", "CT2_13", "22ST", "22DT", "CT2_22"}], "results/combine4_res_" <> pj <> ".m"];
  Print[pj, " done t=", AbsoluteTime[] - t0],
  {pj, todo}];
If[mode =!= "all" && mode =!= "load", Print["saved ", todo, "; exiting"]; Exit[0]];
If[mode === "load",
  Do[Module[{a = Get["results/combine4_res_" <> pj <> ".m"]}, Do[res[{g, pj}] = a[g], {g, Keys[a]}]], {pj, projs}]];
groups = {"13bare", "13ct", "CT2_13", "22ST", "22DT", "CT2_22"};
comb[g_] := Module[{p = Association[(# -> res[{g, #}]) & /@ projs], b1, b2, b3, b4},
  b1 = -(1/288) (5 p["t1"] - p["t2"] - p["t3"]); b2 = -(1/288) (-p["t1"] + 5 p["t2"] - p["t3"]);
  b3 = -(1/288) (-p["t1"] - p["t2"] + 5 p["t3"]); b4 = -p["t4"]/96;
  <|"BSP" -> Expand[(p["a1"] - I b2)/128], "a2" -> p["a2"], "b3" -> b3, "b4" -> b4, "b1+b2" -> Expand[b1 + b2]|>];
out = Association[(# -> comb[#]) & /@ groups];
total = Association[(# -> Expand[Total[out[[All, #]]]]) & /@ {"BSP", "a2", "b3", "b4", "b1+b2"}];
Put[{res, out, total}, "results/combine4_symbolic.m"];
(* numeric evaluation *)
If[FileExistsQ["results/masters_values.m"],
  Get["results/masters_values.m"];   (* defines mnum = {m[cls,n] -> value, ...} and merr = {m[cls,n] -> error} *)
  used = Union[Cases[Values[total], m[_, _], Infinity]];
  missing = Select[used, ! MemberQ[Keys[Association[mnum]], #] &];
  Print["master Laurent coefficients used: ", Length[used], " not available: ", missing];
  numer[x_] := Expand[x /. mnum /. {Zeta[3] -> N[Zeta[3], 40]} // N[#, 30] &];
  err[x_] := Total[Abs[Coefficient[x, #] /. mnum] Lookup[Association[merr], #, 0] & /@ Select[used, MemberQ[Keys[Association[merr]], #] &]];
  Do[Print["== ", g];
     Do[Print["   ", q, ": ", Table[{n, Chop[N[Coefficient[numer[out[g][q]], ep, n], 18], 10^-20]}, {n, -4, 0}]], {q, {"BSP", "a2", "b3", "b4", "b1+b2"}}],
     {g, groups}];
  sectors = <|"1+3" -> {"13bare", "13ct", "CT2_13"}, "2+2" -> {"22ST", "22DT", "CT2_22"}|>;
  Do[Print["== SECTOR ", sc, ": ", Table[{n, Chop[N[Coefficient[numer[Total[out[#]["BSP"] & /@ sectors[sc]]], ep, n], 18], 10^-20]}, {n, -4, 0}]], {sc, Keys[sectors]}];
  Print["== TOTAL"];
  Do[Print["   ", q, ": ", Table[{n, Chop[N[Coefficient[numer[total[q]], ep, n], 18], 10^-20],
                                     N[err[Coefficient[total[q], ep, n]], 3]}, {n, -4, 0}]], {q, {"BSP", "a2", "b3", "b4", "b1+b2"}}];
];
(* mu dependence and locality: group g carries (mu^2/M^2)^{L_g eps}; ell = log(mu^2/M^2) *)
Lg = <|"13bare" -> 4, "22ST" -> 4, "22DT" -> 4, "13ct" -> 3, "CT2_13" -> 2, "CT2_22" -> 2|>;
If[FileExistsQ["results/masters_values.m"],
  muSer[q_] := Expand[Total[Table[Normal[Series[Exp[Lg[g] ep ell] (numer[out[g][q]]), {ep, 0, 0}]], {g, groups}]]];
  bmu = muSer["BSP"];
  Print["== mu dependence of B_SP (ell = log(mu^2/M^2)):"];
  Do[Print["   eps^", n, ": ", Chop[Collect[N[Coefficient[bmu, ep, n], 15], ell], 10^-12]], {n, -4, 0}];
  Print["   pole terms must be ell-independent (locality); finite ell coefficient is the RG prediction check."];
  secSer[gs_] := Expand[Total[Table[Normal[Series[Exp[Lg[g] ep ell] (numer[out[g]["BSP"]]), {ep, 0, 0}]], {g, gs}]]];
  Do[Module[{x = secSer[sectors[sc]]},
     Print["   sector ", sc, ": eps^-2: ", Chop[N[Coefficient[x, ep, -2], 15], 10^-12], "  eps^-1: ", Chop[Collect[N[Coefficient[x, ep, -1], 15], ell], 10^-12],
           "  eps^0: ", Chop[Collect[N[Coefficient[x, ep, 0], 15], ell], 10^-12]]], {sc, Keys[sectors]}];
  Print["   RG reference: -T_ii = -(66 zeta3 - 29)/24 = ", N[-(66 Zeta[3] - 29)/24, 15], " (internal 1+3);  -T_i = -(2 zeta3 - 7/4) = ",
        N[-(2 Zeta[3] - 7/4), 15], " (external 1+3, analytic, not in the rows above)"];
];
Print["time ", AbsoluteTime[] - t0];
