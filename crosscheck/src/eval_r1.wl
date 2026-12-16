(* r1^(3): three-loop MS0 d_e projection of Etilde1 (f = e) = bare (18 diagrams) + CT1 (one-loop tau-e pole x two-loop Btilde ME).
   Units: d_e / (m a^3), a = e^2/(16 pi^2), Q_e = Q_tau = -1.
   bare:  d_e = i m (a1 - i b2) a^3                   (couplings e^6 Q_e^3 Q_tau^3 = 1, loop factor (i/16pi^2)^3)
   ME2:   <Btilde_nh>^(2) = (a1 - i b2)_nh  m e^3 Q_tau^2 Q_e/(16pi^2)^2   (unit coefficient of Btilde in L)
   CT1:   d_e = -C (a/eps) sum_nh s_nh(4) <Btilde_nh>^(2),  C = i e Q_e  ->  i * sum_nh (-s_nh(4)) (a1 - i b2)_nh /eps * (-1)
          (explicit: -(i e Q_e)(a/eps)(s)(a1-ib2) m e^3 Qt^2 Qe/(16pi^2)^2 = -i s (a1-ib2)/eps * Qe^2 Qt^2 * Qe * Qe ... evaluated below) *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
{masters, rules} = Get["ibp/F3/e1_reduction.m"]; rd = Dispatch[rules];
data = Get["results/e1_three_all.m"];
A0 = -Gamma[-1 + ep];
M2 = Gamma[ep] Gamma[1 - ep]^2 Gamma[-2 + 3 ep] Gamma[-1 + 2 ep]^2/(Gamma[2 - ep] Gamma[-2 + 4 ep]);
mval = {j[F3, 1, 1, 1, 0, 0, 0] -> A0^3, j[F3, 0, 1, 1, 1, 0, 1] -> M2, j[F3, 1, 0, 1, 1, 1, 0] -> M2, j[F3, 1, 1, 0, 0, 1, 1] -> M2};
zr = {PolyGamma[2, 1] -> -2 Zeta[3], PolyGamma[2, 2] -> 2 - 2 Zeta[3], PolyGamma[4, 1] -> -24 Zeta[5], PolyGamma[4, 2] -> 24 - 24 Zeta[5], PolyGamma[3, 1] -> Pi^4/15, PolyGamma[3, 2] -> Pi^4/15 - 6};
Print["masters: ", masters];
amp[pj_] := Total[Cases[data, {pj, F3, idx_, c_} :> c j[F3, Sequence @@ idx]]];
pr = Association[# -> Collect[amp[#] /. rd, masters, Together] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
b1 = -(1/288) (5 pr["t1"] - pr["t2"] - pr["t3"]); b2 = -(1/288) (-pr["t1"] + 5 pr["t2"] - pr["t3"]);
b3 = -(1/288) (-pr["t1"] - pr["t2"] + 5 pr["t3"]); b4 = -pr["t4"]/96;
ser3[x_, n_] := Collect[Simplify[Normal[Series[(x /. mval /. d -> 4 - 2 ep) Exp[3 EulerGamma ep], {ep, 0, n}]] /. zr], ep, Simplify];
rbare = I (pr["a1"] - I b2);
rbareS = ser3[rbare, 1];
Print["bare: r = ", rbareS];
Print["Ward (bare): a2 = ", ser3[pr["a2"], 1], " ; b3 = ", ser3[b3, 1], " ; b4 = ", ser3[b4, 1], " ; b1+b2 = ", ser3[b1 + b2, 1]];
(* two-loop Btilde matrix elements, closed-form F2 *)
d2 = Get["results/me2_Btilde.m"];
VE[a_, b_, c_] := Gamma[a + b + c - d] Gamma[a + c - d/2] Gamma[b + c - d/2] Gamma[d/2 - c]/(Gamma[a] Gamma[b] Gamma[d/2] Gamma[a + b + 2 c - d]);
jF2[a_, b_, c_] := If[a <= 0 || b <= 0, 0, (-1)^(a + b + c) VE[a, b, c]];
ser2[x_, n_] := Collect[Simplify[Normal[Series[Exp[2 EulerGamma ep] (x /. d -> 4 - 2 ep), {ep, 0, n}]] /. zr], ep, Simplify];
me[nh_] := Module[{p2, B2, B3, B4, B1},
  p2 = Association[# -> Total[Cases[d2, {nh[[1]], nh[[2]], #, {a_, b_, c_}, cf_} :> cf jF2[a, b, c]]] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
  B1 = -(1/288) (5 p2["t1"] - p2["t2"] - p2["t3"]); B2 = -(1/288) (-p2["t1"] + 5 p2["t2"] - p2["t3"]);
  B3 = -(1/288) (-p2["t1"] - p2["t2"] + 5 p2["t3"]); B4 = -p2["t4"]/96;
  {ser2[p2["a1"] - I B2, 2], ser2[p2["a2"], 1], ser2[B3, 1], ser2[B4, 1], ser2[B1 + B2, 1]}];
mes = Association[];
Do[mes[nh] = me[nh]; Print["ME2 Btilde", nh, ": (a1 - i b2) = ", mes[nh][[1]], "   Ward a2,b3,b4,b1+b2: ", Rest[mes[nh]]], {nh, {{3, 1}, {3, 3}}}];
(* CT1: s_31 = s_33 = -1 (charge factor Q_e Q_tau = 1), from results/ct1_poles.json (total) *)
s = <|{3, 1} -> -1, {3, 3} -> -1|>;
(* d_e(CT1) = -(i e Q_e) (a/eps) s (a1 - i b2) m e^3 Qt^2 Qe/(16pi^2)^2 = -i Qe^2 Qt^2 s (a1-ib2)/eps  m a^3  (Qe^2 Qt^2 = 1) *)
ct1 = Sum[-I s[nh] mes[nh][[1]]/ep, {nh, Keys[s]}];
ct1 = Collect[Expand[ct1], ep, Simplify];
Print["CT1: r = ", ct1];
r1 = Collect[Expand[rbareS + ct1], ep, Simplify];
Print["r1 (bare + CT1) = ", r1];
Print["r1 eps^0 = ", Coefficient[r1, ep, 0], " = ", N[Coefficient[r1, ep, 0], 20]];
Print["r1 eps^-1 = ", Coefficient[r1, ep, -1]];
Put[{rbare, rbareS, mes, ct1, r1}, "results/r1.m"];

If[!TrueQ[FullSimplify[Coefficient[r1, ep, 0] - 23/9 - 48 Zeta[3]] === 0],
    Print["E1 finite projection disagrees with the manuscript"]; Exit[2]];
