(* c1_g0_4: gauge-parameter check.  Assembles Ztilde_11^(2), Ztilde_{1,31}^(2) and Ztilde_PP^(2) from the runs of one
   covariant gauge (file suffix, e.g. "_xi0"), with Z_2 and all one-loop deltas taken from the same gauge.
   usage: wolframscript -file src/assemble_gauge.wl <suffix>
   Gauge-invariant operators: the results must equal the Feynman-gauge constants displayed below. *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
sfx = Rest[$ScriptCommandLine][[1]];
f[name_] := "results/" <> name <> sfx <> "_eval.m";
pole[x_] := Module[{s = Expand[x]}, Sum[Coefficient[s, ep, -k] ep^-k, {k, 1, 4}]];
cf[x_, k_] := Coefficient[Expand[x], ep, k];
(* Z_2 from the self-energy (amplitude A = -i Sigma; 'p' = 4 P2 A_V, Sigma = i A) *)
se1 = Get[f["test_se_1loop"]]; se2 = Get[f["test_se_2loop"]];
Z21 = pole[I se1["p"]/(4 P2)]; Z22 = pole[I se2["p"]/(4 P2)];
Z31h = -2/ep; Z32h = -2/ep^2 - 3/ep;           (* Z_3^(1/2), gauge independent, N_f = 3 *)
Zf1 = Expand[Z21 + Z31h]; Zf2 = Expand[Z22 + Z32h + Z21 Z31h];
Print["gauge ", sfx, ":  Z2^(1) = ", Z21, ", Z2^(2) = ", Z22, ",  Z_f^(1) = ", Zf1, ", Z_f^(2) = ", Zf2];
(* E1 self-renormalisation *)
g1 = Get[f["e1_tta_1loop"]]["E1"]; d1 = -pole[g1/(16 ep PQ^2)];
gA = Get[f["e1_tta_2loop_A"]]["E1"]; gB = Get[f["e1_tta_2loop_B_part0"]]["E1"];
d2 = -pole[(gA + gB)/(16 ep PQ^2)];
Z11one = Expand[Zf1 - d1]; Z11two = Expand[Zf2 - Zf1 d1 - d2 + d1^2];
Print["Ztilde_11^(1) = ", Z11one, "   Ztilde_11^(2) = ", Z11two, "   (Feynman: 22/3 ; 266/(9 ep^2) + 1379/(27 ep))"];
(* E1 -> E31 *)
t1 = Get[f["e1_ttee_1loop"]]; c31one = pole[Expand[Normal[Series[t1["B31"]/(384 ((4 - 2 ep) - 4)), {ep, 0, 0}]]]];
del1 = c31one/6;
tt = Get[f["e1_ttee_2loop_part0"]]; c31two = Expand[tt["B31"]/(-768 ep)];
del2 = pole[c31two]/6;
Zinv1 = del1; Zinv2 = Expand[del2 - 2 Z21 del1];      (* (Z^-1)_{1,31} = delta_{1,31} / Z2^2 *)
Z131one = Expand[-Zinv1]; Z131two = Expand[Z11one Z131one - Zinv2];
Print["Ztilde_{1,31}^(1) = ", Z131one, "   Ztilde_{1,31}^(2) = ", Z131two, "   (Feynman: 1/6 ; 10/(9 ep^2) + 19/(54 ep))"];
(* O_eD *)
o1 = Get[f["oed_two_1loop"]]; dP1 = pole[Expand[Simplify[o1["T2"]/(-2 Q2 (Q2 - 4 mm^2))]]];
oX = Get[f["oed_two_2loop_X"]]; oW = Get[f["oed_two_2loop_W_part0"]];
x2 = Expand[Simplify[(oX["T2"] + oW["T2"])/(-2 Q2 (Q2 - 4 mm^2))]];
dP2 = pole[x2];
ZPPone = Expand[Zf1 - dP1]; ZPPtwo = Expand[Zf2 - Zf1 dP1 - dP2 + dP1^2];
Print["Ztilde_PP^(1) = ", ZPPone, "   Ztilde_PP^(2) = ", ZPPtwo, "   (Feynman: -7 ; 21/(2 ep^2) + 217/(12 ep))"];
Print["  T1, T3 poles (X+W): ", pole[Lookup[oX, "T1", 0] + Lookup[oW, "T1", 0]], " ; ", pole[Lookup[oX, "T3", 0] + Lookup[oW, "T3", 0]]];
ok = {Z11one === 22/(3 ep), Z11two === Expand[266/(9 ep^2) + 1379/(27 ep)], Z131one === 1/(6 ep),
  Z131two === Expand[10/(9 ep^2) + 19/(54 ep)], ZPPone === -7/ep, ZPPtwo === Expand[21/(2 ep^2) + 217/(12 ep)]};
Print["equal to the Feynman-gauge constants: ", ok, " -> ", If[And @@ ok, "GAUGE CHECK PASSED", "GAUGE CHECK FAILED"]];
