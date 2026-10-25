(* c1_g0_4: assembly of the g0^4 coefficient of c1 from the pieces computed in this directory.
   usage: wolframscript -file src/assemble.wl <A_eval.m> <B_eval.m> <ttee_eval.m> <oed_eval.m> [<oed_eval2.m> ...]
   Conventions (../../conventions.md): a = e^2/(16 pi^2) (renormalised MSbar e), Z's in O_0 = Z [O], one-loop values
     z11 = 22/3, w1 = Z_{1,31}^(1) = 1/6 (units e a), zPP = -7 (z_v = -4), Z_e = 1 + 2a/ep + a^2 (6/ep^2 + 3/ep).
   Formula (../../conventions.md, F-formalism T Ztilde = Z F, condition r1 + F_{1P}^(3)(0) + sum_x F_{1x} r_x = 0):
     c1^(2) = 3/19 [ r1 + c1^(1) (2 z_e21 + p21 + Kterm - z11_21) - c3^(1) w21 - w1 c3^(2) ],  c3^(2) = 0 (paper). *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
args = Rest[$ScriptCommandLine];
{fA, fB, fT} = args[[1 ;; 3]]; fO = args[[4 ;;]];
pole[x_] := Module[{s = Expand[x]}, Sum[Coefficient[s, ep, -k] ep^-k, {k, 1, 4}]];
cf[x_, k_] := Coefficient[Expand[x], ep, k];

(* ---------------- E1 self-renormalisation (norm of the E1 tree: -8 PQ^2 (D-4) = 16 ep PQ^2) ---------------- *)
evA = Get[fA]; evB = Get[fB];
gA = Expand[evA["E1"]/(16 ep PQ^2)]; gB = Expand[evB["E1"]/(16 ep PQ^2)];
Print["E1 class A  R-bar G / tree (poles): ", pole[gA]];
Print["E1 class B  R-bar G / tree (poles): ", pole[gB]];
Print["  PQ-free check (A, B): ", FreeQ[{pole[gA], pole[gB]}, PQ]];
Zf1 = -3/ep; Zf2 = 1/(2 ep^2) + 3/(4 ep);
d1 = -31/(3 ep); d2 = -pole[gA + gB];
Z11two = Expand[Zf2 - Zf1 d1 - d2 + d1^2];
Print["Ztilde_11^(2) = ", Z11two];
(* four-tau feedback: E1 -> Btilde_{n,h}^{tautau} (one-loop poles c, same Dirac algebra as tau-e: results/e1_ttee_1loop_eval.m)
   and back by the open penguin (poles v: results/e1_pen4_B<nh>_eval.m);  z11_22 = z11 (2 z11 + 8)/4 - (1/2) sum c v *)
one4 = Get["results/e1_ttee_1loop_eval.m"];
cnh = <|"B31" -> pole[Expand[Normal[Series[one4["B31"]/(384 (-2 ep)), {ep, 0, 0}]]]],
        "B33" -> pole[Expand[Normal[Series[one4["B33"]/(96 (-2 - 2 ep) (-1 - 2 ep) (-2 ep)), {ep, 0, 0}]]]]|>;
vnh = <|"B31" -> pole[Expand[Get["results/e1_pen4_B31_eval.m"]["E1"]/(16 ep PQ^2)]],
        "B33" -> pole[Expand[Get["results/e1_pen4_B33_eval.m"]["E1"]/(16 ep PQ^2)]]|>;
scv = Total[Table[Coefficient[cnh[k], ep, -1] Coefficient[vnh[k], ep, -1], {k, {"B31", "B33"}}]];
Print["  one-loop E1->Btilde^tautau poles c = ", cnh, "  open penguins v = ", vnh, "  sum c v = ", scv];
Print["  RG expectation for the double pole, z11 (2 z11 + 8)/4 - (1/2) sum c v = ", 22/3 (2 22/3 + 8)/4 - scv/2,
  " (without the four-tau feedback ", 22/3 (2 22/3 + 8)/4, ") ; computed ", cf[Z11two, -2]];
z11s = cf[Z11two, -1];

(* ---------------- E1 -> E31 (Btilde_{3,1} norm 384 (D-4) = -768 ep) ---------------- *)
evT = Get[fT];
c31 = Expand[evT["B31"]/(-768 ep)];
Print["E1 four-fermion  c31^(2) (poles): ", pole[c31]];
del1 = -1/(6 ep); del2 = pole[c31]/6;
Zinv2 = Expand[del2 + 2/ep del1];
Z131two = Expand[-Zinv2 - del1 (22/3)/ep];
Print["Ztilde_{1,31}^(2) (units e a^2) = ", Z131two];
Print["  RG expectation (Z_{1,31} propto mu^eps e): w1 (12 + 2 z11 + 2 z_{31,31})/4 = ", 1/6 (12 + 2 22/3)/4, " ; computed ", cf[Z131two, -2]];
w21 = cf[Z131two, -1];
(* B33 channel: Z_{1,33}^(2) = (Z^(1))^2_{1,33} - (Z^-1)^(2)_{1,33}, one-loop z_{33,33} = 24, z_{31,33} = 0 (src/e3_one.py) *)
c33 = Expand[Normal[Series[evT["B33"]/(96 (-2 - 2 ep) (-1 - 2 ep) (-2 ep)), {ep, 0, 0}]]];
d33two = pole[c33]/6; Zinv33 = Expand[d33two + 2/ep (-1/(6 ep))];
Z133two = Expand[(22/3 1/6 + 1/6 24)/ep^2 - Zinv33];
Print["Ztilde_{1,33}^(2) (units e a^2) = ", Z133two, "   RG expectation w1 (12 + 2 z11 + 2 z_{33,33})/4 = ",
  1/6 (12 + 2 22/3 + 2 24)/4, " ; computed ", cf[Z133two, -2]];

(* ---------------- O_eD self-renormalisation: x2 = T2/(-2 Q2 (Q2 - 4 mm^2)), tree x2 = -1 ---------------- *)
evO = Merge[Get /@ fO, Total];
x2 = Expand[Simplify[evO["T2"]/(-2 Q2 (Q2 - 4 mm^2))]];
Print["O_eD two-loop x2 (poles): ", pole[x2], "   Q2/mm-free: ", FreeQ[pole[x2], Q2 | mm]];
Print["  T1, T3 poles: ", pole[Lookup[evO, "T1", 0]], " ; ", pole[Lookup[evO, "T3", 0]]];
dP1 = 4/ep; dP2 = pole[x2];      (* delta = -K[ratio], ratio = x2/x2tree = -x2 *)
ZPPtwo = Expand[Zf2 - Zf1 dP1 - dP2 + dP1^2];
Print["Ztilde_PP^(2) = ", ZPPtwo];
Print["  RG expectation for the double pole, zPP (2 zPP + 8)/4 = ", -7 (2 (-7) + 8)/4, " ; computed ", cf[ZPPtwo, -2]];
p21 = cf[ZPPtwo, -1];

(* ---------------- assembly ---------------- *)
r1 = 23/9 + 48 Zeta[3]; c11 = -12/155; c31v = 24/5; w1 = 1/6; ze21 = 3; Kterm = 8/3; c32 = 0;
c12 = 3/19 (r1 + c11 (2 ze21 + p21 + Kterm - z11s) - c31v w21 - w1 c32);
claim = (66960 Zeta[3] + 3836)/8835;  (* Current c1^(2) target; output key "claim" is part of the existing I/O. *)
Print["inputs: r1 = ", r1, ", z11_21 = ", z11s, ", w21 = ", w21, ", p21 = ", p21, ", Kterm = ", Kterm];
Print["c1^(2) = ", Simplify[c12], " = ", N[c12, 20]];
Print["current c1^(2) target = ", claim, " = ", N[claim, 20]];
Print["difference c1^(2) - current target = ", Simplify[c12 - claim], " = ", N[c12 - claim, 20]];
Print["VERDICT: ", If[Simplify[c12 - claim] === 0, "PASS", "FAIL"]];
Put[<|"Z11two" -> Z11two, "Z131two" -> Z131two, "ZPPtwo" -> ZPPtwo, "z11_21" -> z11s, "w21" -> w21, "p21" -> p21,
  "Kterm" -> Kterm, "r1" -> r1, "c1_2" -> Simplify[c12], "claim" -> claim|>, "results/assemble.m"];
