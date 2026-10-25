(* Evaluation of fl2 integral keys (Minkowski, d^Dk/(i pi^{D/2}) per loop, aux mass 1, MSbar e^{gamma eps} per loop).
   j2[s, {m1,a1},{m2,a2},{m3,a3}]: chains k1, k2, k1 + s k2 ; m = 1 massive (k^2-1), 0 massless ; a <= 0: numerator (k^2-m^2)^(-a)
   ct1[a]: one-loop massive tadpole 1/(k^2-1)^a.
   V111 integrals (three massive chains) via FIRE tables ibp/V3/v3_reduction.m (masters V[1,1,0]=A0^2, V[1,1,1]=S111).
   S111: e^{2 gamma eps} S111 = 3/(2 eps^2) + 9/(2 eps) + s0 + s1 eps + s2 eps^2 (s0 = 21/2 - 2 Sqrt[3] Cl2(pi/3) + 3/2 zeta2, kept symbolic) *)
T1[a_] := If[a <= 0, 0, (-1)^a Gamma[a - d/2]/Gamma[a]];
VE[a_, b_, c_] := (-1)^(a + b + c) Gamma[a + b + c - d] Gamma[a + c - d/2] Gamma[b + c - d/2] Gamma[d/2 - c]/(Gamma[a] Gamma[b] Gamma[d/2] Gamma[a + b + 2 c - d]);
Gfun[a1_, a2_] := Gamma[a1 + a2 - d/2] Gamma[d/2 - a1] Gamma[d/2 - a2]/(Gamma[a1] Gamma[a2] Gamma[d - a1 - a2]);
I2[a1_, a2_, a4_] := Module[{c = a1 + a2 - d/2}, If[a4 <= 0 || a1 <= 0 || a2 <= 0, 0,
   (-1)^(a1 + a2 + a4) Gfun[a1, a2] Gamma[d/2 - c] Gamma[a4 + c - d/2]/(Gamma[d/2] Gamma[a4])]];
(* angular average <(kA.kB)^n> for independent loops *)
avg[n_] := If[OddQ[n], 0, (n - 1)!!/Product[d + 2 t, {t, 0, n/2 - 1}]];
(* one-loop int x^n/(x-m)^a *)
one[n_, m_, a_] := If[m == 0, 0, Sum[Binomial[n, j] T1[a - j], {j, 0, n}]];
j2[s_, c1_List, c2_List, c3_List] := Module[{ch = {c1, c2, c3}, neg, pos, i0, mA, aA, mB, aB, nn, r},
  (* expand massive numerators *)
  neg = Select[Range[3], ch[[#, 2]] <= 0 &];
  Do[If[ch[[i, 1]] == 1 && ch[[i, 2]] < 0,
     Return[Sum[Binomial[-ch[[i, 2]], j] (-1)^(-ch[[i, 2]] - j) j2[s, Sequence @@ ReplacePart[ch, i -> {0, -j}]], {j, 0, -ch[[i, 2]]}], Module]], {i, 3}];
  pos = Select[Range[3], ch[[#, 2]] > 0 &];
  If[Length[pos] <= 1, Return[0, Module]];
  If[Length[pos] == 2,
   i0 = First[Complement[Range[3], pos]]; nn = -ch[[i0, 2]];
   {mA, aA} = ch[[pos[[1]]]]; {mB, aB} = ch[[pos[[2]]]];
   (* (L_i0)^2 = xA + xB +- 2 LA.LB ; average over independent LA, LB *)
   Return[Sum[Multinomial[al, be, ga] 2^ga avg[ga] one[al + ga/2, mA, aA] one[be + ga/2, mB, aB],
      {al, 0, nn}, {be, 0, nn - al}, {ga, {nn - al - be}}], Module]];
  (* three positive chains *)
  r = Total[ch[[All, 1]]];
  Which[r == 0, 0,
   r == 1, Module[{im = First[Select[Range[3], ch[[#, 1]] == 1 &]], oth},
     oth = Complement[Range[3], {im}]; I2[ch[[oth[[1]], 2]], ch[[oth[[2]], 2]], ch[[im, 2]]]],
   r == 2, Module[{iz = First[Select[Range[3], ch[[#, 1]] == 0 &]], oth},
     oth = Complement[Range[3], {iz}]; VE[ch[[oth[[1]], 2]], ch[[oth[[2]], 2]], ch[[iz, 2]]]],
   r == 3, V[ch[[1, 2]], ch[[2, 2]], ch[[3, 2]]]]];
ct1[a_] := T1[a];
zr = {PolyGamma[2, 1] -> -2 Zeta[3], PolyGamma[2, 2] -> 2 - 2 Zeta[3]};
