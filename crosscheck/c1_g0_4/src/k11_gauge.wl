SetDirectory[DirectoryName[DirectoryName[$InputFileName]]];
pole[x_] := Module[{s = Expand[x]}, Sum[Coefficient[s, ep, -k] ep^-k, {k, 1, 4}]];
se1 = Get["results/test_se_1loop_xi0_eval.m"]; Z21 = pole[I se1["p"]/(4 P2)];
t1 = Get["results/e1_ttee_1loop_xi0_eval.m"]; del1 = pole[Expand[Normal[Series[t1["B31"]/(384 (-2 ep)), {ep, 0, 0}]]]]/6;
tt = Get["results/e1_ttee_2loop_part0_xi0_eval.m"]; c31 = Expand[tt["B31"]/(-768 ep)]; del2 = pole[c31]/6;
Zinv2 = Expand[del2 - 2 Z21 del1]; Z131two = Expand[(22/(3 ep)) (-del1) - Zinv2];
Print["Landau gauge: Z2^(1) = ", Z21, ", delta_{1,31}^(1) = ", del1, ", K[c31^(2)] = ", pole[c31]];
Print["Ztilde_{1,31}^(2) (Landau) = ", Z131two, "   Feynman: ", 10/(9 ep^2) + 19/(54 ep)];
Print["k11 = w21 (Landau) = ", Coefficient[Z131two, ep, -1], " ; equal to Feynman 19/54: ", Coefficient[Z131two, ep, -1] === 19/54,
  " ; double pole equal: ", Coefficient[Z131two, ep, -2] === 10/9];
