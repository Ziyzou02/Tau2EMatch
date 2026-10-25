(* c1_g0_4: engine validation from the evaluated two-loop test runs (results/test_*_eval.m).
   Self-energy (Feynman gauge, n_f = 3): amplitude A = -i Sigma; 'p' = tr[A pslash] = 4 P2 A_V, 'm' = tr[A] = 4 A_S
   (coefficient of the first-order mass insertion), Sigma = i A.  Z_2 = 1 + K[Sigma_V], Z_2 Z_m = 1 - K[Sigma_S].
   Currents J (V = gamma^mu, S = 1, E5 = ghat^mu g5): delta = -K[R-bar G / tree], Z_J = Z_2/(1 + delta). *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
pole[x_] := Module[{s = Expand[x]}, Sum[Coefficient[s, ep, -k] ep^-k, {k, 1, 4}]];
se1 = Get["results/test_se_1loop_eval.m"]; se2 = Get["results/test_se_2loop_eval.m"];
Z21 = pole[I se1["p"]/(4 P2)]; Z22 = pole[I se2["p"]/(4 P2)];
ZZm1 = -pole[I se1["m"]/4]; ZZm2 = -pole[I se2["m"]/4];
Zm1 = Expand[ZZm1 - Z21]; Zm2 = Expand[ZZm2 - Z22 - Z21 Zm1];
Print["Z2^(1) = ", Z21, "   Z2^(2) = ", Z22];
Print["Zm^(1) = ", Zm1, "   Zm^(2) = ", Zm2, "   expected (n_f = 3): ", (9/2 - 2 3)/ep^2 + (-3/4 + 5 3/3)/ep,
  "  ->  ", If[Expand[Zm2 - ((9/2 - 2 3)/ep^2 + (-3/4 + 5 3/3)/ep)] === 0, "OK", "MISMATCH"]];
Print["(Z2^(2) is not compared with a literature value here; the two-loop Ward identity Z_V = 0 below ties it to the",
  " vector vertex, and its single pole cancels in p21 - z11_21.)"];
norms = <|"V" -> 4 (4 - 2 ep), "S" -> 4, "E5" -> 4 ((4 - 2 ep) - 4)|>;
Do[
  g1 = Get["results/test_current_" <> J <> "_1loop_eval.m"]["J"]; g2 = Get["results/test_current_" <> J <> "_2loop_eval.m"]["J"];
  d1 = -pole[g1/norms[J]]; d2 = -pole[g2/norms[J]];
  ZJ1 = Expand[Z21 - d1]; ZJ2 = Expand[Z22 - Z21 d1 - d2 + d1^2];
  Print["Z_", J, "^(1) = ", ZJ1, "   Z_", J, "^(2) = ", ZJ2];
  If[ZJ1 =!= 0, Print["   RG double pole z1 (2 z1 + 8)/4 = ", Coefficient[ZJ1, ep, -1] (2 Coefficient[ZJ1, ep, -1] + 8)/4,
    "  computed ", Coefficient[ZJ2, ep, -2]]],
  {J, {"V", "S", "E5"}}];
Print["Z_S^(2) vs (Z_m^-1)^(2) = ", Expand[Zm1^2 - Zm2]];
