(* On-shell one-loop UV renormalisation of the Pauli/dipole operator (pure D dims, magnetic version; the
   EDM is related by chiral rotation at this order).  Vertex Feynman rule for the operator with unit coefficient:
   i sigma^{b nu} K_nu (K incoming).  QED: -i e Q gamma ; fermion i(pslash+m)/(p^2-m^2) ; photon -i g/k^2.
   1PI diagrams A (photon across), B (operator first, internal photon), C (operator last).  On-shell spinors
   p (in), pp = p+q (out).  UV pole sandwiched and reduced with the Dirac equation and Gordon identity:
   coefficient of i sigma^{mu nu} q_nu relative to tree.  *)
$LoadFeynArts=False; Needs["FeynCalc`"];
op[b_, K_] := I DiracSigma[GAD[b], GSD[K]];
S[p_] := I (GSD[p] + m);
pp = p2; q = p2 - p;
ampA = (-I e Q)^2 (-I) GAD[be].S[pp - l].op[mu, q].S[p - l].GAD[be] FAD[l, {pp - l, m}, {p - l, m}];
ampB = (-I e Q)^2 (-I) GAD[be].S[pp - l].GAD[mu].S[p - l].op[be, -l] FAD[l, {pp - l, m}, {p - l, m}];
ampC = (-I e Q)^2 (-I) op[be, -l].S[pp + l].GAD[mu].S[p + l].GAD[be] FAD[l, {pp + l, m}, {p + l, m}];
uvpart[x_] := Module[{t},
  t = TID[x, l, ToPaVe -> True];
  t = PaVeUVPart[t, Prefactor -> 1/(2 Pi)^D];   (* normalisation of d^Dl/(2pi)^D *)
  FCE[t]];
sandwich[x_] := Module[{t},
  t = SpinorUBarD[p2, m].x.SpinorUD[p, m];
  t = DiracSimplify[DiracEquation[DiracSimplify[t]]];
  t = ExpandScalarProduct[t] /. {SPD[p, p] -> m^2, SPD[p2, p2] -> m^2, Pair[Momentum[p, D], Momentum[p, D]] -> m^2, Pair[Momentum[p2, D], Momentum[p2, D]] -> m^2};
  t];
res = {};
Do[
  u = uvpart[a];
  s = sandwich[u];
  AppendTo[res, s];
  Print[InputForm[Simplify[s]]];
, {a, {ampA, ampB, ampC}}];
tree = sandwich[op[mu, q]];
Print["tree: ", InputForm[Simplify[tree]]];
