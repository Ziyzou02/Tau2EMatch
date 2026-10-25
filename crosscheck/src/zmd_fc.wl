(* cross-check: one-loop UV poles of the MAGNETIC dipole vertex i d sigma^{b nu} K_nu (pure D dims, no g5)
   diagrams B (dipole first) and C (dipole last), Feynman gauge, massless fermion, zero fermion momenta in, out q *)
$LoadFeynArts=False; Needs["FeynCalc`"];
dipD[b_, K_] := I DiracSigma[GAD[b], GSD[K]];
ampB = (-I e Q)^2 (I)^2 (-I) GAD[be].(GSD[q - l]).GAD[mu].(GSD[-l]).dipD[be, -l] FAD[l, q - l, l];
ampC = (-I e Q)^2 (I)^2 (-I) dipD[be, -l].(GSD[q + l]).GAD[mu].(GSD[l]).GAD[be] FAD[l, q + l, l];
ampA = (-I e Q)^2 (I)^2 (-I) GAD[be].(GSD[q - l]).dipD[mu, q].(GSD[-l]).GAD[be] FAD[l, q - l, l];
f[x_] := Module[{t}, t = FCE[DiracSimplify[TID[x, l, ToPaVe -> True]]]; t];
res = f /@ {ampA, ampB, ampC};
uv = FCE[PaVeUVPart[#]] & /@ res;
Print["UV (FeynCalc: overall factor i pi^2 convention; B0 -> 2/(4-D)): "];
Do[Print[InputForm[Simplify[DiracSimplify[uv[[i]]]]]], {i, 3}];
Print["tree: ", InputForm[DiracSimplify[dipD[mu, q]]]];
