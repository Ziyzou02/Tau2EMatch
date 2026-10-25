(* One-loop UV renormalisation of the electron dipole O_eD = -(i/2)(ebar sigmabar g5 e) Fbar in QED (BMHV),
   Feynman gauge, charge Q, coupling e.  1PI vertex poles (photon incoming q, index mu), extract coefficient of
   the tree vertex  i sigmabar^{mu nu} qbar_nu g5. *)
$LoadFeynArts=False; Needs["FeynCalc`"]; FCSetDiracGammaScheme["BMHV"];
(* Feynman rules: QED vertex -I e Q GAD[a]; fermion prop I (GSD[p]+m)/(p^2-m^2); photon -I MTD/k^2;
   dipole vertex for photon (incoming K, index b): I d DiracSigma[GA[b], GS[K]] . GA5  (barred)  -> use 4-dim objects *)
dip[b_, K_] := I DiracSigma[GA[b], GS[K]].GA5;
(* external photon incoming q (4-dim), external electron momenta p (in), p+q (out); loop momentum l *)
(* (a) photon exchange across the dipole vertex *)
ampA = (-I e Q) (-I e Q) (-I) GAD[al].(I GSD[p + q - l]).dip[mu, q].(I GSD[p - l]).GAD[al] FAD[l, p + q - l, p - l];
(* (b) dipole emits internal photon (index be, momentum l leaving the dipole vertex -> incoming -l), then QED external, then QED absorb *)
ampB = (-I e Q) (-I e Q) (-I) GAD[be].(I GSD[p + q - l]).GAD[mu].(I GSD[p - l]).dip[be, -l] FAD[l, p + q - l, p - l];
ampC = (-I e Q) (-I e Q) (-I) dip[be, l].(I GSD[p + q + l]).GAD[mu].(I GSD[p + l]).GAD[be] FAD[l, p + q + l, p + l];
uv[x_] := Module[{t}, t = TID[x, l, ToPaVe -> True]; t = PaVeUVPart[t]; FCE[DiracSimplify[t]]];
res = Simplify[uv /@ {ampA, ampB, ampC}];
Print["UV parts (FeynCalc normalisation of PaVeUVPart): "]; Print[InputForm /@ res];
