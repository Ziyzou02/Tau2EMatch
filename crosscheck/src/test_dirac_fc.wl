(* Reference BMHV traces from FeynCalc for validating src/dirac.py *)
$LoadFeynArts=False;
Needs["FeynCalc`"];
FCSetDiracGammaScheme["BMHV"];
tr[x_]:=DiracTrace[x,DiracTraceEvaluate->True];
conv[ex_]:=Module[{r},
 r = FCE[Contract[Expand[ex]]];
 r = r/.{Pair[Momentum[x_,D],Momentum[y_,D]]:>sS[x,y], Pair[Momentum[x_],Momentum[y_]]:>sB[x,y],
        Pair[Momentum[x_,D-4],Momentum[y_,D-4]]:>(sS[x,y]-sB[x,y])};
 r = r/.{SPD[x_,y_]:>sS[x,y],SP[x_,y_]:>sB[x,y],SPE[x_,y_]:>(sS[x,y]-sB[x,y])};
 Expand[r]];
tests = {
 tr[GA5.GSD[a].GSD[b].GSD[c].GSD[d]] tr[GA5.GSD[a].GSD[b].GSD[c].GSD[e]],
 Contract[tr[GA5.GSD[a].GAD[i].GSD[b].GAD[j].GSD[c].GSD[d]] tr[GA5.GSD[e].GAD[i].GSD[f].GAD[j]]],
 Contract[tr[GA5.GS[a].GAD[i].GSD[b].GA[mu].GSD[c].GSD[d]] tr[GSD[e].GAD[i].GSD[f].GA[mu]]],
 Contract[tr[GSD[a].GAD[i].GSD[b].GAD[j].GSD[c].GSD[d]] tr[GSD[e].GAD[i].GSD[f].GAD[j]]],
 Contract[tr[GA5.GAD[i].GSD[a].GSD[b].GSD[c].GSD[d].GAD[i]] tr[GA5.GSD[a].GSD[b].GSD[c].GSD[d]]],
 Contract[tr[GA5.GSD[a].GAD[i].GSD[b].GAD[j].GSD[c].GSD[d].GAD[k].GSD[e]] tr[GA5.GSD[f].GAD[i].GAD[j].GAD[k]]],
 Contract[tr[GA5.GSD[a].GSD[b].GA[mu].GA[nu]] tr[GSD[c].GSD[d].GA[mu].GA[nu]] ],
 Contract[tr[GA5.GSD[a].GAD[i].GS[b].GAD[j].GSD[c].GSD[d]] tr[GA5.GSD[e].GAD[j].GSD[f].GAD[i]]]
};
res = conv/@tests;
Put[res, "results/test_dirac_fc.m"];
Print["done ", Length[res], " ", LeafCount/@res];
