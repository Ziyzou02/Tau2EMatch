(* Verify the on-shell reduction used for d_e and the dual projections (4-dim algebra). *)
$LoadFeynArts=False;
Needs["FeynCalc`"];
(* kinematics: p'=p+q, p^2=p'^2=m^2  => p.q=-q^2/2 *)
pp = p + q;
onshell = {Pair[Momentum[p],Momentum[p]]->m^2, Pair[Momentum[p],Momentum[q]]->-Pair[Momentum[q],Momentum[q]]/2, Pair[Momentum[q],Momentum[p]]->-Pair[Momentum[q],Momentum[q]]/2};
sandwich[X_] := DiracSimplify[(GS[pp]+m).X.(GS[p]+m)];
(* compare X ~ c1 sigma^{mu nu} q_nu g5 + c2 q^mu g5 via traces with complete basis *)
basis = {1, GA5, GA[al], GA[al].GA5, DiracSigma[GA[al],GA[be]]};
chk[X_, Y_] := Module[{d = (GS[pp]+m).(X-Y).(GS[p]+m), r},
  r = Table[Expand[ExpandScalarProduct[Contract[DiracTrace[d.b, DiracTraceEvaluate->True]]]//.onshell], {b, basis}];
  (* keep only terms of first order in q: scale q -> t q, coefficient of t^1 *)
  r = Expand[r /. {Momentum[q]->tq Momentum[q]} //. {Pair[a_, tq b_]:>tq Pair[a,b], Eps[x___, tq y_, z___]:>tq Eps[x,y,z]}];
  Simplify[Coefficient[r, tq, 1]]];
sig = DiracSigma[GA[mu],GS[q]].GA5;   (* sigma^{mu nu} q_nu gamma5 *)
qg5 = FV[q,mu] GA5;
LC4 = Eps[LorentzIndex[mu], Momentum[q], Momentum[p], LorentzIndex[sg]];
tests = {
 {"m sig", m sig, m sig},
 {"qslash p^mu g5", GS[q].GA5 FV[p,mu], -I m sig - m qg5},
 {"pslash q^mu g5", GS[p].GA5 FV[q,mu], -m qg5},
 {"eps q p gamma", Contract[LC4 GA[sg]], I m qg5},
 {"(p.q) g^mu g5", SP[p,q] GA[mu].GA5, 0}
};
Do[Print[t[[1]], " : residual traces = ", chk[t[[2]], t[[3]]]], {t, tests}];
(* Gram matrices of the duals *)
Print["tr[sig g5 sig g5] = ", DiracTrace[DiracSigma[GA[mu],GA[nu]].GA5.DiracSigma[GA[mu],GA[nu]].GA5,DiracTraceEvaluate->True]//Contract];
Print["sigma g5 = (i/2) eps sigma ? ", Simplify[Contract[DiracTrace[(DiracSigma[GA[mu],GA[nu]].GA5 - I/2 Eps[LorentzIndex[mu],LorentzIndex[nu],LorentzIndex[r],LorentzIndex[s]] DiracSigma[GA[r],GA[s]]).DiracSigma[GA[x],GA[y]],DiracTraceEvaluate->True]]]];
Print["gamma_e g5 = (i/6) eps gamma gamma gamma ? ", Simplify[Contract[DiracTrace[(GA[e].GA5 - I/6 Eps[LorentzIndex[a],LorentzIndex[b],LorentzIndex[c],LorentzIndex[e]] GA[a].GA[b].GA[c]).GA[x].GA[y].GA[z],DiracTraceEvaluate->True]]]];
Print["g5 = -(i/24) eps gggg ? ", Simplify[Contract[DiracTrace[(GA5 + I/24 Eps[LorentzIndex[a],LorentzIndex[b],LorentzIndex[c],LorentzIndex[d]] GA[a].GA[b].GA[c].GA[d]).GA[x].GA[y].GA[z].GA[w],DiracTraceEvaluate->True]]]];
