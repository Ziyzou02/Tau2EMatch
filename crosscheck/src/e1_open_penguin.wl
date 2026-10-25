(* One-loop UV pole of the "open penguin" D2 of E1 = (taubar ghat^nu i g5 tau) d^mu F_{mu nu}:
   the E1 photon is absorbed on the same open tau line, the external photon (index mu, D-dim, incoming q = pp - p)
   sits on the tau propagator inside the loop.  E1 photon vertex (incoming k): (ghat^nu g5)(k^2 g_{nu rho} - k_nu k_rho);
   photon propagator -i g/k^2  ->  contact  -i ghat^nu g5 (g_nu^sigma - k_nu k^sigma/k^2).
   Constant of both orderings: -i e^2 Q^2;  UV pole of int d^Dl/(2pi)^D (l^2)^a/(l^2)^(a+2) -> i/(16 pi^2 eps).
   BMHV (FeynCalc BMHV scheme); external tau momenta p, pp four-dimensional and on shell (traced with (pslash+M)).
   Projection on the hatted structure: P[X] = Tr[(ppslash+M) X^mu (pslash+M) ghat_mu g5] / Tr[... ghat^mu g5 ...].
   Tree E1 structure (q barred): q^2 ghat^mu g5.  Output: a, b in  pole = (e^2Q^2/(16pi^2 eps)) (a q^2 + b M^2) ghat^mu g5. *)
$LoadFeynArts = False; Needs["FeynCalc`"];
FCSetDiracGammaScheme["BMHV"];
t0 = AbsoluteTime[];
(* lambda-scaled numerators (external momenta and mass scaled by lam inside the loop only) *)
numA = GAE[nu].GA5.(lam GS[pp] + GSD[l] + lam M).GAD[mu].(lam GS[p] + GSD[l] + lam M).GAD[nu]
     - GSE[l].GA5.(lam GS[pp] + GSD[l] + lam M).GAD[mu].(lam GS[p] + GSD[l] + lam M).GSD[l] / SPD[l, l];
numB = GAD[nu].(lam GS[pp] - GSD[l] + lam M).GAD[mu].(lam GS[p] - GSD[l] + lam M).GAE[nu].GA5
     - GSD[l].(lam GS[pp] - GSD[l] + lam M).GAD[mu].(lam GS[p] - GSD[l] + lam M).GSE[l].GA5 / SPD[l, l];
(* 1/((pp + s l)^2 - M^2) expanded to lam^2, s = +1 (A) or -1 (B); external products 4-dim *)
den[s_, k_] := 1/SPD[l, l] - (2 s lam Pair[Momentum[l], Momentum[k]] + lam^2 (SP[k, k] - M^2))/SPD[l, l]^2
               + 4 lam^2 Pair[Momentum[l], Momentum[k]]^2/SPD[l, l]^3;
proj[x_] := DiracTrace[(GS[pp] + M).x.(GS[p] + M).GAE[mu].GA5];
norm = DiracSimplify[DiracTrace[(GS[pp] + M).GAE[mu].GA5.(GS[p] + M).GAE[mu].GA5]];
Print["norm: ", InputForm[norm]];
doDiag[num_, s_] := Module[{tr, ser, c2},
  tr = DiracSimplify[proj[num]];
  tr = Expand[tr * Expand[den[s, pp] den[s, p]]];
  c2 = Coefficient[tr, lam, 2];
  ExpandScalarProduct[c2]];
resA = doDiag[numA, 1]; Print["A traced ", AbsoluteTime[] - t0];
resB = doDiag[numB, -1]; Print["B traced ", AbsoluteTime[] - t0];
(* angular average over D-dim l; external vectors 4-dim.  Replace scalar products by symbols *)
toSym[x_] := FCE[x] /. {SPD[l, l] -> L2, SPE[l, l] -> LH2, SP[l, l] -> L2 - LH2, SP[l, p] -> lp, SP[l, pp] -> lpp,
                         SP[p, pp] -> ppp, SP[p, p] -> pp2a, SP[pp, pp] -> pp2b};
(* isotropic D-dim average of lp^i lpp^j LH2^m (external vectors barred, p^2 = pp^2 = M^2, p.pp = M^2 - q2/2):
   (L2)^(n+m) * [sum over pairings of the 2n barred slots] * dh(dh+2)...(dh+2m-2) / (D(D+2)...(D+2(n+m)-2)) *)
pairSum[i_, j_] := Sum[If[EvenQ[i - y] && EvenQ[j - y] && y <= Min[i, j],
     i! j!/(2^((i - y)/2) ((i - y)/2)! 2^((j - y)/2) ((j - y)/2)! y!) (M^2)^((i - y)/2 + (j - y)/2) (M^2 - q2/2)^y, 0],
   {y, 0, Min[i, j]}];
avgMono[i_, j_, m_] := If[OddQ[i + j], 0,
   Module[{n = (i + j)/2}, L2^(n + m) pairSum[i, j] Product[(D - 4) + 2 r, {r, 0, m - 1}]/Product[D + 2 r, {r, 0, n + m - 1}]]];
avg[x_] := Module[{y = Expand[toSym[x] /. {pp2a -> M^2, pp2b -> M^2, ppp -> M^2 - q2/2}]},
  y = y /. {lp -> lpX, lpp -> lppX, LH2 -> LH2X};
  y = Expand[y * lpX^0];
  y = Sum[Module[{t = term, i, j, m},
      i = Exponent[t, lpX]; j = Exponent[t, lppX]; m = Exponent[t, LH2X];
      (t /. {lpX -> 1, lppX -> 1, LH2X -> 1}) avgMono[i, j, m]], {term, If[Head[y] === Plus, List @@ y, {y}]}];
  Expand[y]];
pole[x_] := Module[{y = avg[x]},
  (* every surviving term must be L2^-2 (log divergent); coefficient -> pole i/(16pi^2 eps) *)
  y = Expand[y L2^2];
  If[! FreeQ[y, L2], Print["WARNING non-log terms: ", InputForm[Select[List @@ Expand[y], ! FreeQ[#, L2] &][[1 ;; Min[3, Length[List @@ y]]]]]]];
  y /. L2 -> 0];
pA = pole[resA]; pB = pole[resB];
normS = Simplify[toSym[norm] /. {pp2a -> M^2, pp2b -> M^2, ppp -> M^2 - q2/2}];
(* Lambda_pole = (-i e^2 Q^2)(i/(16 pi^2 eps)) * numerator  = (e^2 Q^2/(16 pi^2 eps)) * numerator *)
res = Simplify[(pA + pB)/normS];
Print["projected pole coefficient (units e^2Q^2/(16pi^2 eps)), A: ", InputForm[Simplify[pA/normS]]];
Print["projected pole coefficient, B: ", InputForm[Simplify[pB/normS]]];
Print["sum: ", InputForm[res]];
Print["at D=4: ", InputForm[Simplify[res /. D -> 4]]];
Print["a (coefficient of q2, D=4): ", InputForm[Simplify[Coefficient[Expand[res /. D -> 4], q2]]],
      "   b (coefficient of M^2): ", InputForm[Simplify[Coefficient[Expand[res /. D -> 4], M, 2]]]];
Print["time ", AbsoluteTime[] - t0];
