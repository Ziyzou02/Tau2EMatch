(* Independent FeynCalc check of the one-loop tau bubble X^alpha(k) = Int S(l) gamma^alpha S(l-k) (numerators),
   its UV pole and its {i g5, .} BMHV decomposition. *)
$LoadFeynArts=False; Needs["FeynCalc`"]; FCSetDiracGammaScheme["BMHV"];
num = (GSD[l] + M).GAD[al].(GSD[l] - GSD[k] + M);
amp = FVD[l, mu] FVD[l, nu]; (* dummy *)
int = FAD[{l, M}, {l - k, M}] num;
tid = TID[int, l, ToPaVe -> True, UsePaVeBasis -> True];
tid = FCE[DiracSimplify[tid]];
uv = PaVeUVPart[tid, Prefactor -> 1/(2 Pi)^D];
Print["X full (PaVe): ", tid // InputForm];
(* UV pole with normalisation d^Dl/(i pi^{D/2}) and MSbar: coefficient of 1/eps *)
pole = Simplify[FCE[uv] /. {Epsilon -> eps}];
Print["UV part (FeynCalc PaVeUVPart, prefactor 1/(2pi)^D): ", pole // InputForm];
(* expected: i/(16 pi^2) * (1/eps) * [ (1/3)(k^2 g^al - k^al kslash) + i M sigma^{al k} ] *)
expected = I/(16 Pi^2)/eps (1/3 (SPD[k, k] GAD[al] - FVD[k, al] GSD[k]) + I M DiracSigma[GAD[al], GSD[k]]);
Print["difference (should be 0 at leading pole): ", Simplify[FCE[DiracSimplify[ExpandScalarProduct[pole - expected]]] /. eps -> 1/xx // Series[#, {xx, Infinity, 0}]&]];
(* {i g5, structures} in BMHV *)
s1 = DiracSimplify[I GA5.(SPD[k,k] GAD[al] - FVD[k,al] GSD[k]) + (SPD[k,k] GAD[al] - FVD[k,al] GSD[k]).I GA5];
s2 = DiracSimplify[I GA5.DiracSigma[GAD[al],GSD[k]] + DiracSigma[GAD[al],GSD[k]].I GA5];
Print["{i g5, k^2 g - k kslash} = ", FCE[s1] // InputForm];
Print["{i g5, sigma^{al k}} = ", FCE[s2] // InputForm];
