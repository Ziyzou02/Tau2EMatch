(* Benchmark: combine projections with FIRE reduction of F3 and analytic masters *)
SetDirectory[DirectoryName[$InputFileName]<>"/.."];
{masters, rules} = Get["ibp/F3/red_reduction.m"];
data = Get["results/transfer3_all.m"];
rd = Dispatch[rules];
amp[pj_] := Total[Cases[data, {pj, idx_, c_} :> c j[F3, Sequence @@ idx]]];
red[pj_] := Collect[amp[pj] /. rd, masters, Together];
pr = Association[# -> red[#] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
b2 = -(1/288) (-pr["t1"] + 5 pr["t2"] - pr["t3"]);
b3 = -(1/288) (-pr["t1"] - pr["t2"] + 5 pr["t3"]);
b4 = -pr["t4"]/96;
Tcoef = Collect[(I/64) (pr["a1"] - I b2), masters, Together];   (* Electron orderings are included by photon labels; see ../conventions.md. *)
Wcoef = Collect[pr["a2"] - b2 - b3 + I b4, masters, Together];
Print["masters: ", masters];
(* analytic masters, AMFlow normalisation d^Dk/(i pi^{D/2}) per loop, M=1 *)
A0 = -Gamma[-1 + ep];
M2 = Gamma[ep] Gamma[1 - ep]^2 Gamma[-2 + 3 ep] Gamma[-1 + 2 ep]^2/(Gamma[2 - ep] Gamma[-2 + 4 ep]);
mval = {j[F3, 1, 1, 1, 0, 0, 0] -> A0^3, j[F3, 0, 1, 1, 1, 0, 1] -> M2, j[F3, 1, 0, 1, 1, 1, 0] -> M2, j[F3, 1, 1, 0, 0, 1, 1] -> M2};
ser[x_] := Normal[Series[(x /. mval /. d -> 4 - 2 ep) Exp[3 EulerGamma ep], {ep, 0, 1}]];
Tser = ser[Tcoef]; Wser = ser[Wcoef];
Print["T series: ", Simplify[Collect[Tser, ep]]];
Print["Ward series: ", Simplify[Collect[Wser, ep]]];
T0 = Simplify[SeriesCoefficient[Tser, {ep, 0, 0}]];
Print["T(eps^0) = ", T0, " = ", N[T0, 20]];
Print["target 19 zeta3/4 - 71/24 = ", N[19 Zeta[3]/4 - 71/24, 20]];
Print["difference = ", Simplify[T0 - (19 Zeta[3]/4 - 71/24)]];
(* case (i): external photon at the dipole; case (ii): dipole at internal photon -- separate *)
Put[{masters, Tcoef, Wcoef, pr, Tser, Wser}, "results/transfer3_combined.m"];
