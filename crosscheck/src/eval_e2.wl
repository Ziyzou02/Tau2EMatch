(* <E2> three-loop electron-dipole projection (hatted dipole in the transfer diagrams) *)
SetDirectory[DirectoryName[$InputFileName]<>"/.."];
{masters, rules} = Get["ibp/F3/e2_reduction.m"]; rd = Dispatch[rules];
data = Get["results/E2_all.m"];
A0 = -Gamma[-1 + ep];
M2 = Gamma[ep] Gamma[1 - ep]^2 Gamma[-2 + 3 ep] Gamma[-1 + 2 ep]^2/(Gamma[2 - ep] Gamma[-2 + 4 ep]);
mval = {j[F3, 1, 1, 1, 0, 0, 0] -> A0^3, j[F3, 0, 1, 1, 1, 0, 1] -> M2, j[F3, 1, 0, 1, 1, 1, 0] -> M2, j[F3, 1, 1, 0, 0, 1, 1] -> M2};
zr = {PolyGamma[2, 1] -> -2 Zeta[3], PolyGamma[2, 2] -> 2 - 2 Zeta[3]};
amp[pj_] := Total[Cases[data, {pj, F3, idx_, c_} :> c j[F3, Sequence @@ idx]]];
pr = Association[# -> Collect[amp[#] /. rd, masters, Together] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
b2 = -(1/288) (-pr["t1"] + 5 pr["t2"] - pr["t3"]);
Tc = (I/64) (pr["a1"] - I b2);   (* same normalisation as T: d_e = Tc (m/M)(alpha/pi)^3 c_E2 *)
ser[x_] := Collect[Simplify[Normal[Series[(x /. mval /. d -> 4 - 2 ep) Exp[3 EulerGamma ep], {ep, 0, 2}]] /. zr], ep, Simplify];
Print["<E2> (normalised like T) = ", ser[Tc]];
