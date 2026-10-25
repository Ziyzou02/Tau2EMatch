(* two-loop hard electron-dipole matrix elements of Btilde_{n,h} (unit coefficient in L):
   d_e = -m (a1 - i b2) * e^3 Qt^2 Qe * (i/16pi^2)^2   (no factor 6) *)
SetDirectory[DirectoryName[$InputFileName]<>"/.."];
data = Get["results/meB3_all.m"];
VE[a_, b_, c_] := Gamma[a+b+c-d] Gamma[a+c-d/2] Gamma[b+c-d/2] Gamma[d/2-c]/(Gamma[a] Gamma[b] Gamma[d/2] Gamma[a+b+2c-d]);
jF2[a_, b_, c_] := If[a <= 0 || b <= 0, 0, (-1)^(a+b+c) VE[a, b, c]];
zr = {PolyGamma[2, 1] -> -2 Zeta[3], PolyGamma[2, 2] -> 2 - 2 Zeta[3]};
ser[x_] := Collect[Normal[Series[Exp[2 EulerGamma ep] (x /. d -> 4 - 2 ep), {ep, 0, 1}]] /. zr, ep, FullSimplify];
Do[
 amp[pj_] := Total[Cases[data, {n, h, pj, {a_, b_, c_}, cf_} :> cf jF2[a, b, c]]];
 pr = Association[# -> amp[#] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
 b1 = -(1/288) (5 pr["t1"] - pr["t2"] - pr["t3"]); b2 = -(1/288) (-pr["t1"] + 5 pr["t2"] - pr["t3"]);
 b3 = -(1/288) (-pr["t1"] - pr["t2"] + 5 pr["t3"]); b4 = -pr["t4"]/96;
 (* d_e / [ m e^3 Qt^2 Qe /(16 pi^2)^2 ] = -(a1 - i b2) * (i)^2 = (a1 - i b2) *)
 Print["n=", n, " h=", h, ":  d_e/[m e^3 Qt^2 Qe/(16pi^2)^2] = ", ser[pr["a1"] - I b2],
       "   Ward a2,b3,b4,b1+b2: ", {ser[pr["a2"]], ser[b3], ser[b4], ser[b1 + b2]}];
, {nh, {{3,1},{3,3},{1,1},{3,2},{1,0},{3,0}}}, {n, {nh[[1]]}}, {h, {nh[[2]]}}];
