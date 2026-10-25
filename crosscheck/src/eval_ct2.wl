(* CT2 contribution: reduced two-loop diagrams, F2 = {lB^2-1, (lB+k)^2-1, k^2}, closed form *)
SetDirectory[DirectoryName[$InputFileName]<>"/.."];
data = Get["results/ct2red_all.m"];
VE[a_, b_, c_] := Gamma[a+b+c-d] Gamma[a+c-d/2] Gamma[b+c-d/2] Gamma[d/2-c]/(Gamma[a] Gamma[b] Gamma[d/2] Gamma[a+b+2c-d]);
jF2[a_, b_, c_] := If[a <= 0 || b <= 0, 0, (-1)^(a+b+c) VE[a, b, c]];
amp[pj_] := Total[Cases[data, {pj, F2, {a_, b_, c_}, cf_} :> cf jF2[a, b, c]]];
ser[x_] := Collect[Normal[Series[Exp[2 EulerGamma ep] (x /. d -> 4 - 2 ep), {ep, 0, 0}]] /. {PolyGamma[2, 1] -> -2 Zeta[3], PolyGamma[2, 2] -> 2 - 2 Zeta[3], PolyGamma[2, 3] -> 2 + 1/4 - 2 Zeta[3]}, ep, FullSimplify];
pr = Association[# -> amp[#] & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
b1 = -(1/288) (5 pr["t1"] - pr["t2"] - pr["t3"]); b2 = -(1/288) (-pr["t1"] + 5 pr["t2"] - pr["t3"]);
b3 = -(1/288) (-pr["t1"] - pr["t2"] + 5 pr["t3"]); b4 = -pr["t4"]/96;
BSP = (pr["a1"] - I b2)/128;
Print["B_SP[CT2] = ", ser[BSP]];
Print["Ward: a2 = ", ser[pr["a2"]], "  b3 = ", ser[b3], "  b4 = ", ser[b4], "  b1+b2 = ", ser[b1 + b2]];
Put[{pr, BSP}, "results/ct2_eval.m"];
