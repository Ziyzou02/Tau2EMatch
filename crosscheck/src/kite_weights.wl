(* d B_SP / d m[cls, n] (Laurent coefficients of the masters) per group, sector and total, from results/combine4_symbolic.m *)
SetDirectory[DirectoryName[$InputFileName] <> "/.."];
{res, out, total} = Get["results/combine4_symbolic.m"];
groups = Keys[out];
sectors = <|"1+3" -> {"13bare", "13ct", "CT2_13"}, "2+2" -> {"22ST", "22DT", "CT2_22"}|>;
w[x_, c_, n_, k_] := N[Coefficient[Coefficient[Expand[x], ep, k], m[c, n]], 16];
Do[Print["sector ", sc, ": dB_SP(eps^0)/dm[KITE,n] = ",
   Table[{n, w[Total[out[#]["BSP"] & /@ sectors[sc]], "KITE", n, 0]}, {n, -4, 4}]], {sc, Keys[sectors]}];
Print["total: dB_SP(eps^0)/dm[KITE,n] = ", Table[{n, w[total["BSP"], "KITE", n, 0]}, {n, -4, 4}]];
Print["total: dB_SP(eps^-1)/dm[KITE,n] = ", Table[{n, w[total["BSP"], "KITE", n, -1]}, {n, -4, 4}]];
Do[Print["total: dB_SP(eps^0)/dm[", c, ",n] = ", Table[{n, w[total["BSP"], c, n, 0]}, {n, -4, 4}]], {c, {"A0^4", "A0*Ta", "RING", "BAN5", "BAN5d", "A0*BAN4"}}];
