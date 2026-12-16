(* Combine the regulated panel contributions and extract the finite coefficient. *)

(* Imports *)
With[{directory = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]]},
    Get[FileNameJoin[{directory, "setup.wl"}]]
];
fpDipole = fpRead["dipole"];
fpContact = fpRead["contact"];

(* Calculation *)
fpA = fpDipole["PanelAAllEpsilon"];
fpB = fpDipole["PanelBAllEpsilon"];
fpC = fpContact["PanelCAllEpsilon"];
fpD = fpContact["PanelDAllEpsilon"];
fpA0 = fpA /. eps -> 0;
fpBC = fpLaurent[fpB + fpC];
fpD0 = fpLaurent[fpD];
fpTotalSP = Factor[fpBC + fpD0];
fpTotal = Factor[fpA0 + fpTotalSP];

(* Exports *)
fpWrite["matching", <|
    "Operator" -> "L_CP=C_gamma4 (F_mu_nu F^mu_nu)(F_rho_sigma Fdual^rho_sigma)",
    "LmuDefinition" -> HoldForm[Log[muScale^2 / M^2]],
    "PanelAFinite" -> fpA0,
    "PanelBLaurent" -> fpLaurent[fpB],
    "PanelCLaurent" -> fpLaurent[fpC],
    "PanelDFinite" -> fpD0, "PanelBCFinite" -> fpBC,
    "CSPContribution" -> fpTotalSP, "Cgamma4" -> fpTotal,
    "Scope" -> "Leading derivative-free F^4; O(eOS^3 dR) and O(eOS^4 CSP); OS eOS,M; MSbar dR,CSP; real pole mass"
|>];
fpRows = {
    {"quantity", "expression"},
    {"C_a", ToString[fpA0, InputForm]},
    {"delta_dR", ToString[fpDipole["DeltaDMSbar"], InputForm]},
    {"C_b", ToString[fpLaurent[fpB], InputForm]},
    {"C_c", ToString[fpLaurent[fpC], InputForm]},
    {"C_d", ToString[fpD0, InputForm]},
    {"C_b_plus_c", ToString[fpBC, InputForm]},
    {"C_gamma4", ToString[fpTotal, InputForm]}
};
fpTableStream = OpenWrite[FileNameJoin[{fpOut, "matching.tsv"}], CharacterEncoding -> "UTF-8"];
WriteString[fpTableStream, StringRiffle[StringRiffle[#, "\t"] & /@ fpRows, "\n"], "\n"];
Close[fpTableStream];
Print["C_gamma4 = ", InputForm[fpTotal]];
