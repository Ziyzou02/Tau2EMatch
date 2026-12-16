(* Four-fermion insertion: CSP [Tr(S) Tr(P S)-Tr(S P S)], P=i gamma5.
   The interaction has no factor 1/2. The 1+3 sector includes both orientations;
   2+2 occurs once. Field differentiation supplies labelled photon assignments. *)

(* Imports *)
With[{directory = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]]},
    Get[FileNameJoin[{directory, "setup.wl"}]]
];
fpBackground = fpRead["constant_field"];
fpS = fpBackground["PropagatorCoefficients"];

(* Calculation *)
fpDirect[n_, m_] := CSP Tr[fpS[[n + 1]]] Tr[fpP . fpS[[m + 1]]];
fpExchange[n_, m_] := -CSP Tr[fpS[[n + 1]] . fpP . fpS[[m + 1]]];
fpC13Direct = fpProject[fpDirect[1, 3] + fpDirect[3, 1]];
fpC13Exchange = fpProject[fpExchange[1, 3] + fpExchange[3, 1]];
fpC22Direct = fpProject[fpDirect[2, 2]];
fpC22Exchange = fpProject[fpExchange[2, 2]];
fpC04 = fpProject[fpDirect[0, 4] + fpDirect[4, 0] +
    fpExchange[0, 4] + fpExchange[4, 0]];
fpPanelC = Factor[fpC13Direct + fpC13Exchange];
fpPanelD = Factor[fpC22Direct + fpC22Exchange];

(* Exports *)
fpWrite["contact", <|
    "Direct13AllEpsilon" -> fpC13Direct, "Exchange13AllEpsilon" -> fpC13Exchange,
    "Direct22AllEpsilon" -> fpC22Direct, "Exchange22AllEpsilon" -> fpC22Exchange,
    "PanelCAllEpsilon" -> fpPanelC, "PanelDAllEpsilon" -> fpPanelD,
    "PanelCLaurent" -> fpLaurent[fpPanelC],
    "PanelDLaurent" -> fpLaurent[fpPanelD],
    "ZeroPlusFourLocalCoefficient" -> fpC04,
    "Scope" -> "Leading derivative-free F^4; real pole-mass convention"|>];
