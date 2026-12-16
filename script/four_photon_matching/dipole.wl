(* Local dipole and mixing counterterm, panels (a) and (b).
   <bar psi A psi>=-Tr(A S_F) gives +i dR Tr(U gamma5 S_F), U=sigma.F/2. *)

(* Imports *)
With[{directory = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]]},
    Get[FileNameJoin[{directory, "setup.wl"}]]
];
fpBackground = fpRead["constant_field"];
fpS = fpBackground["PropagatorCoefficients"];

(* Calculation *)
fpDipoleKernel = fpProject[I Tr[fpSpin . fpGamma5 . fpS[[4]]]];
fpPanelA = dR fpDipoleKernel;

(* Open-line source insertion: two crossed contractions minus two Hartree terms. *)
fpSourceMatrix = CSP (fpP . fpS[[2]] + fpS[[2]] . fpP -
    Tr[fpS[[2]]] fpP - Tr[fpP . fpS[[2]]] fpIdentity);
fpEDMBasis = -I fpSpin . fpGamma5;
fpSourceDipole = Factor[Tr[fpEDMBasis . fpSourceMatrix] /
    Tr[fpEDMBasis . fpEDMBasis]];
fpSourceResidue = FullSimplify[Limit[eps fpSourceDipole, eps -> 0]];
fpDeltaD = -fpSourceResidue / eps;

(* The complete outer-loop kernel, including O(eps), multiplies the pole. *)
fpPanelB = Factor[fpDipoleKernel fpDeltaD];
fpSourceFinite = fpLaurent[fpSourceDipole + fpDeltaD];

(* Exports *)
fpWrite["dipole", <|"PanelAAllEpsilon" -> fpPanelA,
    "DipoleKernelAllEpsilon" -> fpDipoleKernel,
    "OnePhotonSourceMatrix" -> fpSourceMatrix,
    "OnePhotonSourceDipole" -> fpSourceDipole,
    "DeltaDMSbar" -> fpDeltaD,
    "PanelBAllEpsilon" -> fpPanelB,
    "PanelBLaurent" -> fpLaurent[fpPanelB],
    "SourceFinite" -> fpSourceFinite|>];
