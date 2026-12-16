(* Coincident propagator through F^4 in a physical constant field.
   The scalar-kernel derivative vanishes at coincidence, leaving numerator M.
   Physical spin matrices have tr(1)=4; the radial measure retains D=4-2 eps. *)

(* Imports *)
With[{directory = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]]},
    Get[FileNameJoin[{directory, "setup.wl"}]]
];

(* Calculation: orbital determinant and spin exponential. *)
fpLogScalar = Normal[Series[Log[z / Sin[z]], {z, 0, 4}]];
fpLogOrbital = Sum[Coefficient[fpLogScalar, z, n] t^n *
    Tr[MatrixPower[fpFieldMixed, n]] / 2, {n, {2, 4}}];
fpOrbital = Normal[Series[Exp[fpLogOrbital], {t, 0, 4}]];
fpHeat = Table[Expand[eOS^n Sum[Coefficient[fpOrbital, t, j] *
    MatrixPower[fpSpin, n - j] / Factorial[n - j], {j, 0, n}]], {n, 0, 4}];

(* Integrate in the convergent domain, then analytically continue in eps. *)
fpRadial = Integrate[u^(power - 2 + eps) Exp[-u], {u, 0, Infinity},
    Assumptions -> Element[power, Integers] && power >= 0 && eps > 1];
fpMoments = Table[Exp[(EulerGamma + Lmu) eps] M^(3 - 2 n) *
    (fpRadial /. power -> n) / (16 Pi^2), {n, 0, 4}];
fpPropagator = MapThread[Expand[#1 #2] &, {fpMoments, fpHeat}];

(* Exports *)
fpWrite["constant_field", <|
    "Gamma5Scheme" -> "BMHV; physical F; hatted gaussian retained in D-dimensional radial integral",
    "FieldLower" -> fpField, "F2" -> fpF2, "FFDual" -> fpFFDual,
    "OrbitalLogSeries" -> fpLogOrbital, "HeatKernelCoefficients" -> fpHeat,
    "RadialIntegral" -> fpRadial, "ProperTimeMoments" -> fpMoments,
    "PropagatorCoefficients" -> fpPropagator|>];
