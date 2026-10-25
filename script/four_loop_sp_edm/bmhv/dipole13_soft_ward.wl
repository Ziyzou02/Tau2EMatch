(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Full labelled BARONLY tau loop: ordinary zero-momentum vector insertions
   are total tau-loop derivatives. This is a check on the complete physical
   sum, not a prescription for representative soft finite conversions. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, den, num, vertex, wardNumerator, zero, traceTriangle, derivativeNumerators,
     insertionNumerators, difference, checks, data, json},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    
    zero[expr_] := DiracSimplify[ExpandScalarProduct[DotSimplify[FCI[expr], Expanding -> True
        ]], DiracOrder -> True] === 0;
    den[v_] := SPD[v] - M^2;
    num[v_] := GSD[v] + M;
    vertex = I / 2 (GA[nu] . GS[k] - GS[k] . GA[nu]) . GA[5];
    wardNumerator = num[l] . GSD[n] . num[l] + den[l] GSD[n] - 2 SPD[l, n] num[l];
(* Each ordinary zero-momentum insertion is -dS/dell along n. The
   gamma5-containing source vertex is unchanged and kept in position. *)
    insertionNumerators = {num[r1] . GSD[n] . num[r1], num[r2] . GSD[n] . num[r2], num[r0]
        . GSD[n] . num[r0]};
    derivativeNumerators = Table[den[v] GSD[n] - 2 SPD[v, n] num[v], {v, {r1, r2, r0}}];
    difference = MapThread[zero[#1 + #2]&, {insertionNumerators, derivativeNumerators}];
    traceTriangle = DiracSimplify[DiracTrace[FCI[vertex . num[r1] . GA[mu] . num[r2] . GAD[
        a] . num[r0]], DiracTraceEvaluate -> True]];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBarOnlySourceTransverse"
         -> zero[FV[k, nu] vertex], "OrdinaryDPropagatorDerivativeIdentity" -> zero[wardNumerator],
         "AllThreeZeroMomentumInsertionsAreTotalDerivatives" -> And @@ difference, "ActualClosedGamma5TraceEvaluatedInBMHV"
         -> FreeQ[traceTriangle, _DiracTrace | _DiracGamma], "StrictFourDimensionalEpsilonRetained"
         -> !FreeQ[traceTriangle, _Eps], "NoSourceHatSigmaContinuation" -> FreeQ[vertex, DiracGamma[
        LorentzIndex[nu, D], D]]|>;
    data = <|"Scope" -> "Actual barred-source triangle trace and complete ordinary zero-momentum insertion identity before any gamma5 anticommutation; the full six-photon-order sum is a tau-loop total derivative",
         "BarOnlyDipoleSourceWord" -> vertex, "ActualClosedTriangleTrace" -> traceTriangle, "PropagatorTotalDerivativeNumerator"
         -> wardNumerator, "ThreeInsertionDerivativeChecks" -> difference, "CompleteTauOrdinarySoftResidueInterpretation"
         -> "At fixed hard photon momenta the two remaining photon orders each have three zero-momentum insertions. Their sum is a total ell derivative in dimensionally regulated tau integration. The source bubble depends on the fixed source-photon momentum, not ell. This removes the full-sum leading ordinary-soft logarithmic residue before electron projection. Charge-conjugated representative jets can redistribute total derivatives and require their own exact soft conversion.",
         "FullDiagramSumOrdinarySoftWardIdentityComputed" -> And @@ Values[checks], "RepresentativeOrdinarySoftFiniteConversionComputed"
         -> False, "WholeLocalThreeLoopHVCompatibilityEstablished" -> False, "Checks" -> checks, "AllPassed"
         -> And @@ Values[checks], "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "dipole13_soft_ward.wl"}]];

    (* Calculation *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[key === "Checks" || StringQ[value] || BooleanQ[value] || IntegerQ[
                            value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                KeyDrop[data, {"ActualClosedTriangleTrace", "BarOnlyDipoleSourceWord", "PropagatorTotalDerivativeNumerator"
                    }]
            ];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "dipole13_soft_ward_checks.json"}], json, "RawJSON"];
    Print["BARONLY ordinary-soft Ward checks ", checks];
    If[!data["AllPassed"],
        Exit[2]
    ];
];
