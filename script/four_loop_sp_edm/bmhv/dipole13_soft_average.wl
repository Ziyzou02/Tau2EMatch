(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact O(D) barred-projector average and ordinary-soft relative-angle
   average of actual BARONLY representative residues. A literal D=4 check
   compares the independently cached formal-D scalar only at that boundary. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, id, sector, region, key, path, raw, x, vectors, fullVars, barVars,
     pairs, gram, rotation, rotationAudit, records, averageMap, rr, rules, rotated, softLap, softAverage,
     angular, maxh, oldPath, old, oldSoft, oldAngular, literal, checks, data, json, scaledOld,
    oldEtaTerms, etaCoef, avgCoeff},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    
    id = Environment["DIPOLE13_ID"];
    If[!StringQ[id] || id === "",
        id = "B-213"
    ];
    sector = Environment["DIPOLE13_SECTOR"];
    If[!MemberQ[{"Mass", "Momentum"}, sector],
        sector = "Mass"
    ];
    region = Environment["DIPOLE13_SOFT"];
    If[!MemberQ[{"k2", "k3"}, region],
        region = "k2"
    ];
    key = "dipole13_soft_" <> id <> "_" <> ToLowerCase[sector] <> "_" <> region;

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

    (* Calculation *)

    path = FileNameJoin[{out, key <> ".wl"}];

    (* Imports: packages and retained inputs *)

    raw = Get[path];
    If[!TrueQ[raw["AllPassed"]],
        Print["A fully contracted physical soft input is required"];
        Exit[2]
    ];

    (* Calculation *)

    vectors = {FourLoop`ThreeLoopEDMAmplitude`k1, FourLoop`ThreeLoopEDMAmplitude`k2, FourLoop`ThreeLoopEDMAmplitude`ell
        };
    pairs = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}, {3, 3}};
    fullVars = {X, Z, T, Y, U, S};
    barVars = {bX, bZ, bT, bY, bU, bS};
    gram[v_, w_, dv_, dw_] :=
        Module[{iv = First @ FirstPosition[vectors, v], iw = First @ FirstPosition[vectors,
             w], index},
            index = First @ FirstPosition[pairs, Sort[{iv, iw}]];
            Which[
                dv === 4 && dw === 4,
                    barVars[[index]],
                dv === D && dw === D,
                    fullVars[[index]],
                MemberQ[{dv, dw}, 4] && MemberQ[{dv, dw}, D - 4],
                    0,
                MemberQ[{dv, dw}, 4],
                    barVars[[index]],
                True,
                    fullVars[[index]] - barVars[[index]]
            ]
        ];
    x = raw["RawPhysicalProjectedSoftResidue"] /. Pair[Momentum[v_, dv_:4], Momentum[w_, dw_
        :4]] :> gram[v, w, dv, dw];
    x = x /. FourLoop`ThreeLoopEDMAmplitude`M -> 1;
    rr = Together[x];

    (* Imports: packages and retained inputs *)

    rotation = Get[FileNameJoin[{out, "three_momentum_rotations.wl"}]];

    (* Calculation *)

    records = rotation["MomentsThroughDegreeThree"];
    averageMap = Association[Map[ToString[#["BarredGramPowers"], InputForm] -> (#["Average"
        ] /. Thread[rotation["InvariantSymbols"] -> fullVars])&, records]];
    rules = CoefficientRules[Expand[Numerator[rr]], barVars];
    If[!And @@ (KeyExistsQ[averageMap, ToString[First[#], InputForm]]& /@ rules),
        Print["Uncovered barred Gram degree"];
        Exit[3]
    ];
    rotated = Together[Total[Map[Last[#] averageMap[ToString[First[#], InputForm]]&, rules]
        ] / Denominator[rr]];
    rotated = Together[rotated /. Y -> 1];
    softLap[f_] := Expand[S D[f, {U, 2}] + X D[f, {Z, 2}] + 2 T D[f, U, Z]];
    softAverage[f_] :=
        Module[{n = Numerator[Together[f]], den = Denominator[Together[f]], hmax},
            If[!FreeQ[den, U | Z],
                Print["Soft-angle-dependent denominator"];
                Exit[4]
            ];
            hmax = Floor[Max[Append[Total[First[#]]& /@ CoefficientRules[n, {U, Z}], 0]] /
                2];
            Total[Table[(Nest[softLap, n, h] /. {U -> 0, Z -> 0}) / (4^h Factorial[h] Pochhammer[
                D / 2, h]), {h, 0, hmax}]] / den
        ];
    angular = Factor[Together[softAverage[rotated]]];
    oldPath = FileNameJoin[{root, "numer_out", "three_loop_tau_edm", id <> "_" <> ToLowerCase[
        sector] <> ".wl"}];

    (* Imports: packages and retained inputs *)

    old = Get[oldPath] / (FourLoop`ThreeLoopEDMAmplitude`ee^6 FourLoop`ThreeLoopEDMAmplitude`dtau
        );

    (* Calculation *)

    old = old /. FourLoop`ThreeLoopEDMAmplitude`M -> 1;
    old = old /. Pair[Momentum[v_, D], Momentum[w_, D]] :> gram[v, w, D, D];
    scaledOld =
        Together[
            old /.
                If[region === "k2",
                    {Y -> eta^2, Z -> eta Z, U -> eta U},
                    {Y -> X - 2 eta Z + eta^2, Z -> -X + eta Z, U -> -T + eta U}
                ]
        ];
    oldSoft = Coefficient[Normal[Series[eta^6 scaledOld, {eta, 0, 2}]], eta, 2];
    oldAngular = Factor[Together[softAverage[oldSoft]]];
    literal = Together[(angular - oldAngular) /. D -> 4] === 0;
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualPhysicalSoftScalarAuditPassed"
         -> TrueQ[raw["AllPassed"]],  "AllBarredGramPowersCovered" -> True, "NoBarredGramDenominators" -> FreeQ[Denominator[rr
        ], Alternatives @@ barVars], "AllOriginalMomentumPairsConverted" -> FreeQ[x, _Pair], "LiteralD4MatchesIndependentFormalDRepresentative"
         -> literal, "ResultRetainsSymbolicDimension" -> angular === 0 || !FreeQ[angular, D]|>;
    data = <|"Scope" -> "Actual BARONLY source/electron projection, exact global O(D) projector rotation and ordinary-soft relative-angle average for one representative",
         "ID" -> id, "Sector" -> sector, "Region" -> region, "SoftAngularResidueD" -> angular, "IndependentFormalDSoftAngularResidue"
         -> oldAngular, "PhysicalMinusFormalDAngularResidue" -> Together[angular - oldAngular], "GlobalRotatedSoftResidue"
         -> rotated, "BarredGramMonomialCount" -> Length[rules], "Checks" -> checks, "AllPassed" ->
         And @@ Values[checks], "TauSoftResidueIntegrated" -> False, "FullOrdinarySoftFiniteConversionComputed"
         -> False, "WholeLocalThreeLoopHVCompatibilityEstablished" -> False,   "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, key <> "_average.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{kk, vv},
                    kk ->
                        If[MemberQ[{"Checks" }, kk] || StringQ[vv] || BooleanQ[
                            vv] || IntegerQ[vv],
                            vv,
                            ToString[vv, InputForm]
                        ]
                ],
                KeyDrop[data, {"GlobalRotatedSoftResidue", "PhysicalMinusFormalDAngularResidue",
                     "IndependentFormalDSoftAngularResidue", "SoftAngularResidueD"}]
            ];

    Export[FileNameJoin[{out, key <> "_average_checks.json"}], json, "RawJSON"];
    Print["BARONLY soft angular checks ", checks];
    Print["BARONLY angular residue leaves ", LeafCount[angular]];
    If[!data["AllPassed"],
        Exit[5]
    ];
];
