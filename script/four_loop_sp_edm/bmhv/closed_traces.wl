(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* BMHV closed contact traces and physical barred EDM projection.
   Cyclicity is used; gamma5 is NEVER anticommuted through D-dimensional words.
   A trace of i gamma5 selects the fully antisymmetric grade-four component,
   with a strictly four-dimensional epsilon. Older formal-D epsilon outputs
   are not read as inputs. Ordinary gamma5-free subloop algebra may be reused. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

hvRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

hvOut = FileNameJoin[{hvRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

If[!DirectoryQ[hvOut],
    CreateDirectory[hvOut, CreateIntermediateDirectories -> True]
];

hvCombine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]], Together[#[[2]]] =!= 0&
        ];

hvLeft[v_String, terms_List] :=
    hvCombine[
        Flatten[
            Map[
                Function[term,
                    With[{blade = term[[1]], coefficient = term[[2]]},
                        Join[
                            If[MemberQ[blade, v],
                                {},
                                {{Sort[Prepend[blade, v]], coefficient Signature[Ordering[Prepend[
                                    blade, v]]]}}
                            ],
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) hvMetric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

hvProduct[a_List, b_List] :=
    hvCombine[
        Flatten[
            Map[
                Function[perm,
                    ({#[[1]], Signature[Ordering[perm]] #[[2]] / Length[Permutations[a]]}&
                        /@ Fold[hvLeft[#2, #1]&, {{b, 1}}, Reverse[perm]])
                ],
                Permutations[a]
            ],
            1
        ]
    ];

hvMetric[v_String, w_String] :=
    metricTag @@ Sort[{v, w}];

hvTraceProduct[a_List, b_List] :=
    Total[
        Map[
            Function[term,
                4 term[[2]] epsBar @@ term[[1]]
            ],
            Select[hvProduct[a, b], Length[#[[1]]] === 4&]
        ]
    ];

hvSymTrace[a_List, b_List] :=
    Expand[hvTraceProduct[a, b] + hvTraceProduct[b, a]];

hvSymTraceOddHat[a_List, b_List] :=
    hvSymTrace[a, b] /. metricTag -> hatMetricTag;

hvBladeGamma[tags_List, dim_] :=
    Total[
            Map[
                Function[perm,
                    Signature[Ordering[perm]] (Dot @@ (DiracGamma[LorentzIndex[#, dim], dim
                        ]& /@ perm))
                ],
                Permutations[tags]
            ]
        ] / Length[Permutations[tags]];

hvFCTrace[a_List, b_List] :=
    DiracSimplify[DiracTrace[(I GA[5]) . hvBladeGamma[a, D] . hvBladeGamma[b, D], DiracTraceEvaluate
         -> True, EpsContract -> False]];

hvTraceFCForm[expr_] :=
    expr /. {metricTag[a_, b_] :> FCI[MTD[a, b]], epsBar[a_, b_, c_, d_] :> FCI[LC[a, b, c,
         d]]};

hvGeneric33 = hvSymTrace[{"a", "b", "u"}, {"c", "d", "v"}];

hvGeneric15 = hvSymTrace[{"a"}, {"b", "c", "d", "u", "v"}];

hvGeneric44 = hvSymTrace[{"a", "b", "u", "v"}, {"c", "d", "r", "s"}];

(* Validate the complete Chevalley word decomposition against single generic
   FeynCalc words; expanding 4!x4! trace words is needlessly expensive. *)

hvWordTrace[tags_List] :=
    Total[
        Map[
            Function[term,
                4 term[[2]] epsBar @@ term[[1]]
            ],
            Select[Fold[hvLeft[#2, #1]&, {{{}, 1}}, Reverse[tags]], Length[#[[1]]] === 4&]
        ]
    ];

hvWord6 = {"a", "b", "c", "d", "u", "v"};

hvWord8 = {"a", "b", "c", "d", "r", "s", "u", "v"};

hvFC33 = DiracSimplify[DiracTrace[(I GA[5]) . (Dot @@ (GAD /@ hvWord6)), DiracTraceEvaluate
     -> True, EpsContract -> False]];

Print["BMHV six-gamma word complete"];

hvFC44 = DiracSimplify[DiracTrace[(I GA[5]) . (Dot @@ (GAD /@ hvWord8)), DiracTraceEvaluate
     -> True, EpsContract -> False]];

Print["BMHV eight-gamma word complete"];

hvFC15 = hvFC33;

hvAlgebraZero[x_] :=
    TrueQ[Expand[Contract[Expand[x]]] === 0];

hvGammaHat[mu_] :=
    DiracGamma[LorentzIndex[mu, D - 4], D - 4];

hvBarAnti = DiracSimplify[GA[5] . GA["barA"] + GA["barA"] . GA[5]];

hvHatComm = DiracSimplify[GA[5] . hvGammaHat["hatA"] - hvGammaHat["hatA"] . GA[5]];

hvSigma[a_, b_] :=
    I / 2 (GA[a] . GA[b] - GA[b] . GA[a]);

hvAnti[a_, b_, rho_] :=
    hvSigma[a, b] . GA[rho] + GA[rho] . hvSigma[a, b];

hvEpsPair[expr_] :=
    Expand[expr] /. epsBar[a_, b_, c_, d_] epsBar[e_, f_, g_, h_] :> -Det[Outer[MT, {a, b,
        c, d}, {e, f, g, h}]];

hvNormMass = Factor[Contract[FCI[hvEpsPair[epsBar["na", "nb", "nc", "nd"] epsBar["na", "nb",
     "ne", "nf"] DiracSimplify[DiracTrace[hvSigma["nc", "nd"] . hvSigma["ne", "nf"], DiracTraceEvaluate
     -> True]]]]]];

hvNormMomentum = Factor[Contract[FCI[hvEpsPair[epsBar["na", "nb", "nc", "nd"] epsBar["na",
    "nb", "ne", "nf"] DiracSimplify[DiracTrace[hvAnti["nc", "nd", "nr"] . hvAnti["ne", "nf", "nr"
    ], DiracTraceEvaluate -> True]]]]]];

(* A literal six-dimensional Clifford realization checks that the traces are
   nonzero when paired hat gamma matrices remain. The trace is normalized to 4. *)

hvGamma6 =
    Flatten[
        Table[
            Table[
                KroneckerProduct @@
                    Table[
                        Which[
                            j < n,
                                PauliMatrix[3],
                            j === n,
                                PauliMatrix[t],
                            True,
                                IdentityMatrix[2]
                        ],
                        {j, 3}
                    ],
                {t, 2}
            ],
            {n, 3}
        ],
        1
    ];

hvLiteralP = Dot @@ hvGamma6[[{1, 2, 3, 4}]];

hvLiteralBlade[idx_List] :=
    Total[
            Map[
                Function[perm,
                    Signature[Ordering[perm]] (Dot @@ hvGamma6[[perm]])
                ],
                Permutations[idx]
            ]
        ] / Length[Permutations[idx]];

hvLiteralTrace[a_List, b_List] :=
    Tr[hvLiteralP . (hvLiteralBlade[a] . hvLiteralBlade[b] + hvLiteralBlade[b] . hvLiteralBlade[
        a])] / 2;

hvLiteral33 = hvLiteralTrace[{1, 2, 5}, {3, 4, 5}];

hvLiteral15 = hvLiteralTrace[{5}, {1, 2, 3, 4, 5}];

hvLiteral44 = hvLiteralTrace[{1, 2, 5, 6}, {3, 4, 5, 6}];

hvAssign33 = <|"a" -> 1, "b" -> 2, "u" -> 5, "c" -> 3, "d" -> 4, "v" -> 5|>;

hvAssign15 = <|"a" -> 5, "b" -> 1, "c" -> 2, "d" -> 3, "u" -> 4, "v" -> 5|>;

hvAssign44 = <|"a" -> 1, "b" -> 2, "u" -> 5, "v" -> 6, "c" -> 3, "d" -> 4, "r" -> 5, "s" ->
     6|>;

hvLiteralEpsilon[ids_List] :=
    If[Sort[ids] === Range[4],
        Signature[ids],
        0
    ];

hvEvaluateLiteral[expr_, assignment_] :=
    expr /. {metricTag[a_, b_] :> KroneckerDelta[assignment[a], assignment[b]], epsBar[a_,
        b_, c_, d_] :> hvLiteralEpsilon[assignment /@ {a, b, c, d}]};

hvChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBMHVSelected" ->
    FCGetDiracGammaScheme[] === "BMHV", "BarGamma5Anticommutator" -> hvBarAnti === 0, "HatGamma5Commutator"
     -> hvHatComm === 0, "BMHVSixGammaChevalleyMatchesFeynCalc" -> hvAlgebraZero[hvFC33 - hvTraceFCForm[
    hvWordTrace[hvWord6]]], "BMHVEightGammaChevalleyMatchesFeynCalc" -> hvAlgebraZero[hvFC44 -
    hvTraceFCForm[hvWordTrace[hvWord8]]], "PhysicalMassRawTraceNormMinus192" -> hvNormMass ===
    -192, "PhysicalMomentumRawTraceNormMinus1536" -> hvNormMomentum === -1536, "HatRank3TraceLiteralCliffordCheck"
     -> hvEvaluateLiteral[hvGeneric33, hvAssign33] === hvLiteral33, "HatRank1Rank5LiteralCliffordCheck"
     -> hvEvaluateLiteral[hvGeneric15, hvAssign15] === hvLiteral15, "HatRank4TraceLiteralCliffordCheck"
     -> hvEvaluateLiteral[hvGeneric44, hvAssign44] === hvLiteral44, "HatSectorsActuallyNonzero"
     -> And @@ (# =!= 0& /@ {hvLiteral33, hvLiteral15, hvLiteral44})|>;

hvResult = <|"Scheme" -> "BMHV: epsilon is barred four-dimensional; ordinary Clifford products and unintegrated internal photon indices are D-dimensional",
     "Normalization" -> "Tr(1)=4; P=i gamma5; Minkowski mostly-minus physical trace Tr(P Gamma0123)=4",
     "GenericSymmetric33" -> hvGeneric33, "GenericSymmetric15" -> hvGeneric15, "GenericSymmetric44"
     -> hvGeneric44, "FeynCalcWord6" -> hvFC33, "FeynCalcWord8" -> hvFC44, "PhysicalProjectorNorms"
     -> {hvNormMass, hvNormMomentum}, "IndependentSixDimensionalTraceChecks" -> {hvLiteral33, hvLiteral15,
     hvLiteral44}, "Checks" -> hvChecks|>;

(* Exports: computed records *)

Put[hvResult, FileNameJoin[{hvOut, "trace_algebra.wl"}]];

Export[FileNameJoin[{hvOut, "trace_algebra_checks.json"}], <|"Scope" -> "Actual BMHV closed-contact blade traces and physical projector; not yet renormalized four-loop matching",
     "AllPassed" -> And @@ Values[hvChecks], "Checks" -> hvChecks, "WolframVersion" -> $Version,
     "FeynCalcVersion" -> $FeynCalcVersion, "FeynHelpersVersion" -> $FeynHelpersVersion,   "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["BMHV trace algebra: ", hvChecks];

If[!And @@ Values[hvChecks],
    Exit[2]
];

(* Actual massless leading all-hard rank-three 2+2 contact tensor. Its
   gamma5-free subloop coefficients follow from the explicitly integrated
   massive triangle numerator, evaluated at M=0; no old closed trace is read. *)

(* Calculation *)

hvMom = {k1, k2, -k1 - k2};
hvNu = {"nu1", "nu2", "nu3"};

SPD[k1, k1] = x;
SPD[k2, k2] = y;
SPD[k1, k2] = z;

hvSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

hvDIndex[tag_] :=
    If[tag === "a",
        LorentzIndex["measurementMu"],
        LorentzIndex[
            Switch[tag,
                "b",
                    hvNu[[3]],
                "c",
                    hvNu[[1]],
                "d",
                    hvNu[[2]]
            ],
            D
        ]
    ];

hvDMomentum[tag_] :=
    Switch[tag,
        "u",
            Momentum[q],
        "v",
            Momentum[hvMom[[3]], D],
        "r",
            Momentum[k1, D],
        "s",
            Momentum[k2, D]
    ];

hvTagsIndex = {"a", "b", "c", "d"};

hvMetricValue[a_, b_] :=
    ExpandScalarProduct[
        Pair[
            If[MemberQ[hvTagsIndex, a],
                hvDIndex[a],
                hvDMomentum[a]
            ],
            If[MemberQ[hvTagsIndex, b],
                hvDIndex[b],
                hvDMomentum[b]
            ]
        ]
    ];

hvHatMetricValue[a_, b_] :=
    Module[{aa, bb},
        If[a === "a" || b === "a" || a === "u" || b === "u",
            Return[0]
        ];
        aa =
            If[MemberQ[hvTagsIndex, a],
                LorentzIndex[First[hvDIndex[a]], D - 4],
                Momentum[First[hvDMomentum[a]], D - 4]
            ];
        bb =
            If[MemberQ[hvTagsIndex, b],
                LorentzIndex[First[hvDIndex[b]], D - 4],
                Momentum[First[hvDMomentum[b]], D - 4]
            ];
        ExpandScalarProduct[Pair[aa, bb]]
    ];

hvEpsilonValue[tags_List, serial_Integer] :=
    Module[{indices, factors = 1},
        indices =
            MapIndexed[
                Function[{tag, position},
                    If[MemberQ[hvTagsIndex, tag],
                        First[hvDIndex[tag]],
                        With[{index = "hvEps_" <> ToString[serial] <> "_" <> ToString[First[
                            position]]},
                            factors *= Pair[Take[hvDMomentum[tag], 1], LorentzIndex[index]]
                                ;
                            index
                        ]
                    ]
                ],
                tags
            ];
        factors epsBar @@ indices
    ];

hvTaggedToTensor[expression_] :=
    Module[{serial = 0},
        expression /. {metricTag[a_, b_] :> hvMetricValue[a, b], epsBar[a_, b_, c_, d_] :>
            hvEpsilonValue[{a, b, c, d}, ++serial], hatMetricTag[a_, b_] :> hvHatMetricValue[a, b]}
    ];

w = x + y + 2 z;

hvSoft33 = {{{"a", "b", "u"}, 2}, {{"a", "b", "v"}, -hvMetric["u", "v"] / w}, {{"b", "u", "v"
    }, -hvMetric["a", "v"] / w}, {{"a", "u", "v"}, 2 hvMetric["b", "v"] / w}};

hvFull33 = {{{"c", "d", "r"}, av1}, {{"c", "d", "s"}, av2}, {{"d", "r", "s"}, av3 hvMetric[
    "c", "r"] + av4 hvMetric["c", "s"]}, {{"c", "r", "s"}, av5 hvMetric["d", "r"] + av6 hvMetric[
    "d", "s"]}};

hvRaw33 = -Total[Flatten[Table[soft[[2]] full[[2]] hvSymTraceOddHat[soft[[1]], full[[1]]],
    {soft, hvSoft33}, {full, hvFull33}]]];

hvHeavy33 = hvTaggedToTensor[Expand[hvRaw33]];

hvAlpha = "physicalQ";
hvRho = "physicalP";
hvC = "physicalC";
hvD = "physicalD";

hvTensor33 = FCI[hvEpsPair[-epsBar[hvAlpha, "measurementMu", hvC, hvD] (hvHeavy33 /. Momentum[
    q] -> LorentzIndex[hvAlpha])]];

hvTensor33 = Contract[ExpandScalarProduct[Expand[hvTensor33]]];

hvTensor33 = Collect[hvTensor33, {av1, av2, av3, av4, av5, av6}, Together];

Print["BMHV rank3 physical precontracted tensor leaves ", LeafCount[hvTensor33]];

hvSlash[0] = 0;
hvSlash[a_] :=
    GSD[a];

hvElectron[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -hvMom[[order[[1]]]];
        h2 = -hvMom[[order[[1]]]] - hvMom[[order[[2]]]];
        {d1, d2} = hvSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ hvNu[[order]];
        w0 = g3 . hvSlash[h2] . g2 . hvSlash[h1] . g1;
        <|"Mass" -> m (g3 . g2 . hvSlash[h1] . g1 + g3 . hvSlash[h2] . g2 . g1) / (d1 d2),
            "Momentum" -> (g3 . GS[p] . g2 . hvSlash[h1] . g1 + g3 . hvSlash[h2] . g2 . GS[p] . g1) / (
            d1 d2) - 2 w0 (ExpandScalarProduct[SP[h1, p]] / d1 + ExpandScalarProduct[SP[h2, p]] / d2) /
             (d1 d2)|>
    ];

hvProject[light_, sector_, tensor_] :=
    Module[{word, basis, norm, tr},
        word = FCI[DiracGammaExpand[ExpandScalarProduct[light]]];
        If[sector === "Mass",
            word = word / m;
            basis = hvSigma[hvC, hvD];
            norm = -hvNormMass,
            word = word /. Momentum[p] -> LorentzIndex[hvRho];
            basis = hvAnti[hvC, hvD, hvRho];
            norm = -hvNormMomentum
        ];
        tr = DiracSimplify[DiracTrace[word . basis, DiracTraceEvaluate -> True]];
        Together[Contract[Expand[tensor tr]]] / norm
    ];

hvLightTrace[light_, sector_] :=
    Module[{word, basis, norm},
        word = FCI[DiracGammaExpand[ExpandScalarProduct[light]]];
        If[sector === "Mass",
            word = word / m;
            basis = hvSigma[hvC, hvD];
            norm = -hvNormMass,
            word = word /. Momentum[p] -> LorentzIndex[hvRho];
            basis = hvAnti[hvC, hvD, hvRho];
            norm = -hvNormMomentum
        ];
        DiracSimplify[DiracTrace[word . basis, DiracTraceEvaluate -> True]] / norm
    ];

hvWordLinear[factors_List] :=
    Fold[
        Function[{terms, linear},
            hvCombine[
                Flatten[
                    Map[
                        Function[v,
                            ({#[[1]], v[[2]] #[[2]]}& /@ hvLeft[v[[1]], terms])
                        ],
                        linear
                    ],
                    1
                ]
            ]
        ],
        {{{}, 1}},
        Reverse[factors]
    ];

hvLightLinear[v_] :=
    Select[{{"f1", Coefficient[Expand[v], k1]}, {"f2", Coefficient[Expand[v], k2]}}, Last[#
        ] =!= 0&];

hvPhotonLinear[i_] :=
    {{"n" <> ToString[i], 1}};

hvElectronBlades[order_List, sector_] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0, result, hp},
        h1 = -hvMom[[order[[1]]]];
        h2 = -hvMom[[order[[1]]]] - hvMom[[order[[2]]]];
        {d1, d2} = hvSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = hvPhotonLinear /@ order;
        If[sector === "Mass",
            result = Join[hvWordLinear[{g3, g2, hvLightLinear[h1], g1}], hvWordLinear[{g3,
                hvLightLinear[h2], g2, g1}]],
            result = Join[hvWordLinear[{g3, {{"lightP", 1}}, g2, hvLightLinear[h1], g1}], hvWordLinear[
                {g3, hvLightLinear[h2], g2, {{"lightP", 1}}, g1}]];
            w0 = hvWordLinear[{g3, hvLightLinear[h2], g2, hvLightLinear[h1], g1}];
            hp = Total[#[[2]] hvMetric[#[[1]], "lightP"]& /@ hvLightLinear[h1]] / d1 + Total[
                #[[2]] hvMetric[#[[1]], "lightP"]& /@ hvLightLinear[h2]] / d2;
            result = Join[result, ({#[[1]], -2 hp #[[2]]}& /@ w0)]
        ];
        result =
            Select[
                hvCombine[result],
                Length[#[[1]]] ===
                    If[sector === "Mass",
                        2,
                        3
                    ]&
            ];
        ({#[[1]], Together[#[[2]] / (d1 d2)]}& /@ result)
    ];

hvLightTag[tag_] :=
    Which[
        StringStartsQ[tag, "n"],
            LorentzIndex["nu" <> StringDrop[tag, 1], D],
        tag === "f1",
            Momentum[k1, D],
        tag === "f2",
            Momentum[k2, D],
        tag === "lightP",
            Momentum[p]
    ];

hvBladeTraceToFC[terms_List, sector_] :=
    Module[{cols, multiplier, expr},
        cols =
            LorentzIndex /@
                If[sector === "Mass",
                    {hvC, hvD},
                    {hvC, hvD, hvRho}
                ];
        multiplier =
            If[sector === "Mass",
                -4 I / 192,
                -8 I / 1536
            ];
        expr =
            Total[
                Map[
                    Function[term,
                        multiplier (term[[2]] /. metricTag[a_, b_] :> Pair[hvLightTag[a], hvLightTag[
                            b]]) Det[Outer[Pair, hvLightTag /@ term[[1]], cols]]
                    ],
                    terms
                ]
            ];
        If[sector === "Momentum",
            expr = expr /. Momentum[p] -> LorentzIndex[hvRho]
        ];
        Collect[ExpandScalarProduct[Expand[expr]], Pair[_, _], Together]
    ];

hvBarRules = {Pair[Momentum[k1], Momentum[k1]] -> xb, Pair[Momentum[k2], Momentum[k2]] -> yb,
     Pair[Momentum[k1], Momentum[k2]] -> zb, Pair[Momentum[k2], Momentum[k1]] -> zb, Pair[Momentum[
    k1, D - 4], Momentum[k1, D - 4]] -> x - xb, Pair[Momentum[k2, D - 4], Momentum[k2, D - 4]]
    -> y - yb, Pair[Momentum[k1, D - 4], Momentum[k2, D - 4]] -> z - zb, Pair[Momentum[k2, D -
    4], Momentum[k1, D - 4]] -> z - zb};

hvToScalar[x_] :=
    Together[ExpandScalarProduct[x] /. hvBarRules];

(* Antisymmetric-index substitution performs the determinant contraction
   before multiplying large tensor sums. This is exact in barred space. *)

hvFastBladeProject[term_, sector_] :=
    Module[{rows, coefficient, expression, tensor12, tensor13, tensor23},
        rows = Take[hvLightTag[#], 1]& /@ term[[1]];
        coefficient = term[[2]] /. metricTag[a_, b_] :> Pair[hvLightTag[a], hvLightTag[b]];

        tensor12 = hvTensor33 /. {LorentzIndex[hvC] -> rows[[1]], LorentzIndex[hvD] -> rows
            [[2]]};
        If[sector === "Mass",
            expression = (-8 I / 192) coefficient tensor12,
            tensor13 = hvTensor33 /. {LorentzIndex[hvC] -> rows[[1]], LorentzIndex[hvD] ->
                rows[[3]]};
            tensor23 = hvTensor33 /. {LorentzIndex[hvC] -> rows[[2]], LorentzIndex[hvD] ->
                rows[[3]]};
            expression = (-16 I / 1536) coefficient (tensor12 Pair[rows[[3]], LorentzIndex[
                hvRho]] - tensor13 Pair[rows[[2]], LorentzIndex[hvRho]] + tensor23 Pair[rows[[1]], LorentzIndex[
                hvRho]]);
            expression = expression /. Momentum[p] -> LorentzIndex[hvRho]
        ];
        hvToScalar[Contract[Expand[expression]]]
    ];

hvPhotonDen = x y w;

hvRecords33 = {};

Do[
    hvBlades = Association @ Table[sector -> hvElectronBlades[order, sector], {sector, {"Mass",
         "Momentum"}}];
    AppendTo[hvRecords33, <|"ElectronOrder" -> order, "ElectronProjectorSelectedBlades" ->
        hvBlades|>],
    {order, Permutations[Range[3]]}
];

hvCombinedBlades = Association @ Table[sector -> ({#[[1]], Together[#[[2]] / 6]}& /@ hvCombine[
    Join @@ (#["ElectronProjectorSelectedBlades"][sector]& /@ hvRecords33)]), {sector, {"Mass",
     "Momentum"}}];

hvCombinedTraces = Association @ Table[sector -> hvBladeTraceToFC[hvCombinedBlades[sector],
     sector], {sector, {"Mass", "Momentum"}}];

Print["BMHV six-order electron trace leaves ", LeafCount /@ Values[hvCombinedTraces]];

hvProjectedCombined =
    Association @
        Table[
            hvStart = AbsoluteTime[];
            hvBladeScalars =
                MapIndexed[
                    Function[{term, position},
                        hvTermStart = AbsoluteTime[];
                        hvTermScalar = hvFastBladeProject[term, sector];
                        Print["BMHV blade ", sector, " ", First[position], "/", Length[hvCombinedBlades[
                            sector]], " seconds ", AbsoluteTime[] - hvTermStart];
                        hvTermScalar
                    ],
                    hvCombinedBlades[sector]
                ];
            hvScalar = Together[Total[hvBladeScalars] / hvPhotonDen];
            Print["BMHV combined rank3 ", sector, " seconds ", AbsoluteTime[] - hvStart];
            sector -> hvScalar,
            {sector, {"Mass", "Momentum"}}
        ];

hvTotal33 = Together[hvProjectedCombined["Mass"] + 2 hvProjectedCombined["Momentum"]];

hvZero4D33 = Together[hvTotal33 /. {D -> 4, xb -> x, yb -> y, zb -> z}] === 0;

hvBarDegree33 = Max[Total /@ (First /@ CoefficientRules[Numerator[Together[hvTotal33]], {xb,
     yb, zb}])];

hvProjectionResult = <|"Scope" -> "Actual BMHV rank3 contact exchange in all6 electron orders, physical barred mass/p projectors; source coefficient phases and subtractions remain separate",
     "WickContactTensor" -> hvHeavy33, "RawSymmetricTrace" -> hvRaw33, "PhysicalProjectorTensor"
     -> hvTensor33, "Records" -> hvRecords33, "CombinedElectronBlades" -> hvCombinedBlades, "ProjectedCombinedSectors"
     -> hvProjectedCombined, "MassPlusTwiceMomentum" -> hvTotal33, "BarredGramVariables" -> HoldForm[
    {xb == k1bar . k1bar, yb == k2bar . k2bar, zb == k1bar . k2bar}], "MaximumBarGramDegree" ->
     hvBarDegree33, "Literal4DLimitZero" -> hvZero4D33, "GlobalDOrientationAverageComputed" ->
    False, "CountertermsAndFiniteMatchingComputed" -> False|>;

(* Exports: computed records *)

Put[hvProjectionResult, FileNameJoin[{hvOut, "trace_projected33.wl"}]];

Export[FileNameJoin[{hvOut, "trace_projected33_checks.json"}], <|"AllPassed" -> hvZero4D33,
     "Literal4DLimitZero" -> hvZero4D33, "MaximumBarGramDegree" -> hvBarDegree33, "All6ElectronOrders"
     -> Length[hvRecords33] === 6,   "FullLeadingMatchingComputed" -> False
    |>, "RawJSON"];

Print["BMHV rank3 scalar bar degree ", hvBarDegree33, "; D4 zero ", hvZero4D33];

If[!hvZero4D33,
    Exit[3]
];
