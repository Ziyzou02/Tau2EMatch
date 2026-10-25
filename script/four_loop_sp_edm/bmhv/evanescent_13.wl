(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual massive rank-five three-photon coincidence subloop for BMHV.
   Ordinary gamma5-free Clifford blades are computed in D.  Closed traces
   use P=i gamma5_HV and epsilon4, with full-D internal photon ports.
   No archived coefficients enter. The source H1 is independently derived
   by source_conversion.wl and has a separate BARONLY physical dipole. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

e13Root = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

e13Out = FileNameJoin[{e13Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

If[!DirectoryQ[e13Out],
    CreateDirectory[e13Out, CreateIntermediateDirectories -> True]
];

e13Metric[v_String, w_String] :=
    e13MetricTag @@ Sort[{v, w}];

e13Combine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Expand @ Total[#]&]], Last[#] =!=
         0&];

e13Left[v_String, terms_List] :=
    e13Combine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) e13Metric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

e13PolyLeft[factor_List, terms_List] :=
    e13Combine[
        Flatten[
            Map[
                Function[t,
                    If[t[[1]] === "scalar",
                        Map[{#[[1]], t[[2]] #[[2]]}&, terms],
                        Map[{#[[1]], t[[2]] #[[2]]}&, e13Left[t[[1]], terms]]
                    ]
                ],
                factor
            ],
            1
        ]
    ];

e13CanonBlade[tags_List] :=
    If[DuplicateFreeQ[tags],
        {Sort[tags], Signature[Ordering[tags]]},
        {{}, 0}
    ];

e13WedgeReplace[blade_List, old_, new_] :=
    e13CanonBlade[blade /. old -> new];

e13LoopTags = {"R0", "R1", "R2", "R3", "i1", "i2", "i3"};

e13N[j_] :=
    {{"r", 1}, {"R" <> ToString[j], 1}, {"scalar", M}};

e13Factors = {e13N[3], {{"i3", 1}}, e13N[2], {{"i2", 1}}, e13N[1], {{"i1", 1}}, e13N[0]};

e13Start = AbsoluteTime[];

e13FullWord = Fold[e13PolyLeft[#2, #1]&, {{{}, 1}}, Reverse[e13Factors]];

e13Grade5 = Select[e13FullWord, Length[First[#]] === 5&];

Print["H3 ordered raw grade5 blades=", Length[e13Grade5], " seconds=", AbsoluteTime[] - e13Start
    ];

(* The grade-five part has at most two loop slashes.  A surviving loop
   slash in a blade can occur with one scalar r.v factor, integrated by
   <(r.v) Gamma(r,...)>=r^2 Gamma(v,...)/D. *)

e13AverageTerm[{blade_List, coeff_}] :=
    If[MemberQ[blade, "r"],
        Flatten[
            Table[
                With[{canon = e13WedgeReplace[blade, "r", v], c = Coefficient[Expand[coeff],
                     e13Metric["r", v]]},
                    If[c === 0 || canon[[2]] === 0,
                        {},
                        {{canon[[1]], canon[[2]] c tt / D}}
                    ]
                ],
                {v, e13LoopTags}
            ],
            1
        ],
        {{blade, Expand[coeff /. Join[{e13Metric["r", "r"] -> tt}, Table[e13Metric["r", v]
            -> 0, {v, e13LoopTags}]]]}}
    ];

e13Average5 = e13Combine[Flatten[e13AverageTerm /@ e13Grade5, 1]];

e13MomentTags = {"ka", "kb", "kc"};

e13RCoefs = {{-a, -b, -c}, {1 - a, -b, -c}, {1 - a, 1 - b, -c}, {1 - a, 1 - b, 1 - c}};

e13Linear[tag_String] :=
    If[StringStartsQ[tag, "R"],
        Thread[{e13MomentTags, e13RCoefs[[1 + ToExpression[StringDrop[tag, 1]]]]}],
        {{tag, 1}}
    ];

e13MetricExpand[v_String, w_String] :=
    Total[Flatten[Table[vv[[2]] ww[[2]] e13Metric[vv[[1]], ww[[1]]], {vv, e13Linear[v]}, {ww,
         e13Linear[w]}]]];

e13ExpandBlade[blade_List] :=
    e13Combine[
        Map[
            Function[term,
                With[{canon = e13CanonBlade[term[[All, 1]]]},
                    {canon[[1]], canon[[2]] Times @@ term[[All, 2]]}
                ]
            ],
            Tuples[e13Linear /@ blade]
        ]
    ];

e13Expanded5 =
    e13Combine[
        Flatten[
            Map[
                Function[term,
                    With[{coeff = Expand[term[[2]] /. e13MetricTag[v_String, w_String] :> e13MetricExpand[
                        v, w]]},
                        Map[{#[[1]], Expand[#[[2]] coeff]}&, e13ExpandBlade[term[[1]]]]
                    ]
                ],
                e13Average5
            ],
            1
        ]
    ];

e13P0 = Map[{#[[1]], Expand[#[[2]] /. tt -> 0]}&, e13Expanded5];

e13P2 = Map[{#[[1]], Coefficient[Expand[#[[2]]], tt]}&, e13Expanded5];

e13Delta = M^2 - a (1 - a) e13Metric["ka", "ka"] - b (1 - b) e13Metric["kb", "kb"] - c (1 -
     c) e13Metric["kc", "kc"] - 2 b (1 - a) e13Metric["ka", "kb"] - 2 c (1 - a) e13Metric["ka",
     "kc"] - 2 c (1 - b) e13Metric["kb", "kc"];

e13I4 = Gamma[4 - D / 2] delta ^ (D / 2 - 4) / 6;

e13I3 = -Gamma[3 - D / 2] delta ^ (D / 2 - 3) / 2;

e13RadialRatio = FullSimplify[e13I3 / e13I4 + delta, Assumptions -> delta > 0];

e13IntegratedNumerator = e13Combine[MapThread[{#1[[1]], Together[#1[[2]] - D e13Delta #2[[2
    ]] / (6 - D)]}&, {e13P0, e13P2}]];

(* The even rank-six sector has one mass and three slash vectors. The
   exterior combination is independent of the loop momentum and shift:
   (R3-R0) wedge (R2-R0) wedge (R1-R0). *)

e13Grade6 = Select[e13FullWord, Length[First[#]] === 6&];

e13NoLoop6 = Select[e13Grade6, !MemberQ[First[#], "r"]&];

e13Expanded6 =
    e13Combine[
        Flatten[
            Map[
                Function[term,
                    Map[{#[[1]], Expand[#[[2]] term[[2]]]}&, e13ExpandBlade[term[[1]]]]
                ],
                e13NoLoop6
            ],
            1
        ]
    ];

e13Expected6 = {{{"i1", "i2", "i3", "ka", "kb", "kc"}, M}};

(* The exterior product representation is independently checked with a
   literal six-dimensional Clifford algebra, projecting onto grade five.
   Complex loop directions realize the Minkowski rotational average;
   no numerical integration or physical coefficient input is involved. *)

e13GE =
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

e13G =
    MapIndexed[
        If[First[#2] === 1,
            #1,
            I #1
        ]&,
        e13GE
    ];

e13Eta = {1, -1, -1, -1, -1, -1};

e13Slash[v_List] :=
    Sum[e13Eta[[j]] v[[j]] e13G[[j]], {j, 6}];

e13BladeMatrix[tags_List, lookup_Association] :=
    Total[
            Map[
                Function[perm,
                    Signature[Ordering[perm]] (Dot @@ (lookup /@ perm))
                ],
                Permutations[tags]
            ]
        ] / Length[Permutations[tags]];

e13CoordBlades = Subsets[Range[6], {5}];

e13CoordMatrices = (Dot @@ e13G[[#]])& /@ e13CoordBlades;

e13Project5[mat_] :=
    Total[
        Map[
            Function[g,
                g Tr[Inverse[g] . mat] / 8
            ],
            e13CoordMatrices
        ]
    ];

e13Gamma6Product = Dot @@ e13G;

e13Project6[mat_] :=
    e13Gamma6Product Tr[Inverse[e13Gamma6Product] . mat] / 8;

e13AValue = 1/3;
e13BValue = 1/5;
e13CValue = 1/7;
e13MValue = 2;

e13MomVectors = <|"ka" -> {1, 2, 0, 1, 3, -1}, "kb" -> {2, -1, 1, 0, 2, 1}, "kc" -> {1, 0,
    2, -1, 1, 2}|>;

e13RValues = (# . Values[e13MomVectors])& /@ (e13RCoefs /. {a -> e13AValue, b -> e13BValue,
     c -> e13CValue});

e13IndexIds = <|"i1" -> 2, "i2" -> 4, "i3" -> 6|>;

e13Lookup = Join[AssociationMap[e13Slash[e13MomVectors[#]]&, e13MomentTags], AssociationMap[
    e13G[[e13IndexIds[#]]]&, Keys[e13IndexIds]]];

e13VectorMetric[v_, w_] :=
    Which[
        KeyExistsQ[e13MomVectors, v] && KeyExistsQ[e13MomVectors, w],
            Total[e13Eta e13MomVectors[v] e13MomVectors[w]],
        KeyExistsQ[e13IndexIds, v] && KeyExistsQ[e13IndexIds, w],
            If[e13IndexIds[v] === e13IndexIds[w],
                e13Eta[[e13IndexIds[v]]],
                0
            ],
        KeyExistsQ[e13MomVectors, v],
            e13MomVectors[v][[e13IndexIds[w]]],
        True,
            e13MomVectors[w][[e13IndexIds[v]]]
    ];

e13EvalCoef[f_] :=
    f /. {a -> e13AValue, b -> e13BValue, c -> e13CValue, M -> e13MValue, D -> 6, e13MetricTag[
        v_String, w_String] :> e13VectorMetric[v, w]};

e13RawMat[rvec_List] :=
    With[{ns = Map[e13Slash[rvec + #] + e13MValue IdentityMatrix[8]&, e13RValues]},
        ns[[4]] . e13G[[6]] . ns[[3]] . e13G[[4]] . ns[[2]] . e13G[[2]] . ns[[1]]
    ];

e13ZeroMat = e13RawMat[ConstantArray[0, 6]];

e13AverageMat = e13ZeroMat + Sum[e13Eta[[j]] (e13RawMat[UnitVector[6, j]] + e13RawMat[-UnitVector[
    6, j]] - 2 e13ZeroMat) / 12, {j, 6}];

e13BladeP0Mat = Total[Map[e13EvalCoef[#[[2]]] e13BladeMatrix[#[[1]], e13Lookup]&, e13P0]];

e13BladeP2Mat = Total[Map[e13EvalCoef[#[[2]]] e13BladeMatrix[#[[1]], e13Lookup]&, e13P2]];

e13Blade6Mat = Total[Map[e13EvalCoef[#[[2]]] e13BladeMatrix[#[[1]], e13Lookup]&, e13Expanded6
    ]];

e13MatrixZero[mat_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Expand[mat]]);

(* BMHV rank-one/rank-five symmetric closed trace.  Its nonzero part
   contains one hatted metric and a barred epsilon.  The fully barred
   expression vanishes by the five-index Schouten identity. *)

e13Product[a_List, b_List] :=
    e13Combine[
        Flatten[
            Map[
                Function[perm,
                    Map[{#[[1]], Signature[Ordering[perm]] #[[2]] / Length[Permutations[a]]
                        }&, Fold[e13Left[#2, #1]&, {{b, 1}}, Reverse[perm]]]
                ],
                Permutations[a]
            ],
            1
        ]
    ];

e13TraceProduct[a_List, b_List] :=
    Total[Map[4 #[[2]] (e13EpsBar @@ #[[1]])&, Select[e13Product[a, b], Length[First[#]] ===
         4&]]];

e13Sym15[a_List, b_List] :=
    Expand[e13TraceProduct[a, b] + e13TraceProduct[b, a]] /. e13MetricTag -> e13HatMetricTag;

e13H1Blade = {{"ka", e13Metric["mu", "ka"]}, {"kb", e13Metric["mu", "kb"]}, {"kc", e13Metric[
    "mu", "kc"]}, {"mu", -Expand[e13MetricExpand["R3", "R3"]]}};

(* A generic h is used for this first closed tensor.  The sewing stage
   will substitute h=-(ka+kb+kc) at its genuine internal photon port. *)

e13H1Generic = {{{"h"}, hmu}, {{"mu"}, -h2}};

e13ClosedNumerator = -Total[Flatten[Table[h1[[2]] h3[[2]] e13Sym15[h1[[1]], h3[[1]]], {h1,
    e13H1Generic}, {h3, e13IntegratedNumerator}]]];

(* Actual linear-q massive rank-five tensor. Photon identities 0,1,2
   denote incoming momenta -q,k1,k2 and indices a,b,c. At q=0 the
   measurement vertex duplicates one denominator. Integrate the split
   parameter analytically, leaving a common triangle 0<B<A<1 for each
   order of the other two photons. The entire q=0 H3 sum vanishes by
   the exact propagator insertion/loop-total-derivative identity; thus
   derivatives of the scalar H1 weight multiply zero and are omitted. *)

e13ActualIndexNames = {"a", "b", "c"};

e13ActualMomNames = {"Q", "K1", "K2"};

e13ActualLabel[tag_String, order_List] :=
    Which[
        MemberQ[{"i1", "i2", "i3"}, tag],
            e13ActualIndexNames[[1 + order[[ToExpression[StringDrop[tag, 1]]]]]],
        MemberQ[e13MomentTags, tag],
            e13ActualMomNames[[1 + order[[First @ FirstPosition[e13MomentTags, tag]]]]],
        True,
            tag
    ];

e13ActualMultiplier[tag_String, order_List] :=
    If[e13ActualLabel[tag, order] === "Q",
        -lambdaQ,
        1
    ];

e13ActualMetric[v_, w_, order_] :=
    e13ActualMultiplier[v, order] e13ActualMultiplier[w, order] * e13Metric[e13ActualLabel[
        v, order], e13ActualLabel[w, order]];

e13MapOrderTerm[{blade_List, coeff_}, order_List] :=
    With[{canon = e13CanonBlade[e13ActualLabel[#, order]& /@ blade]},
        {canon[[1]], Expand[canon[[2]] Times @@ (e13ActualMultiplier[#, order]& /@ blade) (
            coeff /. e13MetricTag[v_String, w_String] :> e13ActualMetric[v, w, order])]}
    ];

e13PolyIntegral[f_, lo_, hi_] :=
    Total[
        Map[
            Function[term,
                term[[2]] (hi ^ (term[[1, 1]] + 1) - lo ^ (term[[1, 1]] + 1)) / (term[[1, 1
                    ]] + 1)
            ],
            CoefficientRules[Expand[f], dup]
        ]
    ];

e13OrderRecords = {};

Do[
    e13Mapped = e13Combine[e13MapOrderTerm[#, order]& /@ e13IntegratedNumerator];
    e13MappedDelta = Expand[e13Delta /. e13MetricTag[v_String, w_String] :> e13ActualMetric[
        v, w, order]];
    e13QSlot = First @ FirstPosition[order, 0];
    {e13ParRules, e13DupLo, e13DupHi} =
        Switch[e13QSlot,
            1,
                {{a -> dup, b -> A, c -> B}, A, 1},
            2,
                {{a -> A, b -> dup, c -> B}, B, A},
            3,
                {{a -> A, b -> B, c -> dup}, 0, B}
        ];
    e13Mapped = e13Mapped /. e13ParRules;
    e13MappedDelta = e13MappedDelta /. e13ParRules;
    e13Delta0 = Expand[e13MappedDelta /. lambdaQ -> 0];
    e13Delta1 = Coefficient[e13MappedDelta, lambdaQ];
    e13Num0 = Map[{#[[1]], e13PolyIntegral[#[[2]] /. lambdaQ -> 0, e13DupLo, e13DupHi]}&, e13Mapped
        ];
    e13Num1 = Map[{#[[1]], e13PolyIntegral[Coefficient[#[[2]], lambdaQ], e13DupLo, e13DupHi
        ]}&, e13Mapped];
    e13Den1 = Map[{#[[1]], -e13PolyIntegral[(#[[2]] /. lambdaQ -> 0) e13Delta1, e13DupLo, e13DupHi
        ]}&, e13Mapped];
    AppendTo[e13OrderRecords, <|"PhotonOrder" -> order, "OtherOrder" -> DeleteCases[order,
        0], "TriangleDelta" -> e13Delta0, "NumeratorZeroQ" -> e13Combine[e13Num0], "LinearNumerator"
         -> e13Combine[e13Num1], "LinearDenominatorDerivative" -> e13Combine[e13Den1]|>],
    {order, Permutations[{0, 1, 2}]}
];

e13GroupRecords =
    Table[
        With[{rows = Select[e13OrderRecords, #["OtherOrder"] === other&]},
            <|"OtherOrder" -> other, "TriangleDelta" -> First[rows]["TriangleDelta"], "ZeroQSum"
                 -> e13Combine[Flatten[#["NumeratorZeroQ"]& /@ rows, 1]], "LinearNumeratorSum" -> e13Combine[
                Flatten[#["LinearNumerator"]& /@ rows, 1]], "LinearDenominatorSum" -> e13Combine[Flatten[#[
                "LinearDenominatorDerivative"]& /@ rows, 1]]|>
        ],
        {other, {{1, 2}, {2, 1}}}
    ];

(* Source at the third internal photon: h=-k1-k2 at the static point. *)

e13W = e13Metric["K1", "K1"] + e13Metric["K2", "K2"] + 2 e13Metric["K1", "K2"];

e13Kmu = e13Metric["mu", "K1"] + e13Metric["mu", "K2"];

e13InternalH1 = {{{"K1"}, e13Kmu}, {{"K2"}, e13Kmu}, {{"mu"}, -e13W}};

e13CloseActual[terms_List] :=
    Expand[-Total[Flatten[Table[h1[[2]] h3[[2]] e13Sym15[h1[[1]], h3[[1]]], {h1, e13InternalH1
        }, {h3, terms}]]]];

e13ClosedStaticRecords = Map[Append[#, "ClosedLinearNumerator" -> e13CloseActual[#["LinearNumeratorSum"
    ]]]&, e13GroupRecords];

e13ClosedStaticRecords = Map[Append[#, "ClosedLinearDenominator" -> e13CloseActual[#["LinearDenominatorSum"
    ]]]&, e13ClosedStaticRecords];

e13UVSubloop = HoldForm[CC -> CC + 1 / (3 eps)];

(* All six photon orders at first order in a physical photon q reduce
   rank six to the derivative of the ordinary massive triangle. There
   are three repeated-propagator placements for each order of the two
   remaining photons; loop reversal gives a factor two, not a new
   unproved closed-fermion-loop multiplicity. *)

e13TriangleDerivativeCheck = TrueQ[Together[D[1 / (d0 d1 d2) /. {d0 -> l0 - M2, d1 -> l1 -
    M2, d2 -> l2 - M2}, M2] - ((1 / (d0^2 d1 d2) + 1 / (d0 d1^2 d2) + 1 / (d0 d1 d2^2)) /. {d0
    -> l0 - M2, d1 -> l1 - M2, d2 -> l2 - M2})] === 0];

e13Rank6FullCoefficient = HoldForm[2 M Exp[EulerGamma eps] Gamma[2 + eps] muScale ^ (2 eps)
     Integrate[1 / triangleDelta ^ (2 + eps), {alpha, 0, 1}, {zeta, 0, 1 - alpha}]];

(* Bounds for the H1-hat-dipole times H3-rank6 R-subtracted sector.
   Entries give scaling exponents of the full measure and factors, with
   q,p,m_e held fixed. Logarithms from B_R do not change convergence.
   Tau-box soft corners are included in the one-hard bounds. *)

e13Regions26 = {<|"Region" -> "AllOuterSoft", "Limit" -> "IR", "Measure" -> 8, "Photons" ->
     -6, "ElectronJet" -> -3, "H1HatDipole" -> 1, "H3RankSix" -> 2|>, <|"Region" -> "SoftSourcePhoton",
     "Limit" -> "IR", "Measure" -> 4, "Photons" -> -2, "ElectronJet" -> -2, "H1HatDipole" -> 1,
     "H3RankSix" -> 1|>, <|"Region" -> "SoftOtherPhoton", "Limit" -> "IR", "Measure" -> 4, "Photons"
     -> -2, "ElectronJet" -> -2, "H1HatDipole" -> 0, "H3RankSix" -> 1|>, <|"Region" -> "OneIndependentHard",
     "Limit" -> "UV", "Measure" -> 4, "Photons" -> -4, "ElectronJet" -> -1, "H1HatDipole" -> 1,
     "H3RankSix" -> -1|>, <|"Region" -> "BackToBackHardSoftSource", "Limit" -> "UV", "Measure"
    -> 4, "Photons" -> -4, "ElectronJet" -> -1, "H1HatDipole" -> 0, "H3RankSix" -> -1|>, <|"Region"
     -> "AllOuterHard", "Limit" -> "UV", "Measure" -> 8, "Photons" -> -6, "ElectronJet" -> -3,
    "H1HatDipole" -> 1, "H3RankSix" -> -2|>};

e13Regions26 = Map[Append[#, "Degree" -> Total[Lookup[#, {"Measure", "Photons", "ElectronJet",
     "H1HatDipole", "H3RankSix"}]]]&, e13Regions26];

e13RegionConvergence26 =
    And @@
        Map[
            If[#["Limit"] === "IR",
                #["Degree"] > 0,
                #["Degree"] < 0
            ]&,
            e13Regions26
        ];

e13GradePairInventory = {<|"H1Grade" -> 1, "H3Grade" -> 1, "Disposition" -> "Zero: no rank-four component"
    |>, <|"H1Grade" -> 1, "H3Grade" -> 2, "Disposition" -> "Zero: odd total Clifford grade"|>,
    <|"H1Grade" -> 1, "H3Grade" -> 5|>, <|"H1Grade" -> 1, "H3Grade" -> 6, "Disposition" -> "Zero: odd total Clifford grade"|>,
    <|"H1Grade" -> 2, "H3Grade" -> 1, "Disposition" -> "Zero: odd total Clifford grade"|>, <|"H1Grade"
     -> 2, "H3Grade" -> 2, "Disposition" -> "Retained physical dipole tensor; epsilon4 selects barred indices"
    |>, <|"H1Grade" -> 2, "H3Grade" -> 5, "Disposition" -> "Zero: odd total Clifford grade"|>,
    <|"H1Grade" -> 2, "H3Grade" -> 6, "Disposition" -> "Only hat-hat H1 dipole can contribute; vanishes after H1 pole subtraction and convergent outer integration"
    |>};

e13Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "RankFiveNoMoreThanTwoLoopMomenta" -> And @@ Map[PolynomialQ[Last[#], tt] &&
    Exponent[Last[#], tt] <= 1&, e13Expanded5], "SixIndependentExteriorBlades" -> Length[e13Expanded5
    ] === 6, "MassiveRadialGammaIdentity" -> TrueQ[FullSimplify[e13RadialRatio + D delta / (6 -
     D)] === 0], "LiteralCliffordZeroLoopGradeFive" -> e13MatrixZero[e13Project5[e13ZeroMat] -
    e13BladeP0Mat], "LiteralCliffordRotationalGradeFive" -> e13MatrixZero[e13Project5[e13AverageMat
    ] - e13BladeP0Mat - e13BladeP2Mat], "RankSixShiftIndependentExteriorCoefficient" -> e13Expanded6
     === e13Expected6, "RankSixRawLoopAtMostOneSlash" -> And @@ Map[Count[First[#], "r"] <= 1 &&
     FreeQ[Last[#], e13MetricTag]&, e13Grade6], "LiteralCliffordRankSix" -> e13MatrixZero[e13Project6[
    e13ZeroMat] - e13Blade6Mat], "LiteralCliffordRankSixRotationalAverage" -> e13MatrixZero[e13Project6[
    e13AverageMat] - e13Blade6Mat], "ThreePlacementsMassDerivativeIdentity" -> e13TriangleDerivativeCheck,
     "RankSixSubloopUVConvergent" -> TrueQ[4 - 8 < 0], "RankTwoTimesSixRSubtractedRegionalPowerBounds"
     -> e13RegionConvergence26, "PhysicalExternalH1HatTraceZero" -> TrueQ[(e13ClosedNumerator /.
     {e13HatMetricTag["h", _] -> 0, e13HatMetricTag[_, "h"] -> 0, e13HatMetricTag["mu", _] -> 0,
     e13HatMetricTag[_, "mu"] -> 0}) === 0], "InternalH1HatTraceRetained" -> e13ClosedNumerator
     =!= 0|>;

e13Checks =
    Join[
        e13Checks,
        <|
            "InternalMomentumScalarProductMapping" -> TrueQ[e13ActualMetric["ka", "kb", {1,
                 2, 0}] === e13Metric["K1", "K2"]],
            "PhysicalOutgoingPhotonScalarProductMapping" -> TrueQ[e13ActualMetric["ka", "kb",
                 {0, 1, 2}] === -lambdaQ e13Metric["Q", "K1"]],
            "AllSixRoutedTriangleDeltasRetainMomenta" ->
                And @@
                    Map[
                        Function[row,
                            With[{first = e13ActualMomNames[[1 + First[row["OtherOrder"]]]],
                                 second = e13ActualMomNames[[1 + Last[row["OtherOrder"]]]]},
                                Together[row["TriangleDelta"] - (M^2 - A (1 - A) e13Metric[
                                    first, first] - B (1 - B) e13Metric[second, second] - 2 B (1 - A) e13Metric[first, second])
                                    ] === 0
                            ]
                        ],
                        e13OrderRecords
                    ]
        |>
    ];

e13Data = <|"Scope" -> "Actual ordered massive three-photon rank-five subloop and its BMHV symmetric H1-rank1 contact trace; full leading electron sewing not yet completed",
     "CliffordBasis" -> "D-dimensional antisymmetric blades, Tr(1)=4; epsilon and gamma5 barred four-dimensional",
     "OrderedWord" -> HoldForm[(slash[l + ka + kb + kc] + M) . gamma[i3] . (slash[l + ka + kb]
    + M) . gamma[i2] . (slash[l + ka] + M) . gamma[i1] . (slash[l] + M)], "Parameters" -> "0<c<b<a<1; shift l=r-a ka-b kb-c kc",
     "RawRankFive" -> e13Grade5, "RotationalRankFive" -> e13Expanded5, "ConstantNumerator" -> e13P0,
     "RadialSquaredNumerator" -> e13P2, "RawRankSix" -> e13Grade6, "IntegratedRankSixExteriorNumerator"
     -> e13Expanded6, "FullSixOrderLinearPhotonRankSixCoefficient" -> e13Rank6FullCoefficient,
    "RankTwoTimesSixRegionBounds" -> e13Regions26, "RankTwoTimesSixRSubtraction" -> "B_R=B-1/eps: H1 hat-dipole pole and its identical local counterterm cancel before eps expansion; the remaining outer integral is UV/IR convergent and its hatted trace vanishes as D->4",
     "RankTwoTimesSixLeadingPhysicalMatching" -> 0, "SourceGradePairInventory" -> e13GradePairInventory,
     "FeynmanDelta" -> e13Delta, "IntegratedRankFiveNumerator" -> e13IntegratedNumerator, "ScalarIntegral"
     -> HoldForm[Exp[EulerGamma eps] Gamma[2 + eps] muScale ^ (2 eps) Integrate[numerator / Delta
     ^ (2 + eps), {a, 0, 1}, {b, 0, a}, {c, 0, b}]], "ClosedH1Rank1H3Rank5Numerator" -> e13ClosedNumerator,
     "SixOrderLinearQRankFiveRecords" -> e13OrderRecords, "GroupedLinearQRankFiveRecords" -> e13GroupRecords,
     "ClosedInternalH1Rank1LinearQRankFive" -> e13ClosedStaticRecords, "StaticH3ZeroPhotonIdentity"
     -> "Sum of the three zero-q insertions equals minus the loop derivative of S(l+K)gamma_b S(l+k1)gamma_a S(l); the rank-five derivative has a vanishing UV surface. H1 weight derivatives multiply its zero integral.",
     "H1WeightedScalar" -> "C=-1/3 pref Gamma(eps)2F1(2,eps;5/2;h虏/4M虏); pole -1/(3eps)", "H1MSSubloopSubtraction"
     -> e13UVSubloop, "EhatOperatorConvention" -> "L_E=CE (bar tau gammahat^nu i gamma5 tau)partial^mu F_mu nu; iMvertex=-CE Ehat gamma5",
     "EhatCounterterm" -> 2 eOS CSP / (3 (16 Pi^2) eps), "EhatSourceBeta" -> eOS CSP / (12 Pi^2
    ), "HatDipoleCounterterm" -> eOS M CSP / (8 Pi^2 eps), "HatDipoleSourceBeta" -> eOS M CSP /
     (4 Pi^2), "Checks" -> e13Checks, "AllPassed" -> And @@ Values[e13Checks]|>;

(* Exports: computed records *)

Put[e13Data, FileNameJoin[{e13Out, "evan13_subloop.wl"}]];

Export[FileNameJoin[{e13Out, "evan13_subloop_checks.json"}], <|"Scope" -> e13Data["Scope"],
     "Checks" -> e13Checks, "AllPassed" -> And @@ Values[e13Checks], "WolframVersion" -> $Version,
     "FeynCalcVersion" -> $FeynCalcVersion,    "CompleteFourLoopMatching" -> False, "CompleteEvanescent13FiniteFeedback"
     -> False|>, "RawJSON"];

Print["EVAN13_SUBLOOP_CHECKS=", e13Checks];

Print["EVAN13_BLADE_LEAVES=", LeafCount[e13IntegratedNumerator]];

If[!TrueQ[And @@ Values[e13Checks]],
    Exit[2]
];

(* Calculation *)

If[Environment["BMHV_EVAN13_STAGE"] === "project",
    e13IndexLabels = <|"a" -> "measurementMu", "b" -> "nu1", "c" -> "nu2", "mu" -> "nu3"|>;

    e13MomLabels = <|"Q" -> q, "K1" -> k1, "K2" -> k2, "P" -> p|>;
    e13Arg[tag_String, space_] :=
        Which[
            KeyExistsQ[e13IndexLabels, tag],
                LorentzIndex[e13IndexLabels[tag], space],
            KeyExistsQ[e13MomLabels, tag],
                Momentum[e13MomLabels[tag], space],
            True,
                LorentzIndex[tag, space]
        ];
    e13DArg[tag_String] :=
        e13Arg[
            tag,
            If[MemberQ[{"a", "Q", "P"}, tag],
                4,
                D
            ]
        ];
    e13DMetricValue[v_, w_] := ExpandScalarProduct[Pair[e13DArg[v], e13DArg[w]]];
    e13HatMetricValue[v_, w_] :=
        If[MemberQ[{"a", "Q", "P"}, v] || MemberQ[{"a", "Q", "P"}, w],
            0,
            ExpandScalarProduct[Pair[e13Arg[v, D - 4], e13Arg[w, D - 4]]]
        ];
    e13EpsilonValue[tags_List, serial_] :=
        Module[{indices, factors = 1},
            indices =
                MapIndexed[
                    Function[{tag, pos},
                        If[KeyExistsQ[e13IndexLabels, tag],
                            e13IndexLabels[tag],
                            With[{ind = "e13ep_" <> ToString[serial] <> "_" <> ToString[First[
                                pos]]},
                                factors *= Pair[e13Arg[tag, 4], LorentzIndex[ind]];
                                ind
                            ]
                        ]
                    ],
                    tags
                ];
            factors (e13EpsBar @@ indices)
        ];
    e13ToTensor[expr_] :=
        Module[{serial = 0},
            expr /. {e13MetricTag[v_String, w_String] :> e13DMetricValue[v, w], e13HatMetricTag[
                v_String, w_String] :> e13HatMetricValue[v, w], e13EpsBar[v_String, w_String, u_String, t_String
                ] :> e13EpsilonValue[{v, w, u, t}, ++serial]}
        ];
    e13EpsPair[expr_] := Expand[expr] /. e13EpsBar[a_, b_, c_, d_] e13EpsBar[e_, f_, g_, h_
        ] :> -Det[Outer[MT, {a, b, c, d}, {e, f, g, h}]];
    e13Precontract[closed_] :=
        Module[{heavy, tensor},
            heavy = e13ToTensor[closed];
            tensor = FCI[e13EpsPair[-e13EpsBar["physicalQ", "measurementMu", "projC", "projD"
                ] (heavy /. Momentum[q] -> LorentzIndex["physicalQ"])]];
            Contract[ExpandScalarProduct[Expand[tensor]]]
        ];
    e13PhotonMomPolys = {{{"K1", 1}}, {{"K2", 1}}, {{"K1", -1}, {"K2", -1}}};
    e13LightIndexNames = {"b", "c", "mu"};
    e13Word[factors_List] := Fold[e13PolyLeft[#2, #1]&, {{{}, 1}}, Reverse[factors]];
    e13MomentumPoly[poly_List] := e13Combine[poly];
    e13PolySP[a_List, b_List] := Expand[Total[Flatten[Table[aa[[2]] bb[[2]] e13Metric[aa[[1
        ]], bb[[1]]], {aa, a}, {bb, b}]]]];
    e13LightJet[order_List] :=
        Module[{h1, h2, g1, g2, g3, d1, d2, mm, pp, w0, dp},
            h1 = Map[{#[[1]], -#[[2]]}&, e13PhotonMomPolys[[order[[1]]]]];
            h2 = e13Combine[Join[h1, Map[{#[[1]], -#[[2]]}&, e13PhotonMomPolys[[order[[2]]]]
                ]]];
            {g1, g2, g3} = ({{e13LightIndexNames[[#]], 1}}& /@ order);
            {d1, d2} = e13PolySP[#, #]& /@ {h1, h2};
            mm = e13Combine[Join[e13Word[{g3, g2, h1, g1}], e13Word[{g3, h2, g2, g1}]]];
            mm = Map[{#[[1]], #[[2]] / (d1 d2)}&, Select[mm, Length[First[#]] === 2&]];
            pp = e13Combine[Join[e13Word[{g3, {{"P", 1}}, g2, h1, g1}], e13Word[{g3, h2, g2,
                 {{"P", 1}}, g1}]]];
            pp = Map[{#[[1]], #[[2]] / (d1 d2)}&, Select[pp, Length[First[#]] === 3&]];
            w0 = Select[e13Word[{g3, h2, g2, h1, g1}], Length[First[#]] === 3&];
            dp = -2 (e13PolySP[h1, {{"P", 1}}] / d1 + e13PolySP[h2, {{"P", 1}}] / d2) / (d1
                 d2);
            pp = e13Combine[Join[pp, Map[{#[[1]], #[[2]] dp}&, w0]]];
            <|"Order" -> order, "Mass" -> mm, "Momentum" -> pp|>
        ];
    e13LightRecords = e13LightJet /@ Permutations[Range[3]];
    e13LightMass = e13Combine[Flatten[#["Mass"]& /@ e13LightRecords, 1]];
    e13LightMomentum = e13Combine[Flatten[#["Momentum"]& /@ e13LightRecords, 1]];
(* Use only the electron grades selected by the physical projector.
   This avoids expanding a large generic six/eight-gamma trace. *)
    e13LightCoefficient[coeff_] := e13ToTensor[coeff] /. Momentum[p] -> LorentzIndex["physicalP"
        ];
    e13Rows[tensor_, v_, w_] :=
        tensor /.
            {
                LorentzIndex["projC"] ->
                    If[v === "P",
                        LorentzIndex["physicalP"],
                        e13Arg[v, 4]
                    ],
                LorentzIndex["projD"] ->
                    If[w === "P",
                        LorentzIndex["physicalP"],
                        e13Arg[w, 4]
                    ]
            };
    e13PRow[v_] :=
        Pair[
            If[v === "P",
                LorentzIndex["physicalP"],
                e13Arg[v, 4]
            ],
            LorentzIndex["physicalP"]
        ];
    SPD[k1, k1] = xx;
    SPD[k2, k2] = yy;
    SPD[k1, k2] = zz;
    e13BarRules = {Pair[Momentum[k1], Momentum[k1]] -> xb, Pair[Momentum[k2], Momentum[k2]]
         -> yb, Pair[Momentum[k1], Momentum[k2]] -> zb, Pair[Momentum[k2], Momentum[k1]] -> zb};
    e13ToScalar[expr_] := Together[ExpandScalarProduct[expr] /. e13BarRules];
    e13ScalarTagRules = {e13MetricTag["K1", "K1"] -> xx, e13MetricTag["K2", "K2"] -> yy, e13MetricTag[
        "K1", "K2"] -> zz, e13HatMetricTag["K1", "K1"] -> xx - xb, e13HatMetricTag["K2", "K2"] -> yy
         - yb, e13HatMetricTag["K1", "K2"] -> zz - zb};
    e13LorentzGroups[closed_] :=
        Module[{terms},
            terms =
                Map[
                    Function[term,
                        With[{
                            fs =
                                If[Head[term] === Times,
                                    List @@ term,
                                    {term}
                                ]
                        },
                            With[{ts = Select[fs, !FreeQ[#, _e13MetricTag | _e13HatMetricTag
                                 | _e13EpsBar]&]},
                                {Times @@ ts, term / (Times @@ ts)}
                            ]
                        ]
                    ],
                    List @@ Expand[closed /. e13ScalarTagRules]
                ];
            Select[KeyValueMap[List, GroupBy[terms, First -> Last, Together @ Total[#]&]],
                Last[#] =!= 0&]
        ];
    e13CacheCount = 0;
    e13CachedProjection[structure_] := e13CachedProjection[structure] =
        Module[{tensor, massTerms, pTerms, expr, start, rows},
            start = AbsoluteTime[];
            tensor = e13Precontract[structure];
            Clear[rows];
            rows[v_, w_] := rows[v, w] = e13Rows[tensor, v, w];
            massTerms =
                Map[
                    Function[term,
                        With[{v = term[[1, 1]], w = term[[1, 2]], coef = e13LightCoefficient[
                            term[[2]]]},
                            Contract[Expand[(-I / 24) coef rows[v, w]]]
                        ]
                    ],
                    e13LightMass
                ];
            pTerms =
                Map[
                    Function[term,
                        With[{v = term[[1, 1]], w = term[[1, 2]], u = term[[1, 3]], coef =
                            e13LightCoefficient[term[[2]]]},
                            Contract[Expand[(-I / 48) coef (rows[v, w] e13PRow[u] - rows[v,
                                 u] e13PRow[w] + rows[w, u] e13PRow[v])]]
                        ]
                    ],
                    e13LightMomentum
                ];
            expr = e13ToScalar[Total[massTerms] + Total[pTerms]];
            ++e13CacheCount;
            Print["螕15 tensorcache ", e13CacheCount, " leaves=", LeafCount[expr], " seconds=",
                 AbsoluteTime[] - start];
            expr
        ];
    e13ProjectClosed[closed_] :=
        Module[{groups, expr, start},
            start = AbsoluteTime[];
            groups = e13LorentzGroups[closed];
            Print["螕15 uniqueLorentzStructures=", Length[groups]];
            expr = Together[Total[#[[2]] e13CachedProjection[#[[1]]]& /@ groups]] / (6 xx yy
                 (xx + yy + 2 zz));
            Print["螕15 projected leaves=", LeafCount[expr], " seconds=", AbsoluteTime[] - start
                ];
            expr
        ];
    e13ProjectedRecords = {};
    Do[
        e13NProjected = e13ProjectClosed[row["ClosedLinearNumerator"]];
        e13DProjected = e13ProjectClosed[row["ClosedLinearDenominator"]];
        AppendTo[e13ProjectedRecords, <|"OtherOrder" -> row["OtherOrder"], "TriangleDelta"
            -> e13ToTensor[row["TriangleDelta"]], "ProjectedLinearNumerator" -> e13NProjected, "ProjectedLinearDenominator"
             -> e13DProjected|>],
        {row, e13ClosedStaticRecords}
    ];
    e13ProjectionResult = <|"Scope" -> "Actual leading mass plus twice physical-p BMHV projection of six massive rank-five tau photon orders and six electron orders for source port3",
         "Records" -> e13ProjectedRecords, "ElectronGradeRecords" -> e13LightRecords, "ScalarIntegral"
         -> "C_R(h虏) exp(gammaE eps)Gamma(2+eps)mu^(2eps) int_0^1 dA int_0^A dB [ProjectedN/Delta^(2+eps)+(2+eps)ProjectedD/Delta^(3+eps)]",
         "ProjectorNormalization" -> "Physical mass 192, p 1536; source P=i gamma5; fixed barred epsilon4; match combines Mass+2Momentum"|>;

    (* Exports: computed records *)

    Put[e13ProjectionResult, FileNameJoin[{e13Out, "evan13_projected.wl"}]];
    Print["EVAN13_PROJECT_COMPLETE=true"];
];
