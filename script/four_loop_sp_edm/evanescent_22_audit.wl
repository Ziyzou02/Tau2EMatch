(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual D-dimensional rank-four contact remainder. The odd C-even Clifford
   grades cancel before traces. This calculates the remaining rank-four product
   with a formal rank-four gamma5 trace and the existing paired-epsilon EDM
   projection. All scalar triangle subloops are UV finite before D->4. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCClearScalarProducts[];

(* Calculation *)

evRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

evOut = FileNameJoin[{evRoot, "numer_out", "four_loop_sp_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{evRoot, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

(* Calculation *)


evCombine[terms_List] :=
    KeyValueMap[List, GroupBy[terms, First -> Last, Total]];

(* Chevalley multiplication gamma(v) Gamma[blade]=wedge(v,blade)+interior.
   Blade labels are sorted once, keeping every antisymmetry sign explicit. *)

evLeft[v_String, terms_List] :=
    evCombine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) evMetric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

evBladeProduct[a_List, b_List] :=
    evCombine[
        Flatten[
            Map[
                Function[perm,
                    ({#[[1]], Signature[Ordering[perm]] #[[2]] / Length[Permutations[a]]}&
                        /@ Fold[evLeft[#2, #1]&, {{b, 1}}, Reverse[perm]])
                ],
                Permutations[a]
            ],
            1
        ]
    ];

evWedge[list_List] :=
    If[DuplicateFreeQ[list],
        {{Sort[list], Signature[Ordering[list]]}},
        {}
    ];

evWedgeLinear[list_List] :=
    evCombine[Flatten[Table[({#[[1]], Times @@ (Last /@ terms) #[[2]]}& /@ evWedge[First /@
         terms]), {terms, Tuples[list]}], 1]];

(* Independent extraction of the grade-four piece of one routed numerator.
   l,ka,kb are formal vector labels. All l-dependent blade terms cancel. *)

evLinL = {{"l", 1}};
evLinA = {{"ka", 1}};
evLinB = {{"kb", 1}};

evLinAB = Join[evLinL, evLinA, evLinB];
evLinLA = Join[evLinL, evLinA];

evGrade4A = evCombine[Join[evWedgeLinear[{evLinAB, {{"b", 1}}, evLinLA, {{"a", 1}}}], evWedgeLinear[
    {evLinAB, {{"b", 1}}, {{"a", 1}}, evLinL}], evWedgeLinear[{{{"b", 1}}, evLinLA, {{"a", 1}},
     evLinL}]]];

evGrade4A = Select[evGrade4A, Together[#[[2]]] =!= 0&];

evGrade4B = evCombine[Join[evWedgeLinear[{evLinAB, {{"a", 1}}, Join[evLinL, evLinB], {{"b",
     1}}}], evWedgeLinear[{evLinAB, {{"a", 1}}, {{"b", 1}}, evLinL}], evWedgeLinear[{{{"a", 1}},
     Join[evLinL, evLinB], {{"b", 1}}, evLinL}]]];

evGrade4B = Select[evGrade4B, Together[#[[2]]] =!= 0&];

Print["Two routed rank-four numerators /M: ", {evGrade4A, evGrade4B}];

(* A four-gamma trace with P=i gamma5 is 4 epsilon in this convention.
   Calibrate using ordinary four-dimensional matrices, not a remembered sign. *)

evGamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[0,
     {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};

evGamma5 = I Dot @@ evGamma;

evGamma5Trace = Tr[(I evGamma5) . (Dot @@ evGamma)];

(* The formal trace selects only grade four from the product of two blades.
   Tr(P Gamma4) is fixed as 4 epsilon; the same epsilon convention is used
   by the existing electron projector. The two rank-four coefficients are
   PS/4 and FP/4, so the symmetric exchange remainder is -PS FP Tr/8. *)

evMetric[v_String, w_String] :=
    spTag[v, w];

evGenericGrade4 = Select[evBladeProduct[{"a", "b", "u", "v"}, {"c", "d", "r", "s"}], Length[
    #[[1]]] === 4&];

Print["Generic rank4 times rank4 trace terms: ", Length[evGenericGrade4]];

(* Independent eight-dimensional Euclidean Clifford calibration. The two
   rank-four blades share precisely two basis vectors; their grade-four
   product is nonzero. This checks the generic exterior/interior algorithm
   against literal 16x16 matrices, rather than reusing a D4 vanishing test. *)

evGamma8 =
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
                        {j, 4}
                    ],
                {t, 2}
            ],
            {n, 4}
        ],
        1
    ];

evSpecialIndex = <|"a" -> 1, "b" -> 2, "u" -> 5, "v" -> 6, "c" -> 3, "d" -> 4, "r" -> 5, "s"
     -> 6|>;

evSpecialMetric[v_, w_] :=
    KroneckerDelta[evSpecialIndex[v], evSpecialIndex[w]];

evLiteralBlade[tags_List] :=
    Total[
            Map[
                Function[perm,
                    Signature[Ordering[perm]] (Dot @@ (evGamma8[[evSpecialIndex[#]]]& /@ perm
                        ))
                ],
                Permutations[tags]
            ]
        ] / Length[Permutations[tags]];

evLiteralP4 = Dot @@ evGamma8[[{1, 2, 3, 4}]];

evLiteralTarget = Tr[evLiteralP4 . evLiteralBlade[{"a", "b", "u", "v"}] . evLiteralBlade[{"c",
     "d", "r", "s"}]];

evLiteralReconstruction =
    Total[
        Map[
            Function[term,
                With[{coefficient = term[[2]] /. spTag -> evSpecialMetric},
                    If[coefficient === 0,
                        0,
                        coefficient Tr[evLiteralP4 . evLiteralBlade[term[[1]]]]
                    ]
                ]
            ],
            evGenericGrade4
        ]
    ];

evP = FourLoop`ThreeLoopEDMAmplitude`p;

evQ = FourLoop`ThreeLoopEDMAmplitude`q;

evM = FourLoop`ThreeLoopEDMAmplitude`m;

evK1 = FourLoop`ThreeLoopEDMAmplitude`k1;

evK2 = FourLoop`ThreeLoopEDMAmplitude`k2;

evMu = FourLoop`ThreeLoopEDMAmplitude`mu;

evMom = {evK1, evK2, -evK1 - evK2};
evNu = {"nu1", "nu2", "nu3"};

SPD[evK1, evK1] = x;
SPD[evK2, evK2] = y;
SPD[evK1, evK2] = z;

evSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

evSlash[0] = 0;
evSlash[a_] :=
    GSD[a];

evMapIndex["a"] = evMu;
evMapIndex["b"] = evNu[[3]];

evMapIndex["c"] = evNu[[1]];
evMapIndex["d"] = evNu[[2]];

evMapMomentum["u"] = evQ;
evMapMomentum["v"] = evMom[[3]];

evMapMomentum["r"] = evMom[[1]];
evMapMomentum["s"] = evMom[[2]];

evIndexTags = {"a", "b", "c", "d"};

evMetricValue[v_, w_] :=
    Which[
        MemberQ[evIndexTags, v] && MemberQ[evIndexTags, w],
            MTD[evMapIndex[v], evMapIndex[w]],
        MemberQ[evIndexTags, v],
            FVD[evMapMomentum[w], evMapIndex[v]],
        MemberQ[evIndexTags, w],
            FVD[evMapMomentum[v], evMapIndex[w]],
        True,
            evSp[evMapMomentum[v], evMapMomentum[w]]
    ];

evEpsilon[blade_List, serial_Integer] :=
    Module[{indices, factors = 1},
        indices =
            MapIndexed[
                Function[{tag, pos},
                    If[MemberQ[evIndexTags, tag],
                        evMapIndex[tag],
                        With[{index = "ev22_" <> ToString[serial] <> "_" <> ToString[First[
                            pos]]},
                            factors *= FVD[evMapMomentum[tag], index];
                            index
                        ]
                    ]
                ],
                blade
            ];
        factors FourLoop`ThreeLoopEDMAmplitude`EpsD[Sequence @@ indices]
    ];

evHeavy =
    Expand[
        -Total[
                MapIndexed[
                    Function[{term, pos},
                        (term[[2]] /. spTag -> evMetricValue) evEpsilon[term[[1]], First[pos
                            ]]
                    ],
                    evGenericGrade4
                ]
            ] / 2
    ];

(* evHeavy is the coefficient of PS[3] FP[3] in the Wick exchange difference. *)

evWardSoft = Contract[evHeavy FVD[evMom[[3]], evNu[[3]]]];

evElectron[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -evMom[[order[[1]]]];
        h2 = -evMom[[order[[1]]]] - evMom[[order[[2]]]];
        {d1, d2} = evSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ evNu[[order]];
        w0 = g3 . evSlash[h2] . g2 . evSlash[h1] . g1;
        <|"Mass" -> evM (g3 . g2 . evSlash[h1] . g1 + g3 . evSlash[h2] . g2 . g1) / (d1 d2),
             "Momentum" -> (g3 . evSlash[evP] . g2 . evSlash[h1] . g1 + g3 . evSlash[h2] . g2 . evSlash[
            evP] . g1) / (d1 d2) - 2 w0 (evSp[h1, evP] / d1 + evSp[h2, evP] / d2) / (d1 d2)|>
    ];

evPhotonDen = Times @@ (evSp[#, #]& /@ evMom);

evAlpha = "evProjQ";
evRho = "evProjP";
evC = "evProjC";
evD = "evProjD";

evPairTensors[expression_] :=
    expression /. (FourLoop`ThreeLoopEDMAmplitude`EpsD[a_, b_, c_, d_] * FourLoop`ThreeLoopEDMAmplitude`EpsD[
        e_, f_, g_, h_]) :> -Det[Outer[MTD, {a, b, c, d}, {e, f, g, h}]];

evProjectTensor = Expand[-FourLoop`ThreeLoopEDMAmplitude`EpsD[evAlpha, evMu, evC, evD] (FCI[
    evHeavy] /. Momentum[evQ, D] -> LorentzIndex[evAlpha, D])];

evProjectTensor = Contract[ExpandScalarProduct[Expand[evPairTensors[evProjectTensor]]]];

Print["Precontracted rank4 project tensor leaves ", LeafCount[evProjectTensor], "; D4 tensor zero ",
     Together[evProjectTensor /. D -> 4] === 0];

(* Exports: computed records *)

Put[evProjectTensor, FileNameJoin[{evOut, "evanescent_22_project_tensor.wl"}]];

(* Calculation *)

evFastProject[light_, sector_] :=
    Module[{word, basis, norm, lightTrace},
        word = FCI[DiracGammaExpand[ExpandScalarProduct[light]]];
        If[sector === "Mass",
            word = word / evM;
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[evC, evD];
            norm = 8 D (D - 1) (D - 2) (D - 3),
            word = word /. Momentum[evP, D] -> LorentzIndex[evRho, D];
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[evC, evD] . GAD[evRho] + GAD[evRho
                ] . FourLoop`ThreeLoopEDMAmplitude`SigmaD[evC, evD];
            norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
        ];
        lightTrace = DiracSimplify[DiracTrace[word . basis, DiracTraceEvaluate -> True]];
        Together[Contract[Expand[evProjectTensor lightTrace]]] / norm
    ];

evRecords = {};

Do[
    evJet = evElectron[order];
    evResult =
        Association @
            Table[
                evStarted = AbsoluteTime[];
                evScalar = Together[evFastProject[evJet[sector] / evPhotonDen, sector]];
                Print["22 rank4 remainder ", order, " ", sector, " seconds ", AbsoluteTime[
                    ] - evStarted];
                sector -> evScalar,
                {sector, {"Mass", "Momentum"}}
            ];
    AppendTo[evRecords, <|"ElectronOrder" -> order, "Projected" -> evResult|>],
    {order, Permutations[Range[3]]}
];

evTotal = Together[Total[Map[(#["Projected"]["Mass"] + 2 #["Projected"]["Momentum"])&, evRecords
    ]] / (6 I)];

evChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "RoutedGrade4TermsIdentical"
     -> evGrade4A === evGrade4B, "RoutedGrade4NoLoopMomentum" -> FreeQ[evGrade4A, "l"], "RankFourNonzeroNormalization"
     -> evGrade4A === {{{"a", "b", "ka", "kb"}, -1}}, "FiniteGamma5TraceCalibration" -> evGamma5Trace
     === 4, "LiteralEightDimensionalGradeFourProduct" -> evLiteralTarget === evLiteralReconstruction,
     "LiteralEightDimensionalProductNonzero" -> evLiteralTarget === -16, "Rank4PhotonAWardBlade"
     -> evWedge[{"ka", "b", "ka", "kb"}] === {}, "Rank4PhotonBWardBlade" -> evWedge[{"a", "kb",
     "ka", "kb"}] === {}, "AllSixElectronOrders" -> Length[evRecords] === 6, "AllD4ProjectedRemaindersZero"
     -> And @@ Flatten[Map[(Together[# /. D -> 4] === 0&) /@ Values[#["Projected"]]&, evRecords
    ]], "TotalD4RemainderZero" -> Together[evTotal /. D -> 4] === 0, "TotalD4RemainderSlopeFinite"
     -> FreeQ[Limit[evTotal / (D - 4), D -> 4], Indeterminate | ComplexInfinity | DirectedInfinity
    ]|>;

evResult = <|"Scope" -> "Actual symbolic-D rank-four contact-exchange remainder at port3, all6 electron orders, both light jets",
     "RoutedRank4NumeratorsPerM" -> {evGrade4A, evGrade4B}, "GenericRank4ProductTraceGrade4" ->
     evGenericGrade4, "LiteralEightDimensionalTrace" -> evLiteralTarget, "Records" -> evRecords,
     "CoefficientOfPS3FP3" -> evTotal, "D4RemainderSlope" -> Together[Limit[evTotal / (D - 4),
    D -> 4]], "Checks" -> evChecks|>;

(* Exports: computed records *)

Put[evResult, FileNameJoin[{evOut, "evanescent_22_audit.wl"}]];

Export[FileNameJoin[{evOut, "evanescent_22_checks.json"}], <|"Scope" -> evResult["Scope"],
    "Checks" -> evChecks, "AllPassed" -> And @@ Values[evChecks], "WolframVersion" -> $Version|>, "RawJSON"];

Print["Rank4 actual D audit: ", evChecks];

If[!And @@ Values[evChecks],
    Exit[2]
];
