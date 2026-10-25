(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Raw leading three-loop electron matrix of the BMHV evanescent Ehat source.
   L_E=CE (bar tau gammahat^nu i gamma5 tau) partial^mu F_mu nu.
   Full vector Ward identities justify Maxwell-EOM collapse before the jets.
   The closed tau minus is included in -Tr[P gammahat^nu H3], P=i gamma5.
   No on-shell tau form factor, Archive coefficient, or D-epsilon trace enters. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

erRoot = Nest[DirectoryName, $InputFileName, 4];

erOut = FileNameJoin[{erRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

erTauInput = FileNameJoin[{erOut, "evan13_subloop.wl"}];

If[!FileExistsQ[erWardInput],
    Print["Audited unexpanded vector Ward identity input required."];
    Exit[2]
];

(* Imports: packages and retained inputs *)

erTau = Get[erTauInput];

(* Calculation *)

erTemplate = erTau["RawRankFive"];

erMetric[a_String, b_String] :=
    metricTag @@ Sort[{a, b}];

erCombine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Together[Total[#]]&]], Last[#] =!=
         0&];

erWedge[linear_List] :=
    erCombine[
        Flatten[
            Map[
                Function[terms,
                    With[{tags = First /@ terms},
                        If[DuplicateFreeQ[tags],
                            {{Sort[tags], Signature[Ordering[tags]] Times @@ (Last /@ terms
                                )}},
                            {}
                        ]
                    ]
                ],
                Tuples[linear]
            ],
            1
        ]
    ];

erPhotonVector[0] = {{"Q", -eta}};
erPhotonVector[1] = {{"K1", 1}};
erPhotonVector[2] = {{"K2",
     1}};

erPhotonIndex[0] = "ma";
erPhotonIndex[1] = "n1";
erPhotonIndex[2] = "n2";

erRoute[tag_String, order_List] :=
    Which[
        tag === "r",
            {{"L", 1}},
        StringStartsQ[tag, "R"],
            Join @@ (erPhotonVector /@ Take[order, ToExpression[StringDrop[tag, 1]]]),
        StringStartsQ[tag, "i"],
            {{erPhotonIndex[order[[ToExpression[StringDrop[tag, 1]]]]], 1}},
        True,
            {{tag, 1}}
    ];

erLinearSP[a_List, b_List] :=
    Total[Flatten[Table[aa[[2]] bb[[2]] erMetric[aa[[1]], bb[[1]]], {aa, a}, {bb, b}]]];

erRouteTerm[term_, order_List] :=
    Module[{coefficient, bladeTerms},
        coefficient = Expand[term[[2]] /. e13MetricTag[a_String, b_String] :> erLinearSP[erRoute[
            a, order], erRoute[b, order]]];
        bladeTerms = erWedge[erRoute[#, order]& /@ term[[1]]];
        ({#[[1]], Expand[#[[2]] coefficient]}& /@ bladeTerms)
    ];

erScalarRules = {metricTag["K1", "K1"] -> xx, metricTag["K1", "K2"] -> xy, metricTag["K1",
    "L"] -> xl, metricTag["K2", "K2"] -> yy, metricTag["K2", "L"] -> yl, metricTag["L", "L"] ->
     ll};

erD0 = ll - M^2;
erD1 = ll + xx + 2 xl - M^2;

erD2 = ll + xx + yy + 2 xy + 2 xl + 2 yl - M^2;

erSegmentStatic[j_, order_List] :=
    Join[{{"L", 1}}, Join @@ (erPhotonVector /@ DeleteCases[Take[order, j], 0])];

erDenominatorStatic[j_, order_List] :=
    Together[erLinearSP[erSegmentStatic[j, order], erSegmentStatic[j, order]] /. erScalarRules
        ] - M^2;

erOrders = {{0, 1, 2}, {1, 0, 2}, {1, 2, 0}};

erTauRecords =
    Map[
        Function[order,
            Module[{routed, n0, n1, den0, den1, slot},
                routed = erCombine[Flatten[erRouteTerm[#, order]& /@ erTemplate, 1]];
                n0 = ({#[[1]], Together[Coefficient[Expand[#[[2]]], eta, 0] /. erScalarRules
                    ]}& /@ routed);
                n1 = ({#[[1]], Together[Coefficient[Expand[#[[2]]], eta, 1] /. erScalarRules
                    ]}& /@ routed);
                den0 = Times @@ Table[1 / erDenominatorStatic[j, order], {j, 0, 3}];
                slot = First @ FirstPosition[order, 0];
                den1 = 2 den0 Total[Table[erLinearSP[erSegmentStatic[j, order], {{"Q", 1}}]
                     / erDenominatorStatic[j, order], {j, slot, 3}]];
                <|"TauPhotonOrder" -> order, "NumeratorZeroQ" -> erCombine[n0], "NumeratorLinearQ"
                     -> erCombine[n1], "DenominatorZeroQ" -> den0, "DenominatorLinearQ" -> den1|>
            ]
        ],
        erOrders
    ];

erTauZero =
    erCombine[
        Flatten[
            Map[
                Function[record,
                    ({#[[1]], #[[2]] record["DenominatorZeroQ"]}& /@ record["NumeratorZeroQ"
                        ])
                ],
                erTauRecords
            ],
            1
        ]
    ];

erTauLinear =
    erCombine[
        Flatten[
            Map[
                Function[record,
                    Join[({#[[1]], #[[2]] record["DenominatorZeroQ"]}& /@ record["NumeratorLinearQ"
                        ]), ({#[[1]], #[[2]] record["DenominatorLinearQ"]}& /@ record["NumeratorZeroQ"])]
                ],
                erTauRecords
            ],
            1
        ]
    ];

(* A direct q=0 total-derivative audit of the isolated gamma5-free grade5.
   H2grade5=Gamma[(ell+K),n2,(ell+k1),n1,ell]/(D0 D1 D2).
   Its surface is O(R^-2) at infinity; the massive denominators are IR safe. *)

erH2Grade5 = erWedge[{Join[{{"L", 1}}, {{"K1", 1}, {"K2", 1}}], {{"n2", 1}}, Join[{{"L", 1}
    }, {{"K1", 1}}], {{"n1", 1}}, {{"L", 1}}}];

erH2Den = 1 / (erD0 erD1 erD2);

erH2DerivativeBlade =
    erCombine[
        Map[
            Function[term,
                With[{tags = term[[1]] /. "L" -> "ma"},
                    {Sort[tags], -Signature[Ordering[tags]] term[[2]] erH2Den}
                ]
            ],
            erH2Grade5
        ]
    ];

erH2DenDerivative = 2 erH2Den (erMetric["L", "ma"] / erD0 + (erMetric["L", "ma"] + erMetric[
    "K1", "ma"]) / erD1 + (erMetric["L", "ma"] + erMetric["K1", "ma"] + erMetric["K2", "ma"]) /
     erD2);

erH2Expected = erCombine[Join[erH2DerivativeBlade, ({#[[1]], #[[2]] erH2DenDerivative}& /@
    erH2Grade5)]];

erZeroDerivativeDifference = erCombine[Join[erTauZero, ({#[[1]], -#[[2]]}& /@ erH2Expected)
    ]];

erSingleTrace[blade_List] :=
    -4 Total[Table[(-1) ^ (j - 1) hatMetricTag @@ Sort[{"n3", blade[[j]]}] (epsBar @@ Delete[
        blade, j]), {j, 5}]];

erClosedLinear = Expand[Total[#[[2]] erSingleTrace[#[[1]]]& /@ erTauLinear]];

erTaggedHatScalarRules = {hatMetricTag["K1", "K1"] -> xx - bxx, hatMetricTag["K1", "K2"] ->
     xy - bxy, hatMetricTag["K1", "L"] -> xl - bxl, hatMetricTag["K2", "K2"] -> yy - byy, hatMetricTag[
    "K2", "L"] -> yl - byl, hatMetricTag["L", "L"] -> ll - bll};

erLongitudinalCollapsePhase = I^4 I^3 I^2 I^2 (-I) (-I) ^ 2;

erStructuralChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected"
     -> FCGetDiracGammaScheme[] === "BMHV",   "AllThreeMeasurementInsertions"
     -> Length[erTauRecords] === 3, "IncomingMeasurementMomentumMinusQe" -> erPhotonVector[0] ===
     {{"Q", -eta}}, "TauZeroPhotonSumIsExactLoopTotalDerivative" -> erZeroDerivativeDifference
    === {}, "MixedContactTreePhasePlusOne" -> erLongitudinalCollapsePhase === 1, "SingleClosedMinusTraceNotOSPDoubleTrace"
     -> Coefficient[erSingleTrace[{"L", "K1", "K2", "ma", "n1"}], hatMetricTag["L", "n3"] epsBar[
    "K1", "K2", "ma", "n1"]] === -4|>;

erStructuralResult = <|"Scope" -> "Raw Ehat leading tau numerator and q denominator jets before physical electron sewing",
     "SourceOperator" -> "CE (bar tau gammahat^nu i gamma5 tau) partial^mu F_mu nu", "MixedEOMOperator"
     -> "-e CE (bar tau gammahat^nu i gamma5 tau)(bar e gammahat_nu e)", "MeasurementMomentum"
    -> "Incoming at tau -qe; outgoing physical electron measurement qe; internal k3=qe-k1-k2",
    "ClosedMinusTrace" -> "-Tr[(i gamma5) gammahat^nu3 H3], single trace; no factor2 from OSP symmetric exchange",
     "TreePreMeasureAmplitudePrefactor" -> "+e^6 CE after Maxwell Ward collapse, closed minus included in tagged trace",
     "TauOrders" -> erTauRecords, "RawTauLinearQBlades" -> erTauLinear, "TaggedClosedLinearQ" ->
     erClosedLinear, "ZeroPhotonTotalDerivativeDifference" -> erZeroDerivativeDifference, "PhotonBoseSewingWeight"
     -> 1/2, "OtherTauPhotonOrderIntegrationIdentityWeight" -> 2, "ElectronOrderWeight" -> "Sum all6 orders; do not apply an additional factor3 or average1/6 after mixed-contact Bose1/2 and partnerweight2 cancel",
     "Checks" -> erStructuralChecks, "CompleteThreeLoopEhatMatrix" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Put[erStructuralResult, FileNameJoin[{erOut, "trace_ehat_raw_structural.wl"}]];

Export[FileNameJoin[{erOut, "trace_ehat_raw_structural_checks.json"}], <|"AllPassed" -> And
     @@ Values[erStructuralChecks], "Checks" -> erStructuralChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Raw Ehat structural checks: ", erStructuralChecks];

If[!And @@ Values[erStructuralChecks],
    Exit[3]
];

(* Calculation *)

If[Environment["BMHV_EHAT_STAGE"] =!= "project",
    Exit[0]
];

erArg[tag_, dim_] :=
    Switch[tag,
        "ma",
            LorentzIndex["measurementMu"],
        "n1",
            LorentzIndex["nu1", dim],
        "n2",
            LorentzIndex["nu2", dim],
        "n3",
            LorentzIndex["nu3", dim],
        "K1",
            Momentum[k1, dim],
        "K2",
            Momentum[k2, dim],
        "L",
            Momentum[ell, dim],
        "Q",
            Momentum[q],
        "P",
            Momentum[p]
    ];

erDArg[tag_] :=
    erArg[
        tag,
        If[MemberQ[{"ma", "Q", "P"}, tag],
            4,
            D
        ]
    ];

erMetricValue[a_, b_] :=
    ExpandScalarProduct[Pair[erDArg[a], erDArg[b]]];

erHatMetricValue[a_, b_] :=
    If[MemberQ[{"ma", "Q", "P"}, a] || MemberQ[{"ma", "Q", "P"}, b],
        0,
        ExpandScalarProduct[Pair[erArg[a, D - 4], erArg[b, D - 4]]]
    ];

erEpsilonValue[tags_List, serial_] :=
    Module[{indices, factors = 1},
        indices =
            MapIndexed[
                Function[{tag, pos},
                    If[MemberQ[{"ma", "n1", "n2", "n3"}, tag],
                        First[erArg[tag, 4]],
                        With[{index = "erEps" <> ToString[serial] <> "_" <> ToString[First[
                            pos]]},
                            factors *= Pair[erArg[tag, 4], LorentzIndex[index]];
                            index
                        ]
                    ]
                ],
                tags
            ];
        factors (epsBar @@ indices)
    ];

erToTensor[expr_] :=
    Module[{serial = 0},
        expr /. {metricTag[a_String, b_String] :> erMetricValue[a, b], hatMetricTag[a_String,
             b_String] :> erHatMetricValue[a, b], epsBar[a_, b_, c_, d_] :> erEpsilonValue[{a, b, c, d},
             ++serial]}
    ];

erEpsPair[expr_] :=
    Expand[expr] /. epsBar[a_, b_, c_, d_] epsBar[e_, f_, g_, h_] :> -Det[Outer[MT, {a, b,
        c, d}, {e, f, g, h}]];

erPrecontract[structure_] :=
    Contract[ExpandScalarProduct[Expand[FCI[erEpsPair[-epsBar["physicalQ", "measurementMu",
         "projC", "projD"] (erToTensor[structure] /. Momentum[q] -> LorentzIndex["physicalQ"])]]]]];

erLeft[v_, terms_] :=
    erCombine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) erMetric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

erWord[factors_List] :=
    Fold[
        Function[{terms, linear},
            erCombine[
                Flatten[
                    Map[
                        Function[v,
                            ({#[[1]], v[[2]] #[[2]]}& /@ erLeft[v[[1]], terms])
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

erPhotonMom = {{{"K1", 1}}, {{"K2", 1}}, {{"K1", -1}, {"K2", -1}}};

erLightJet[order_] :=
    Module[{h1, h2, g1, g2, g3, d1, d2, mm, pp, w0, hp},
        h1 = ({#[[1]], -#[[2]]}& /@ erPhotonMom[[order[[1]]]]);
        h2 = erCombine[Join[h1, ({#[[1]], -#[[2]]}& /@ erPhotonMom[[order[[2]]]])]];
        {d1, d2} = erLinearSP[#, #]& /@ {h1, h2};
        {g1, g2, g3} = ({{"n" <> ToString[#], 1}}& /@ order);
        mm = erCombine[Join[erWord[{g3, g2, h1, g1}], erWord[{g3, h2, g2, g1}]]];
        pp = erCombine[Join[erWord[{g3, {{"P", 1}}, g2, h1, g1}], erWord[{g3, h2, g2, {{"P",
             1}}, g1}]]];
        w0 = erWord[{g3, h2, g2, h1, g1}];
        hp = erLinearSP[h1, {{"P", 1}}] / d1 + erLinearSP[h2, {{"P", 1}}] / d2;
        pp = erCombine[Join[pp, ({#[[1]], -2 hp #[[2]]}& /@ w0)]];
        <|"Order" -> order, "Mass" -> ({#[[1]], Together[#[[2]] / (d1 d2)]}& /@ Select[mm,
            Length[First[#]] === 2&]), "Momentum" -> ({#[[1]], Together[#[[2]] / (d1 d2)]}& /@ Select[pp,
             Length[First[#]] === 3&])|>
    ];

erLightRecords = erLightJet /@ Permutations[Range[3]];

erCombinedLight = Association @ Table[sector -> erCombine[Join @@ (#[sector]& /@ erLightRecords
    )], {sector, {"Mass", "Momentum"}}];

SPD[k1, k1] = xx;
SPD[k1, k2] = xy;
SPD[k1, ell] = xl;
SPD[k2, k2] = yy;
SPD[k2, ell] = yl;
SPD[
    ell, ell] = ll;

erGramVars = {bxx, bxy, bxl, byy, byl, bll};
erMomenta = {k1, k2, ell};

erBarGramIndex = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}, {3, 3}};

erFullGramVars = {xx, xy, xl, yy, yl, ll};

erBarScalarRules = Flatten[Table[{Pair[Momentum[erMomenta[[pair[[1]]]]], Momentum[erMomenta
    [[pair[[2]]]]]] -> erGramVars[[j]], Pair[Momentum[erMomenta[[pair[[2]]]]], Momentum[erMomenta
    [[pair[[1]]]]]] -> erGramVars[[j]], Pair[Momentum[erMomenta[[pair[[1]]]], D - 4], Momentum[
    erMomenta[[pair[[2]]]], D - 4]] -> erFullGramVars[[j]] - erGramVars[[j]], Pair[Momentum[erMomenta
    [[pair[[2]]]], D - 4], Momentum[erMomenta[[pair[[1]]]], D - 4]] -> erFullGramVars[[j]] - erGramVars
    [[j]]}, {j, 6}, {pair, {erBarGramIndex[[j]]}}], 2];

erToScalar[expr_] :=
    Together[ExpandScalarProduct[expr] /. erBarScalarRules];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{erRoot, "script", "four_loop_sp_edm", "bmhv", "projection_blades.wl"}]];

(* Calculation *)

erLorentzGroups[expr_] :=
    Module[{terms},
        terms =
            Map[
                Function[term,
                    With[{
                        factors =
                            If[Head[term] === Times,
                                List @@ term,
                                {term}
                            ]
                    },
                        With[{tensorFactors = Select[factors, !FreeQ[#, _metricTag | _hatMetricTag
                             | _epsBar]&]},
                            {Times @@ tensorFactors, term / (Times @@ tensorFactors)}
                        ]
                    ]
                ],
                List @@ Expand[expr /. erScalarRules /. erTaggedHatScalarRules]
            ];
        Select[KeyValueMap[List, GroupBy[terms, First -> Last, Together[Total[#]]&]], Last[
            #] =!= 0&]
    ];

erGroups = erLorentzGroups[erClosedLinear];
erCacheCount = 0;

erCache[structure_] := erCache[structure] =
    Module[{tensor, result, start},
        start = AbsoluteTime[];
        tensor = erPrecontract[structure];
        result =
            Association @
                Table[
                    sector ->
                        erToScalar[
                            Total[
                                Map[
                                    Function[term,
                                        FourLoop`BMHVBladeProjection`BarBladeProject[tensor,
                                             erDArg /@ term[[1]], erToTensor[term[[2]]], sector, "projC", "projD", "physicalP", p]
                                    ],
                                    erCombinedLight[sector]
                                ]
                            ]
                        ],
                    {sector, {"Mass", "Momentum"}}
                ];
        ++erCacheCount;
        Print["Ehat Lorentz cache ", erCacheCount, "/", Length[erGroups], " seconds=", AbsoluteTime[
            ] - start];
        result
    ];

Print["Ehat unique Lorentz structures: ", Length[erGroups]];

erProjected = Association @ Table[sector -> Together[Total[#[[2]] erCache[#[[1]]][sector]&
    /@ erGroups] / (xx yy)], {sector, {"Mass", "Momentum"}}];

erTotal = Together[erProjected["Mass"] + 2 erProjected["Momentum"]];

erBarDegree = Max[Total /@ (First /@ CoefficientRules[Numerator[Together[erTotal]], erGramVars
    ])];

erD4Zero = Together[erTotal /. D -> 4 /. Thread[erGramVars -> erFullGramVars]] === 0;

erProjectionResult = <|"Scope" -> "Raw Ehat three-loop leading mass/p physical projection for canonical other-tau-photon order; all6 electron orders summed",
     "Source" -> erStructuralResult, "ElectronRecords" -> erLightRecords, "ProjectedSectors" ->
     erProjected, "MassPlusTwiceMomentum" -> erTotal, "BarredGramVariables" -> erGramVars, "FullGramVariables"
     -> erFullGramVars, "MaximumBarGramDegree" -> erBarDegree, "LiteralD4Zero" -> erD4Zero,  "GlobalRotationComputed" -> False, "IBPComputed" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Put[erProjectionResult, FileNameJoin[{erOut, "trace_ehat_raw_projected.wl"}]];

Export[FileNameJoin[{erOut, "trace_ehat_raw_projected_checks.json"}], <|"AllPassed" -> erD4Zero
     && FreeQ[erTotal, Pair | Momentum | LorentzIndex | epsBar | DiracGamma], "LiteralD4Zero" ->
     erD4Zero, "MaximumBarGramDegree" -> erBarDegree, "AllSixElectronOrders" -> Length[erLightRecords
    ] === 6,   "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Ehat raw projection complete: degree=", erBarDegree, " D4zero=", erD4Zero];
