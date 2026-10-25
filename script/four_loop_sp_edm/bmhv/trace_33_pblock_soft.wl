(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Raw massless hard H2 rank-three angular block at fixed K=k1+k2.
   The soft measurement H2 is its proven epsilon-zero leading tensor.
   The hard tau numerator and all internal indices remain D-dimensional.
   Both photon orders are kept by an exact pre-Taylor relabeling identity. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];
FCClearScalarProducts[];

(* Calculation *)

cpRoot = Nest[DirectoryName, $InputFileName, 4];

cpOut = FileNameJoin[{cpRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

cpLightInput = FileNameJoin[{cpOut, "trace_ehat_raw_projected.wl"}];

(* Imports: packages and retained inputs *)

cpLightData = Get[cpLightInput];

(* Calculation *)

cpAlgebraInput = FileNameJoin[{cpOut, "trace_algebra.wl"}];

(* Imports: packages and retained inputs *)

cpAlgebra = Get[cpAlgebraInput];

(* Calculation *)

cpSubloopInput = FileNameJoin[{DirectoryName[cpOut], "rank3_22_subloops.wl"}];

(* Imports: packages and retained inputs *)

cpSubloop = Get[
    cpSubloopInput];

(* Calculation *)

cpMetric[v_String, w_String] :=
    metricTag @@ Sort[{v, w}];

cpCombine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]], Together[Last[#]] =!= 0&
        ];

cpLeft[v_String, terms_List] :=
    cpCombine[
        Flatten[
            Map[
                Function[term,
                    With[{blade = First[term], coefficient = Last[term]},
                        Join[
                            If[MemberQ[blade, v],
                                {},
                                {{Sort[Prepend[blade, v]], coefficient Signature[Ordering[Prepend[
                                    blade, v]]]}}
                            ],
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) cpMetric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

cpWord[factors_List] :=
    Fold[
        Function[{terms, linear},
            cpCombine[
                Flatten[
                    Map[
                        Function[v,
                            ({First[#], Last[v] Last[#]}& /@ cpLeft[First[v], terms])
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

cpProduct[a_List, b_List] :=
    cpCombine[
        Flatten[
            Map[
                Function[perm,
                    ({First[#], Signature[Ordering[perm]] Last[#] / Length[Permutations[a]]
                        }& /@ Fold[cpLeft[#2, #1]&, {{b, 1}}, Reverse[perm]])
                ],
                Permutations[a]
            ],
            1
        ]
    ];

cpTrace[a_List, b_List] :=
    Total[4 Last[#] (epsBar @@ First[#])& /@ Select[cpProduct[a, b], Length[First[#]] === 4&
        ]];

cpSym[a_List, b_List] := cpSym[a, b] =
    Expand[cpTrace[a, b] + cpTrace[b, a]] /. metricTag -> hatMetricTag;

cpCanonical[term_] :=
    {Sort[First[term]], Signature[Ordering[First[term]]] (Last[term] /. metricTag[a_, b_] :>
         cpMetric[a, b])};

cpWedge[factors_List] :=
    Fold[
        Function[{terms, linear},
            cpCombine[
                Flatten[
                    Map[
                        Function[v,
                            Map[
                                Function[term,
                                    If[MemberQ[First[term], First[v]],
                                        Nothing,
                                        cpCanonical[{Append[First[term], First[v]], Last[term
                                            ] Last[v]}]
                                    ]
                                ],
                                terms
                            ]
                        ],
                        linear
                    ],
                    1
                ]
            ]
        ],
        {{{}, 1}},
        factors
    ];

cpKL = {{"K1", 1}, {"K2", 1}};
cpMinusK = {{"K1", -1}, {"K2", -1}};

cpHardA = Select[cpWord[{Join[{{"L", 1}}, cpKL], {{"n2", 1}}, {{"L", 1}, {"K1", 1}}, {{"n1",
     1}}, {{"L", 1}}}], Length[First[#]] === 3&];

cpSwap = {"K1" -> "K2", "K2" -> "K1", "n1" -> "n2", "n2" -> "n1"};

cpHardB = cpCombine[cpCanonical /@ (cpHardA /. cpSwap)];

cpSoft = cpCombine[Join[({First[#], ffA Last[#]}& /@ cpWedge[{{{"ma", 1}}, {{"n3", 1}}, {{"Q",
     1}}}]), ({First[#], ffB Last[#] cpMetric["Q", "V"] / w}& /@ cpWedge[{{{"ma", 1}}, {{"n3",
    1}}, cpMinusK}]), ({First[#], ffC Last[#] cpMetric["ma", "V"] / w}& /@ cpWedge[{{{"n3", 1}},
     {{"Q", 1}}, cpMinusK}]), ({First[#], ffE Last[#] cpMetric["n3", "V"] / w}& /@ cpWedge[{{{"ma",
     1}}, {{"Q", 1}}, cpMinusK}])]];

cpVRules = {metricTag[a_, "V"] :> -cpMetric[a, "K1"] - cpMetric[a, "K2"], metricTag["V", a_
    ] :> -cpMetric[a, "K1"] - cpMetric[a, "K2"]};

cpSoft = {First[#], Expand[Last[#] /. cpVRules]}& /@ cpSoft;

cpRawIncoming = Expand[-Total[Flatten[Table[Last[soft] Last[hard] cpSym[First[soft], First[
    hard]], {soft, cpSoft}, {hard, cpHardA}]]]];

cpLightRecords = cpLightData["ElectronRecords"];

(* Check the complete labelled set: a length-six list can contain duplicates. *)
cpElectronOrderCoverage = Sort[Lookup[cpLightRecords, "Order", Missing["Order"]]] === Sort[Permutations[Range[3]]];

cpCombinedLight = Association @ Table[sector -> ({First[#], Together[Last[#] / 6]}& /@ cpCombine[
    Join @@ (#[sector]& /@ cpLightRecords)]), {sector, {"Mass", "Momentum"}}];

cpLightSwapCheck = And @@ Table[cpCombine[Join[cpCanonical /@ (cpCombinedLight[sector] /. cpSwap
    ), ({First[#], -Last[#]}& /@ cpCombinedLight[sector])]] === {}, {sector, {"Mass", "Momentum"
    }}];

cpHardDenA = ll (ll + 2 xl + xx) (ll + 2 xl + 2 yl + xx + 2 xy + yy);

cpHardDenB = ll (ll + 2 yl + yy) (ll + 2 xl + 2 yl + xx + 2 xy + yy);

cpScalarMetric = {metricTag["K1", "K1"] -> xx, metricTag["K1", "K2"] -> xy, metricTag["K2",
     "K2"] -> yy, metricTag["K1", "L"] -> xl, metricTag["K2", "L"] -> yl, metricTag["L", "L"] ->
     ll};

cpStructuralChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBMHVSelected"
     -> FCGetDiracGammaScheme[] === "BMHV", "ActualClosedAlgebraAudited" -> And @@ Values[cpAlgebra[
    "Checks"]], "ActualSoftH2Derived" -> And @@ Values[cpSubloop["Checks"]], "Generic33TraceMatchesValidatedAlgebra"
     -> Expand[cpSym[{"a", "b", "u"}, {"c", "d", "v"}] - (cpAlgebra["GenericSymmetric33"] /. metricTag
     -> hatMetricTag)] === 0, "AllHardNumeratorsGradeThree" -> And @@ (Length[First[#]] === 3&
    /@ Join[cpHardA, cpHardB]), "SoftTensorHasLinearPhysicalQ" -> And @@ (MemberQ[First[#], "Q"
    ] || !FreeQ[Last[#], "Q"]& /@ cpSoft), "AllSixElectronOrdersAvailable" -> cpElectronOrderCoverage, "ElectronAveragePhotonRelabelInvariant" -> cpLightSwapCheck, "HardPhotonOrderDenominatorRelabelExact"
     -> Together[(cpHardDenA /. {xx -> yy, yy -> xx, xl -> yl, yl -> xl}) - cpHardDenB] === 0|>;

cpStructural = <|"Scope" -> "Actual raw massless hard H2 rank-three numerator and proven leading soft H2 tensor before physical projection",
     "SoftH2IncomingMeasurementBlades" -> cpSoft, "RawHardH2CanonicalOrder" -> cpHardA, "RawHardH2PartnerOrder"
     -> cpHardB, "RawIncomingClosedGamma5Tensor" -> cpRawIncoming, "CombinedElectronBladesAverage"
     -> cpCombinedLight, "HardTauDenominatorCanonical" -> cpHardDenA, "PhotonOrderRelabelMap" ->
     cpSwap, "HardPhotonOrderWeight" -> 2, "WeightProof" -> "Both hard H2 photon orders are related by k1<->k2, nu1<->nu2 with ell unchanged; full six-order electron average and fixed K are invariant. Unit-Jacobian relabel before any integration gives twice canonical hard order.",
     "SoftTensorScope" -> "epsilon-zero leading massless integrated H2 only; its higher-epsilon and forests are not replaced by this angular block",
     "Checks" -> cpStructuralChecks|>;

cpStructuralPath = FileNameJoin[{cpOut, "trace_33_pblock_soft_structural.wl"}];

(* Exports: computed records *)

Put[cpStructural,
     cpStructuralPath];

Export[FileNameJoin[{cpOut, "trace_33_pblock_soft_structural_checks.json"}], <|"AllPassed"
    -> And @@ Values[cpStructuralChecks], "Checks" -> cpStructuralChecks  |>, "RawJSON"];

Print["Raw Γ33 p-block structural checks: ", cpStructuralChecks];

If[!And @@ Values[cpStructuralChecks],
    Exit[3]
];

(* Calculation *)

If[Environment["BMHV_PBLOCK_STAGE"] =!= "project",
    Exit[0]
];

cpArg[tag_, dim_] :=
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

cpDArg[tag_] :=
    cpArg[
        tag,
        If[MemberQ[{"ma", "Q", "P"}, tag],
            4,
            D
        ]
    ];

cpMetricValue[a_, b_] :=
    ExpandScalarProduct[Pair[cpDArg[a], cpDArg[b]]];

cpHatMetricValue[a_, b_] :=
    If[MemberQ[{"ma", "Q", "P"}, a] || MemberQ[{"ma", "Q", "P"}, b],
        0,
        ExpandScalarProduct[Pair[cpArg[a, D - 4], cpArg[b, D - 4]]]
    ];

cpEpsilonValue[tags_List, serial_] :=
    Module[{indices, factors = 1},
        indices =
            MapIndexed[
                Function[{tag, pos},
                    If[MemberQ[{"ma", "n1", "n2", "n3"}, tag],
                        First[cpArg[tag, 4]],
                        With[{index = "cpEps" <> ToString[serial] <> "_" <> ToString[First[
                            pos]]},
                            factors *= Pair[cpArg[tag, 4], LorentzIndex[index]];
                            index
                        ]
                    ]
                ],
                tags
            ];
        factors (epsBar @@ indices)
    ];

cpToTensor[expr_] :=
    Module[{serial = 0},
        expr /. {metricTag[a_String, b_String] :> cpMetricValue[a, b], hatMetricTag[a_String,
             b_String] :> cpHatMetricValue[a, b], epsBar[a_, b_, c_, d_] :> cpEpsilonValue[{a, b, c, d},
             ++serial]}
    ];

cpEpsPair[expr_] :=
    Expand[expr] /. epsBar[a_, b_, c_, d_] epsBar[e_, f_, g_, h_] :> -Det[Outer[MT, {a, b,
        c, d}, {e, f, g, h}]];

cpPrecontract[structure_] :=
    Contract[ExpandScalarProduct[Expand[FCI[cpEpsPair[-epsBar["physicalQ", "measurementMu",
         "projC", "projD"] (cpToTensor[structure] /. Momentum[q] -> LorentzIndex["physicalQ"])]]]]];

SPD[k1, k1] = xx;
SPD[k1, k2] = xy;
SPD[k1, ell] = xl;
SPD[k2, k2] = yy;
SPD[k2, ell] = yl;
SPD[
    ell, ell] = ll;

cpBarVars = {bxx, bxy, bxl, byy, byl, bll};
cpMomenta = {k1, k2, ell};

cpFullVars = {xx, xy, xl, yy, yl, ll};
cpGramIndex = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3
    }, {3, 3}};

cpBarScalarRules = Flatten[Table[{Pair[Momentum[cpMomenta[[pair[[1]]]]], Momentum[cpMomenta
    [[pair[[2]]]]]] -> cpBarVars[[j]], Pair[Momentum[cpMomenta[[pair[[2]]]]], Momentum[cpMomenta
    [[pair[[1]]]]]] -> cpBarVars[[j]], Pair[Momentum[cpMomenta[[pair[[1]]]], D - 4], Momentum[cpMomenta
    [[pair[[2]]]], D - 4]] -> cpFullVars[[j]] - cpBarVars[[j]], Pair[Momentum[cpMomenta[[pair[[
    2]]]], D - 4], Momentum[cpMomenta[[pair[[1]]]], D - 4]] -> cpFullVars[[j]] - cpBarVars[[j]]
    }, {j, 6}, {pair, {cpGramIndex[[j]]}}], 2];

cpToScalar[expr_] :=
    Together[ExpandScalarProduct[expr] /. cpBarScalarRules];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{cpRoot, "script", "four_loop_sp_edm", "bmhv", "projection_blades.wl"}]];

(* Calculation *)

cpGraphSource = FileNameJoin[{cpRoot, "script", "four_loop_sp_edm", "bmhv", "pair_graph_contract.wl"
    }];

(* Imports: packages and retained inputs *)

Get[cpGraphSource];

(* Calculation *)

DownValues[FourLoop`BMHVBladeProjection`BarBladeProject] = DownValues[FourLoop`BMHVBladeProjection`BarBladeProject
    ] /. FeynCalc`Contract -> FourLoop`BMHVPairGraph`PairGraphContract;

cpGroups =
    Select[
        KeyValueMap[
            List,
            GroupBy[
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
                    List @@ Expand[cpRawIncoming /. cpScalarMetric]
                ],
                First -> Last,
                Together[Total[#]]&
            ]
        ],
        Last[#] =!= 0&
    ];

cpCacheCount = 0;

cpCache[structure_] := cpCache[structure] =
    Module[{tensor, result, start},
        start = AbsoluteTime[];
        tensor = cpPrecontract[structure];
        result =
            Association @
                Table[
                    sector ->
                        cpToScalar[
                            Total[
                                Map[
                                    Function[term,
                                        FourLoop`BMHVBladeProjection`BarBladeProject[tensor,
                                             cpDArg /@ First[term], cpToTensor[Last[term]], sector, "projC", "projD", "physicalP", p]
                                    ],
                                    cpCombinedLight[sector]
                                ]
                            ]
                        ],
                    {sector, {"Mass", "Momentum"}}
                ];
        ++cpCacheCount;
        Print["Γ33 p-block cache ", cpCacheCount, "/", Length[cpGroups], " seconds=", AbsoluteTime[
            ] - start];
        result
    ];

Print["Γ33 p-block unique Lorentz structures: ", Length[cpGroups]];

(* physical q_e=-q_a supplies one minus; photon-order partner supplies two. *)

cpProjected = Association @ Table[sector -> Together[-2 Total[Last[#] cpCache[First[#]][sector
    ]& /@ cpGroups] / (xx yy (xx + 2 xy + yy) cpHardDenA) /. w -> xx + 2 xy + yy], {sector, {"Mass",
     "Momentum"}}];

cpTotal = Together[cpProjected["Mass"] + 2 cpProjected["Momentum"]];

cpBarDegree = Max[Total /@ (First /@ CoefficientRules[Numerator[cpTotal], cpBarVars])];

cpD4Zero = Together[cpTotal /. D -> 4 /. Thread[cpBarVars -> cpFullVars]] === 0;

cpProjectionPassed = And @@ Values[cpStructuralChecks] && cpElectronOrderCoverage && cpD4Zero && FreeQ[cpTotal, Pair | Momentum | LorentzIndex | epsBar | DiracGamma] && cpBarDegree <= 4;

cpProjectResult = <|"Scope" -> "Actual raw hard H2 BMHV Γ33 projection with leading soft H2 and both hard photon orders, electron average1/6; before p-block IBP",
     "ProjectedSectors" -> cpProjected, "MassPlusTwiceMomentum" -> cpTotal, "BarredGramVariables"
     -> cpBarVars, "FullGramVariables" -> cpFullVars, "HardPhotonOrderWeight" -> 2, "ElectronOrderWeight"
     -> 1/6, "RoutingSign" -> "Physical outgoing qe=-qa: minus incoming-soft tensor; already applied",
     "MaximumBarGramDegree" -> cpBarDegree, "LiteralD4Zero" -> cpD4Zero,  "CompleteFourLoopMatching" -> False|>;

(* Exports: computed records *)

Put[DownValues[cpCache], FileNameJoin[{cpOut, "trace_33_pblock_soft_lorentz_cache.wl"}]];

(* Calculation *)

cpProjectPath = FileNameJoin[{cpOut, "trace_33_pblock_soft_projected.wl"}];

(* Exports: computed records *)

Put[cpProjectResult,
     cpProjectPath];

Export[FileNameJoin[{cpOut, "trace_33_pblock_soft_projected_checks.json"}], <|"AllPassed" -> cpProjectionPassed, "LiteralD4Zero" -> cpD4Zero, "MaximumBarGramDegree" -> cpBarDegree, "AllSixElectronOrders" -> cpElectronOrderCoverage,  
     "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Γ33 p-block raw projection complete: degree=", cpBarDegree, " D4zero=", cpD4Zero];

If[!TrueQ[cpProjectionPassed],
    Exit[4]
];
