(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Formal rightmost-P trace of the C-even rank-three contact exchange.
   P=i gamma5 is replaced, at its stated contact reading point, by the formal
   rank-four epsilon trace Tr(P Gamma4)=4 epsilon. This is a Larin-type
   continuation, not an automatically equivalent NDR closed-trace rule.
   Output is the primitive UV angular kernel; no finite conversion is claimed. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCClearScalarProducts[];

(* Calculation *)

r3kRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

r3kOut = FileNameJoin[{r3kRoot, "numer_out", "four_loop_sp_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{r3kRoot, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

(* Calculation *)


r3kCombine[terms_List] :=
    KeyValueMap[List, GroupBy[terms, First -> Last, Total]];

r3kLeft[v_String, terms_List] :=
    r3kCombine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) spTag[v, blade
                                [[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

r3kProduct[a_List, b_List] :=
    r3kCombine[
        Flatten[
            Map[
                Function[perm,
                    ({#[[1]], Signature[Ordering[perm]] #[[2]] / Length[Permutations[a]]}&
                        /@ Fold[r3kLeft[#2, #1]&, {{b, 1}}, Reverse[perm]])
                ],
                Permutations[a]
            ],
            1
        ]
    ];

r3kP = FourLoop`ThreeLoopEDMAmplitude`p;

r3kQ = FourLoop`ThreeLoopEDMAmplitude`q;

r3kM = FourLoop`ThreeLoopEDMAmplitude`m;

r3kK1 = FourLoop`ThreeLoopEDMAmplitude`k1;

r3kK2 = FourLoop`ThreeLoopEDMAmplitude`k2;

r3kMu = FourLoop`ThreeLoopEDMAmplitude`mu;

r3kMom = {r3kK1, r3kK2, -r3kK1 - r3kK2};
r3kNu = {"nu1", "nu2", "nu3"};

SPD[r3kK1, r3kK1] = x;
SPD[r3kK2, r3kK2] = y;
SPD[r3kK1, r3kK2] = z;

r3kSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

r3kSlash[0] = 0;
r3kSlash[a_] :=
    GSD[a];

r3kMapIndex["a"] = r3kMu;
r3kMapIndex["b"] = r3kNu[[3]];

r3kMapIndex["c"] = r3kNu[[1]];
r3kMapIndex["d"] = r3kNu[[2]];

r3kMapMomentum["u"] = r3kQ;
r3kMapMomentum["v"] = r3kMom[[3]];

r3kMapMomentum["r"] = r3kMom[[1]];
r3kMapMomentum["s"] = r3kMom[[2]];

r3kIndexTags = {"a", "b", "c", "d"};

r3kMetric[v_, w_] :=
    Which[
        MemberQ[r3kIndexTags, v] && MemberQ[r3kIndexTags, w],
            MTD[r3kMapIndex[v], r3kMapIndex[w]],
        MemberQ[r3kIndexTags, v],
            FVD[r3kMapMomentum[w], r3kMapIndex[v]],
        MemberQ[r3kIndexTags, w],
            FVD[r3kMapMomentum[v], r3kMapIndex[w]],
        True,
            r3kSp[r3kMapMomentum[v], r3kMapMomentum[w]]
    ];

r3kEpsilon[blade_List, serial_Integer] :=
    Module[{indices, factors = 1},
        indices =
            MapIndexed[
                Function[{tag, pos},
                    If[MemberQ[r3kIndexTags, tag],
                        r3kMapIndex[tag],
                        With[{index = "r3uv_" <> ToString[serial] <> "_" <> ToString[First[
                            pos]]},
                            factors *= FVD[r3kMapMomentum[tag], index];
                            index
                        ]
                    ]
                ],
                blade
            ];
        factors FourLoop`ThreeLoopEDMAmplitude`EpsD[Sequence @@ indices]
    ];

w = x + y + 2 z;

r3kSoft = {{{"a", "b", "u"}, 2}, {{"a", "b", "v"}, -spTag["u", "v"] / w}, {{"b", "u", "v"},
     -spTag["a", "v"] / w}, {{"a", "u", "v"}, 2 spTag["b", "v"] / w}};

r3kFull = {{{"c", "d", "r"}, av1}, {{"c", "d", "s"}, av2}, {{"d", "r", "s"}, av3 spTag["c",
     "r"] + av4 spTag["c", "s"]}, {{"c", "r", "s"}, av5 spTag["d", "r"] + av6 spTag["d", "s"]}};

r3kProducts = r3kCombine[Flatten[Table[({#[[1]], soft[[2]] full[[2]] #[[2]]}& /@ Select[r3kProduct[
    soft[[1]], full[[1]]], Length[#[[1]]] === 4&]), {soft, r3kSoft}, {full, r3kFull}], 2]];

r3kHeavy =
    Expand[
        16
            Total[
                MapIndexed[
                    Function[{term, pos},
                        (term[[2]] /. spTag -> r3kMetric) r3kEpsilon[term[[1]], First[pos]]

                    ],
                    r3kProducts
                ]
            ]
    ];

r3kAlpha = "r3ProjQ";
r3kRho = "r3ProjP";
r3kC = "r3ProjC";
r3kD = "r3ProjD";

r3kPair[expression_] :=
    expression /. (FourLoop`ThreeLoopEDMAmplitude`EpsD[a_, b_, c_, d_] * FourLoop`ThreeLoopEDMAmplitude`EpsD[
        e_, f_, g_, h_]) :> -Det[Outer[MTD, {a, b, c, d}, {e, f, g, h}]];

r3kTensor = Expand[-FourLoop`ThreeLoopEDMAmplitude`EpsD[r3kAlpha, r3kMu, r3kC, r3kD] (FCI[r3kHeavy
    ] /. Momentum[r3kQ, D] -> LorentzIndex[r3kAlpha, D])];

r3kTensor = Contract[ExpandScalarProduct[Expand[r3kPair[r3kTensor]]]];

Print["Rank3 paired projector leaves ", LeafCount[r3kTensor], "; D4 zero ", Together[r3kTensor
     /. D -> 4] === 0];

r3kTensorD4Zero = Together[r3kTensor /. D -> 4] === 0;

If[!r3kTensorD4Zero,
    Print["Rank3 tensor fails the prerequisite D4 zero."];
    Exit[2]
];

(* Only the linear D-4 coefficient contributes to the primitive UV residue.
   Extract it before the long electron trace; the derivative of the electron
   trace/norm cannot contribute because the zeroth heavy tensor is zero. *)

r3kTensorSlope = Contract[Expand[Together[r3kTensor / (D - 4)] /. D -> 4]];

Print["Rank3 D4 slope tensor leaves ", LeafCount[r3kTensorSlope]];

r3kElectron[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -r3kMom[[order[[1]]]];
        h2 = -r3kMom[[order[[1]]]] - r3kMom[[order[[2]]]];
        {d1, d2} = r3kSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ r3kNu[[order]];
        w0 = g3 . r3kSlash[h2] . g2 . r3kSlash[h1] . g1;
        <|"Mass" -> r3kM (g3 . g2 . r3kSlash[h1] . g1 + g3 . r3kSlash[h2] . g2 . g1) / (d1
            d2), "Momentum" -> (g3 . r3kSlash[r3kP] . g2 . r3kSlash[h1] . g1 + g3 . r3kSlash[h2] . g2 .
             r3kSlash[r3kP] . g1) / (d1 d2) - 2 w0 (r3kSp[h1, r3kP] / d1 + r3kSp[h2, r3kP] / d2) / (d1
            d2)|>
    ];

r3kProject[light_, sector_] :=
    Module[{word, basis, norm, lightTrace},
        word = FCI[DiracGammaExpand[ExpandScalarProduct[light]]];
        If[sector === "Mass",
            word = word / r3kM;
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[r3kC, r3kD];
            norm = 8 D (D - 1) (D - 2) (D - 3),
            word = word /. Momentum[r3kP, D] -> LorentzIndex[r3kRho, D];
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[r3kC, r3kD] . GAD[r3kRho] + GAD[r3kRho
                ] . FourLoop`ThreeLoopEDMAmplitude`SigmaD[r3kC, r3kD];
            norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
        ];
        lightTrace = DiracSimplify[DiracTrace[ChangeDimension[FCI[word . basis], 4], DiracTraceEvaluate
             -> True]];
        Together[Contract[Expand[r3kTensorSlope lightTrace]]] / (norm /. D -> 4)
    ];

r3kPhotonDen = Times @@ (r3kSp[#, #]& /@ r3kMom);

r3kRecords = {};

Do[
    r3kJet = r3kElectron[order];
    r3kResult =
        Association @
            Table[
                r3kStarted = AbsoluteTime[];
                r3kScalar = Together[r3kProject[r3kJet[sector] / r3kPhotonDen, sector]];
                Print["Rank3 UV electron ", order, " ", sector, " s ", AbsoluteTime[] - r3kStarted
                    ];
                sector -> r3kScalar,
                {sector, {"Mass", "Momentum"}}
            ];
    AppendTo[r3kRecords, <|"ElectronOrder" -> order, "Projected" -> r3kResult|>],
    {order, Permutations[Range[3]]}
];

r3kSlope = Together[Total[Map[(#["Projected"]["Mass"] + 2 #["Projected"]["Momentum"])&, r3kRecords
    ]] / (6 I)];

r3kChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "AllSixElectronOrders"
    -> Length[r3kRecords] === 6, "Rank3ProjectorTensorD4Zero" -> r3kTensorD4Zero, "Rank3D4SlopeFinite"
     -> FreeQ[r3kSlope, Indeterminate | ComplexInfinity | DirectedInfinity], "Rank3D4SlopeNonzero"
     -> r3kSlope =!= 0|>;

r3kResult = <|"Scope" -> "Actual rightmost-P formal epsilon rank3 contact-exchange UV kernel; angular integral and full NDR conversion not evaluated",
     "TracePrescription" -> "Fixed reading point P=i gamma5 at contact; ordinary D Clifford products; Tr(P Gamma4)=4 formal epsilon; paired epsilons contract to -det(g_D). This defines the raw Larin-type continuation and is not asserted to equal open-NDR amplitudes without finite renormalization.",
     "FullRank3Basis" -> HoldForm[av1 Gamma[c, d, r] + av2 Gamma[c, d, s] + (av3 r[c] + av4 s[c
    ]) Gamma[d, r, s] + (av5 r[d] + av6 s[d]) Gamma[c, r, s]], "RecordsAreD4Slopes" -> True, "Records"
     -> r3kRecords, "D4Slope" -> r3kSlope, "RadialUVFactor" -> -1/2, "RadialExplanation" -> "Each massive subloop contributes v^-eps and the two outer loop measures contribute v^-2eps, so the leading rank3 radial divergence is integral_1^infinity dv v^(-1-4eps)=1/(4eps). Its explicit D-4=-2eps factor gives -1/2. The full triangle UV rational term and parameter coefficients must be included in the remaining angular integral.",
     "FullD22ConversionComputed" -> False, "Checks" -> r3kChecks|>;

(* Exports: computed records *)

Put[r3kResult, FileNameJoin[{r3kOut, "rank3_22_uv_kernel.wl"}]];

Export[FileNameJoin[{r3kOut, "rank3_22_uv_kernel_checks.json"}], <|"Scope" -> r3kResult["Scope"
    ], "Checks" -> r3kChecks, "AllPassed" -> And @@ Values[r3kChecks], "WolframVersion" -> $Version|>, "RawJSON"];

Print["Rank3 actual UV kernel checks: ", r3kChecks];

If[!And @@ Values[r3kChecks],
    Exit[2]
];
