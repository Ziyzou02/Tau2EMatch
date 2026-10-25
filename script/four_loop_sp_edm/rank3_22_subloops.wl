(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Grade-three part of the full two-photon coincident tau propagator.
   No gamma5 trace or archived matching coefficient is used. The rotational
   average is kept in D through its logarithmic subloop pole. *)

ClearAll["Global`*"];

r3Root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

r3Out = FileNameJoin[{r3Root, "numer_out", "four_loop_sp_edm"}];


r3Metric[v_String, w_String] :=
    metricTag @@ Sort[{v, w}];

r3Combine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]], Together[#[[2]]] =!= 0&
        ];

r3Left[v_String, terms_List] :=
    r3Combine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) r3Metric[v,
                                 blade[[j]]]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

r3Word[linearFactors_List] :=
    Fold[
        Function[{terms, linear},
            r3Combine[
                Flatten[
                    Map[
                        Function[v,
                            {#[[1]], v[[2]] #[[2]]}& /@ r3Left[v[[1]], terms]
                        ],
                        linear
                    ],
                    1
                ]
            ]
        ],
        {{{}, 1}},
        Reverse[linearFactors]
    ];

r3Wedge[tags_List] :=
    If[DuplicateFreeQ[tags],
        {{Sort[tags], Signature[Ordering[tags]]}},
        {}
    ];

r3V1 = {{"r", 1}, {"ka", 1 - y - z}, {"kb", 1 - z}};

r3V2 = {{"r", 1}, {"ka", 1 - y - z}, {"kb", -z}};

r3V0 = {{"r", 1}, {"ka", -y - z}, {"kb", -z}};

r3A = r3Combine[Join[r3Word[{r3V1, {{"b", 1}}, r3V2, {{"a", 1}}, r3V0}], ({#[[1]], M^2 #[[2
    ]]}& /@ Join[r3Word[{r3V1, {{"b", 1}}, {{"a", 1}}}], r3Word[{{{"b", 1}}, r3V2, {{"a", 1}}}],
     r3Word[{{{"b", 1}}, {{"a", 1}}, r3V0}]])]];

r3A = Select[r3A, Length[#[[1]]] === 3&];

r3RotTerm[term_] :=
    Module[{blade = term[[1]], coefficient = Expand[term[[2]]], pos},
        If[!MemberQ[blade, "r"],
            Return[{{blade, coefficient /. {metricTag["r", "r"] -> rr2, metricTag["ka", "r"
                ] -> 0, metricTag["kb", "r"] -> 0, metricTag["a", "r"] -> 0, metricTag["b", "r"] -> 0}}}]
        ];
        pos = First @ FirstPosition[blade, "r"];
        Flatten[Table[({#[[1]], #[[2]] rr2 Coefficient[coefficient, r3Metric["r", v]] / D}&
             /@ r3Wedge[ReplacePart[blade, pos -> v]]), {v, {"ka", "kb", "a", "b"}}], 1]
    ];

r3RotA = r3Combine[Flatten[r3RotTerm /@ r3A, 1]];

r3Swap = {"ka" -> "kb", "kb" -> "ka", "a" -> "b", "b" -> "a"};

r3CanonicalTerm[term_] :=
    {Sort[term[[1]]], Signature[Ordering[term[[1]]]] term[[2]]};

r3RotB = r3Combine[r3CanonicalTerm /@ (r3RotA /. r3Swap)];

r3BRules = {metricTag["ka", "ka"] -> sa, metricTag["kb", "kb"] -> sb, metricTag["ka", "kb"]
     -> kab, metricTag["kb", "ka"] -> kab};

r3RotA = ({#[[1]], Together[#[[2]] /. r3BRules]}& /@ r3RotA);

r3RotB = ({#[[1]], Together[#[[2]] /. r3BRules]}& /@ r3RotB);

r3DeltaA = M^2 - (1 - y - z) y sa - y z sb - (1 - y - z) z (sa + sb + 2 kab);

r3DeltaB = r3DeltaA /. {sa -> sb, sb -> sa};

r3B = r3Combine[Join[({#[[1]], Coefficient[#[[2]], rr2]}& /@ r3RotA), ({#[[1]], Coefficient[
    #[[2]], rr2]}& /@ r3RotB)]];

r3UV = ({#[[1]], Together[Integrate[#[[2]], {y, 0, 1}, {z, 0, 1 - y}]]}& /@ r3B);

r3FiniteRational = ({#[[1]], Together[Limit[2 (#[[2]] /. D -> 4 - 2 eps) (1 - eps / 2) Gamma[
    eps], eps -> 0]]}& /@ r3UV);

r3ParameterA =
    Map[
        Function[term,
            With[{bb = Coefficient[term[[2]], rr2], rr = term[[2]] /. rr2 -> 0},
                {term[[1]], (4 Pi muR^2) ^ eps (2 Gamma[eps] (1 - eps / 2) bb r3DeltaA ^ -eps
                     - Gamma[1 + eps] rr r3DeltaA ^ (-1 - eps))}
            ]
        ],
        r3RotA
    ];

r3ParameterB =
    Map[
        Function[term,
            With[{bb = Coefficient[term[[2]], rr2], rr = term[[2]] /. rr2 -> 0},
                {term[[1]], (4 Pi muR^2) ^ eps (2 Gamma[eps] (1 - eps / 2) bb r3DeltaB ^ -eps
                     - Gamma[1 + eps] rr r3DeltaB ^ (-1 - eps))}
            ]
        ],
        r3RotB
    ];

(* Leading all-hard soft-measurement-photon matrix: M=0, ka=eta q,
   kb=k with k^2=-1. The common Feynman parameter integral is calculated
   analytically; no numerical quadrature replaces the subloop derivation. *)

r3FiniteIntegrands[rot_, delta_] :=
    Map[
        Function[term,
            With[{bb = Coefficient[term[[2]], rr2] /. D -> 4, rr = term[[2]] /. {rr2 -> 0,
                D -> 4}},
                {term[[1]], -2 bb Log[delta] - rr / delta}
            ]
        ],
        rot
    ];

r3SoftRules = {M -> 0, sa -> 0, sb -> -1, kab -> eta tq, metricTag["a", "ka"] -> eta qa, metricTag[
    "b", "ka"] -> eta qb, metricTag["a", "kb"] -> kaIndex, metricTag["b", "kb"] -> kbIndex};

r3SoftDerivative[term_] :=
    {
        term[[1]],
        Together[
            D[
                    (term[[2]] /. r3SoftRules)
                        If[MemberQ[term[[1]], "ka"],
                            eta,
                            1
                        ],
                    eta
                ] /. eta -> 0
        ]
    };

r3SoftA = r3SoftDerivative /@ r3FiniteIntegrands[r3RotA, r3DeltaA];

r3SoftB = ({#[[1]], Together[#[[2]] /. z -> 1 - y - z]}& /@ (r3SoftDerivative /@ r3FiniteIntegrands[
    r3RotB, r3DeltaB]));

r3SoftCombined = r3Combine[Join[r3SoftA, r3SoftB]];

r3SoftIntegrated =
    Map[
        Function[term,
            {term[[1]], FullSimplify[Integrate[FullSimplify[Integrate[term[[2]], {y, 0, 1 -
                 z}, Assumptions -> 0 < z < 1, GenerateConditions -> False]], {z, 0, 1}, GenerateConditions
                 -> False]]}
        ],
        r3SoftCombined
    ];

r3SoftRational =
    (
        {
                #[[1]],
                If[MemberQ[#[[1]], "ka"],
                    #[[2]],
                    0
                ]
            }& /@ r3FiniteRational
    );

r3SoftIntegrated = r3Combine[Join[r3SoftIntegrated, r3SoftRational]];

r3SoftWard[replacement_, coefficientRules_] :=
    r3Combine[
        Flatten[
            Map[
                Function[term,
                    ({#[[1]], #[[2]] (term[[2]] /. coefficientRules)}& /@ r3Wedge[term[[1]]
                         /. replacement])
                ],
                r3SoftIntegrated
            ],
            1
        ]
    ];

r3SoftWardQ = r3SoftWard["a" -> "ka", kaIndex -> tq];

r3SoftWardK = r3SoftWard["b" -> "kb", kbIndex -> -1];

r3FullMassless = r3Combine[Join[r3FiniteIntegrands[r3RotA, r3DeltaA] /. M -> 0, ({#[[1]], Together[
    #[[2]] /. z -> 1 - y - z]}& /@ (r3FiniteIntegrands[r3RotB, r3DeltaB] /. M -> 0))]];

r3BladeCoefficient[blade_] :=
    Last @ SelectFirst[r3FullMassless, #[[1]] === blade&];

r3FullAVIntegrands = {r3BladeCoefficient[{"a", "b", "ka"}], r3BladeCoefficient[{"a", "b", "kb"
    }], Coefficient[r3BladeCoefficient[{"b", "ka", "kb"}], metricTag["a", "ka"]], Coefficient[r3BladeCoefficient[
    {"b", "ka", "kb"}], metricTag["a", "kb"]], Coefficient[r3BladeCoefficient[{"a", "ka", "kb"}
    ], metricTag["b", "ka"]], Coefficient[r3BladeCoefficient[{"a", "ka", "kb"}], metricTag["b",
     "kb"]]};

alpha = 1 - y - z;

r3MasslessDelta = Expand[r3DeltaA /. M -> 0];

r3ExpectedAV = {4 alpha (1 - alpha), 4 alpha z, -4 alpha z, -4 z (1 - z)} / r3MasslessDelta;

r3AVWeightCheck = And @@ (Together[#] === 0& /@ (Drop[r3FullAVIntegrands, 2] - r3ExpectedAV
    ));

r3AsymmetricHardDifference = FullSimplify[Integrate[4 alpha y / (KK^2 y (1 - y)), {y, 0, 1},
     {z, 0, 1 - y}, Assumptions -> KK > 0, GenerateConditions -> False]];

(* Parameter-space Ward proofs include the finite rational term. *)

r3LogRules = Log[arg_] /;
Together[arg - r3MasslessDelta] === 0 :> logTag;

r3WardAParameter = Together[(r3FullAVIntegrands[[2]] - sa r3FullAVIntegrands[[3]] - kab r3FullAVIntegrands
    [[4]]) /. r3LogRules];

r3WardBParameter = Together[(r3FullAVIntegrands[[1]] - kab r3FullAVIntegrands[[5]] - sb r3FullAVIntegrands
    [[6]]) /. r3LogRules];

r3FieldA = {2 y z, -2 z (1 - z)};

r3FieldB = {-2 alpha y, -2 alpha z};

r3WardPrimitiveCheck = Together[Coefficient[r3WardAParameter, logTag] - D[r3FieldA[[1]], y]
     - D[r3FieldA[[2]], z]] === 0 && Together[Coefficient[r3WardBParameter, logTag] - D[r3FieldB
    [[1]], y] - D[r3FieldB[[2]], z]] === 0;

r3WardRemainder[expression_, field_] :=
    Together[(expression /. logTag -> 0) - (field[[1]] D[r3MasslessDelta, y] + field[[2]] D[
        r3MasslessDelta, z]) / r3MasslessDelta];

r3WardRemainderA = r3WardRemainder[r3WardAParameter, r3FieldA];

r3WardRemainderB = r3WardRemainder[r3WardBParameter, r3FieldB];

r3WardIntegratedA = Together[Integrate[r3WardRemainderA, {y, 0, 1}, {z, 0, 1 - y}] - 2/3];

r3WardIntegratedB = Together[Integrate[r3WardRemainderB, {y, 0, 1}, {z, 0, 1 - y}] + 2/3];

r3Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "AllRotatedBladesGradeThree"
     -> And @@ (Length[#[[1]]] === 3& /@ Join[r3RotA, r3RotB]), "NoRotatedLoopBlade" -> FreeQ[Join[
    r3RotA, r3RotB], "r"], "NoRank3UVResidueAtD4" -> And @@ (Together[#[[2]] /. D -> 4] === 0&
    /@ r3UV), "MasslessSoftMeasurementPhotonWard" -> r3SoftWardQ === {}, "MasslessSoftOtherPhotonWard"
     -> r3SoftWardK === {}, "MasslessFullAV3ToAV6ParameterWeights" -> r3AVWeightCheck, "MasslessBackToBackAV3MinusAV4"
     -> Together[r3AsymmetricHardDifference - 1 / KK^2] === 0, "MasslessFullWardParameterPrimitives"
     -> r3WardPrimitiveCheck, "MasslessFullWardIncludesRationalContribution" -> r3WardIntegratedA
     === 0 && r3WardIntegratedB === 0|>;

r3Result = <|"Scope" -> "Actual grade-three massive two-photon subloop parameter numerator and D-dependent rational term; closed gamma5 contact and outer UV residue remain to be evaluated",
     "RotationalAverageNumerators" -> {r3RotA, r3RotB}, "ParameterDeltas" -> {r3DeltaA, r3DeltaB
    }, "ParameterIntegrandsD" -> {r3ParameterA, r3ParameterB}, "UVQuadraticAverageIntegrated" ->
     r3UV, "FiniteRationalContribution" -> r3FiniteRational, "MasslessSoftK2MinusOneParameterIntegrands"
     -> r3SoftCombined, "MasslessSoftK2MinusOneMatrix" -> r3SoftIntegrated, "MasslessFullFourDimensionalParameterIntegrands"
     -> r3FullMassless, "MasslessFullAV1ToAV6Integrands" -> r3FullAVIntegrands, "MasslessFullAV1ToAV6RationalTerms"
     -> {2/3, -2/3, 0, 0, 0, 0}, "MasslessFullAV3ToAV6SimpleWeights" -> r3ExpectedAV, "BackToBackHardH3"
     -> HoldForm[H3[ka == K, kb == -K] == 2 Gamma[a, b, K]], "MasslessFullWardPrimitiveVectorFields"
     -> {r3FieldA, r3FieldB}, "MasslessFullWardPrimitiveRemainders" -> {r3WardRemainderA, r3WardRemainderB
    }, "Checks" -> r3Checks|>;

(* Exports: computed records *)

Put[r3Result, FileNameJoin[{r3Out, "rank3_22_subloops.wl"}]];

Export[FileNameJoin[{r3Out, "rank3_22_subloop_checks.json"}], <|"Scope" -> r3Result["Scope"
    ], "Checks" -> r3Checks, "AllPassed" -> And @@ Values[r3Checks], "WolframVersion" -> $Version|>, "RawJSON"];

Print["Rank3 subloop UV integrated: ", r3UV];

Print["Rank3 subloop finite rational: ", r3FiniteRational];

Print["Rank3 massless soft matrix at k^2=-1: ", r3SoftIntegrated];

Print["Rank3 subloop checks: ", r3Checks];

If[!And @@ Values[r3Checks],
    Exit[2]
];
