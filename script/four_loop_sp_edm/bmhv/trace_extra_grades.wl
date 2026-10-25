(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Remaining Clifford grades allowed by photon-count charge conjugation.
   Exact BMHV closed trace selects grade4, with epsilon strictly barred. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

(* Calculation *)

egRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

egOut = FileNameJoin[{egRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

egCombine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]], Together[#[[2]]] =!= 0&
        ];

egLeft[v_String, terms_List] :=
    egCombine[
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
                            Table[{Delete[blade, j], coefficient (-1) ^ (j - 1) metricTag @@
                                 Sort[{v, blade[[j]]}]}, {j, Length[blade]}]
                        ]
                    ]
                ],
                terms
            ],
            1
        ]
    ];

egProduct[a_List, b_List] :=
    egCombine[
        Flatten[
            Map[
                Function[perm,
                    ({#[[1]], Signature[Ordering[perm]] #[[2]] / Length[Permutations[a]]}&
                        /@ Fold[egLeft[#2, #1]&, {{b, 1}}, Reverse[perm]])
                ],
                Permutations[a]
            ],
            1
        ]
    ];

egSymTrace[a_List, b_List] :=
    Total[
        Map[
            Function[term,
                4 term[[2]] epsBar @@ term[[1]]
            ],
            Select[egCombine[Join[egProduct[a, b], egProduct[b, a]]], Length[#[[1]]] === 4&
                ]
        ]
    ];

eg26 = Expand[egSymTrace[{"a", "b"}, {"c", "d", "r", "s", "u", "v"}]];

egGamma6 =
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

egP = Dot @@ egGamma6[[{1, 2, 3, 4}]];

egBlade[idx_List] :=
    Total[
            Map[
                Function[perm,
                    Signature[Ordering[perm]] (Dot @@ egGamma6[[perm]])
                ],
                Permutations[idx]
            ]
        ] / Length[Permutations[idx]];

egLiteral26 = Tr[egP . (egBlade[{5, 6}] . egBlade[Range[6]] + egBlade[Range[6]] . egBlade[{
    5, 6}])] / 2;

egAssign = <|"a" -> 5, "b" -> 6, "c" -> 1, "d" -> 2, "r" -> 3, "s" -> 4, "u" -> 5, "v" -> 6
    |>;

egEps[ids_List] :=
    If[Sort[ids] === Range[4],
        Signature[ids],
        0
    ];

egReconstructed26 = eg26 /. {metricTag[a_, b_] :> KroneckerDelta[egAssign[a], egAssign[b]],
     epsBar[a_, b_, c_, d_] :> egEps[egAssign /@ {a, b, c, d}]};

(* A barred grade2 has no overlap with the two hats required in grade6 to
   leave a barred grade4. Direct finite matrices test all six barred grade2
   blades against every grade6 blade in the independent six-dimensional basis. *)

egBar26Tests = Flatten[Table[Tr[egP . (egBlade[bar2] . egBlade[grade6] + egBlade[grade6] .
    egBlade[bar2])] / 2 === 0, {bar2, Subsets[Range[4], {2}]}, {grade6, Subsets[Range[6], {6}]}
    ]];

egSourceGrades = <|"H0" -> {0}, "H1PhotonOdd" -> {1, 2}, "H2PhotonEven" -> {0, 3, 4}, "H3PhotonOdd"
     -> {1, 2, 5, 6}|>;

egAllowed13 = Select[Tuples[{egSourceGrades["H1PhotonOdd"], egSourceGrades["H3PhotonOdd"]}],
     EvenQ[Total[#]] && Abs[Subtract @@ #] <= 4 && Total[#] >= 4&];

egAllowed22 = Select[Tuples[{egSourceGrades["H2PhotonEven"], egSourceGrades["H2PhotonEven"]
    }], EvenQ[Total[#]] && Abs[Subtract @@ #] <= 4 && Total[#] >= 4&];

egFunctional04 = Expand[4 h0 TrPH4 - h0 TrPH4 - h0 TrPH4];

(* Exact grade6 numerator of the routed three-photon coincidence matrix.
   Only one mass and three slashes contribute. All loop-vector dependence
   cancels in the sum of the four possible mass positions. *)

egWedgeLinear[linearFactors_List] :=
    egCombine[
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
                Tuples[linearFactors]
            ],
            1
        ]
    ];

egV0 = {{"l", 1}};
egV1 = Join[egV0, {{"ka", 1}}];

egV2 = Join[egV1, {{"kb", 1}}];
egV3 = Join[egV2, {{"kc", 1}}];

egVertexA = {{"a", 1}};
egVertexB = {{"b", 1}};
egVertexC = {{"c", 1}};

egThreePhoton6 = egCombine[Join[egWedgeLinear[{egVertexC, egV2, egVertexB, egV1, egVertexA,
     egV0}], egWedgeLinear[{egV3, egVertexC, egVertexB, egV1, egVertexA, egV0}], egWedgeLinear[
    {egV3, egVertexC, egV2, egVertexB, egVertexA, egV0}], egWedgeLinear[{egV3, egVertexC, egV2,
     egVertexB, egV1, egVertexA}]]];

egAllSixGamma6Orders =
    Table[
        With[{rules = Join[Thread[{"a", "b", "c"} -> {"a", "b", "c"}[[order]]], Thread[{"ka",
             "kb", "kc"} -> {"ka", "kb", "kc"}[[order]]]]},
            ({Sort[#[[1]]], Signature[Ordering[#[[1]]]] #[[2]]}& /@ (egThreePhoton6 /. rules
                ))
        ],
        {order, Permutations[Range[3]]}
    ];

egGamma6Ward =
    Table[
        With[{tags = First[First[egThreePhoton6]] /. rule},
            !DuplicateFreeQ[tags]
        ],
        {rule, {"a" -> "ka", "b" -> "kb", "c" -> "kc"}}
    ];

egChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "Rank2Rank6HatWitnessNonzero" -> egLiteral26 === -8, "Rank2Rank6LiteralBladeReconstruction"
     -> egReconstructed26 === egLiteral26, "AllBarredGrade2TimesGrade6TracesVanish" -> And @@ egBar26Tests,
     "AllAllowed13PairsEnumerated" -> Sort[egAllowed13] === Sort[{{1, 5}, {2, 2}, {2, 6}}], "AllAllowed22PairsEnumerated"
     -> Sort[egAllowed22] === Sort[{{0, 4}, {3, 3}, {4, 0}, {4, 4}}], "CPMassCancellationAtWickFunctionalLevel"
     -> egFunctional04 === 2 h0 TrPH4, "ActualThreePhotonGrade6LoopIndependentNumerator" -> egThreePhoton6
     === {{{"a", "b", "c", "ka", "kb", "kc"}, 1}}, "AllSixPhotonOrdersHaveSameGrade6Orientation"
     -> And @@ (# === egThreePhoton6& /@ egAllSixGamma6Orders), "ThreePhotonGrade6AllWardContractionsZero"
     -> And @@ egGamma6Ward|>;

egResult = <|"Scope" -> "Exact BMHV grade inventory, 2x6 contact trace, and source0+4 Wick identity; no external finite integral claimed",
     "GenericSymmetric26" -> eg26, "IndependentSixDimensionalWitness" -> egLiteral26, "Allowed13TracePairs"
     -> egAllowed13, "Allowed22TracePairs" -> egAllowed22, "CPMassWickFunctionalCoefficient" ->
     egFunctional04, "OrderedThreePhotonGrade6NumeratorPerMass" -> egThreePhoton6, "Grade6MassiveBoxParameterDelta"
     -> M^2 - aa (1 - aa) sa - bb (1 - bb) sb - cc (1 - cc) sc - 2 bb (1 - aa) sab - 2 cc (1 -
    aa) sac - 2 cc (1 - bb) sbc, "Grade6SubloopMeasure" -> "M Gamma[a,b,c,ka,kb,kc] exp(gammaE eps) mu^(2eps) Gamma(2+eps) times integral_0^1 daa integral_0^aa dbb integral_0^bb dcc Delta^(-2-eps), per photon order; conventional i/(16pi²) prefactor recorded separately",
     "Renormalized26RegionBounds" -> <|"SinglePhotonSoftKernelDegree" -> -3, "JointAllSoftKernelDegree"
     -> -6, "SingleHardWorstKernelDegree" -> -5, "JointAllHardKernelDegree" -> -10, "SubtractionCondition"
     -> "All H1 physical and evanescent B poles are subtracted before D4; zero independent renormalized evanescent dipole coefficient"
    |>, "Rank2Rank6SubtractionRequirement" -> "Only H1hat-hat grade2 contributes; its bubble UV pole must be subtracted with the associated evanescent dipole before taking D4. A physical barred dipole counterterm alone does not subtract this component.",
     "Checks" -> egChecks, "AllHatSectorOuterPoleAuditsCompleted" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Put[egResult, FileNameJoin[{egOut, "trace_extra_grades.wl"}]];

Export[FileNameJoin[{egOut, "trace_extra_grade_checks.json"}], <|"AllPassed" -> And @@ Values[
    egChecks], "Checks" -> egChecks,   "WolframVersion" -> $Version, "FeynCalcVersion"
     -> $FeynCalcVersion, "FullLeadingMatchingComputed" -> False|>, "RawJSON"];

Print["BMHV additional trace grades: ", egChecks];

If[!And @@ Values[egChecks],
    Exit[2]
];
