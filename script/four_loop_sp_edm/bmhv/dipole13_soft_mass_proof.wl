(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact exterior-four projector average. This proves compatibility of
   mass-sector scalar projectors for a covariant barred dual dipole source;
   it does not address the extra barred momentum index in the p sector. *)

ClearAll["Global`*"];

Module[{root, out, fr, classes, coeffs, matchings, pairs, internal, cycleClass, pairClasses,
     perms, moment, detAverage, expected, massPhysical, massFormal, checks, data, json},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    fr = Get[FileNameJoin[{out, "fourth_rotation_moments.wl"}]];

    (* Calculation *)

    classes = fr["CycleClasses"];
    coeffs = fr["GeneralRankNProjectorCoefficients"];
    matchings[{}] = {{}};
    matchings[list_List] := Flatten[Table[Prepend[#, {First[list], list[[j]]}]& /@ matchings[
        Delete[Rest[list], j - 1]], {j, 2, Length[list]}], 1];
    pairs = matchings[Range[8]];
    internal = {{1, 2}, {3, 4}, {5, 6}, {7, 8}};
    cycleClass[pair_] := Reverse @ Sort[Length[#] / 2& /@ ConnectedComponents[Graph[Range[8
        ], UndirectedEdge @@@ Join[internal, pair]]]];
    pairClasses = First @ FirstPosition[classes, cycleClass[#]]& /@ pairs;
    perms = Permutations[Range[4]];
    moment[tags_] :=
        Total[
            MapThread[
                Function[{pair, cl},
                    coeffs[[cl]] Times @@ (KroneckerDelta[tags[[#[[1]]]], tags[[#[[2]]]]]&
                        /@ pair)
                ],
                {pairs, pairClasses}
            ]
        ];
    detAverage = Factor[Total[(Signature[#] moment[Flatten[Transpose[{Range[4], #}]]]& /@ perms
        )]];
    expected = n (n - 1) (n - 2) (n - 3) / (D (D - 1) (D - 2) (D - 3));
    massPhysical = (detAverage /. n -> 4) / 192;
    massFormal = 1 / (8 D (D - 1) (D - 2) (D - 3));
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All105FourthRankPairings"
         -> Length[pairs] === 105, "All24ExteriorAntisymmetrizations" -> Length[perms] === 24, "ActualGeneralRankNExteriorTraceRatio"
         -> Together[detAverage - expected] === 0, "PhysicalMassProjectorEqualsFormalDProjectorAfterExactRotation"
         -> Together[massPhysical - massFormal] === 0, "RankFourPhysicalBoundary" -> Together[(detAverage
         /. n -> 4) /. D -> 4] === 1|>;
    data = <|"Scope" -> "Exact fourth exterior power of the barred rank-n projector, derived from105 O(D) moment pairings and24 determinant permutations",
         "ExactExteriorFourAverage" -> detAverage, "PhysicalBarRankFourAverage" -> Factor[detAverage
         /. n -> 4], "PhysicalMassProjectionFactor" -> Factor[massPhysical], "FormalDMassProjectionFactor"
         -> massFormal, "MassSectorCompatibilityDomain" -> "The source has a barred dual sigma vertex; source and mass electron projector are the only barred insertions. All remaining tensor factors, scalar source weights and loop measures are O(D)-covariant. The paired epsilon4 tensors form the exterior-four barred projector, so exact global orientation averaging yields the same mass scalar projector as the formal-D antisymmetric determinant.",
         "MomentumSectorCompatibilityEstablished" -> False, "WholeLocalThreeLoopHVCompatibilityEstablished"
         -> False, "FullOrdinarySoftFiniteConversionComputed" -> False, "Checks" -> checks, "AllPassed"
         -> And @@ Values[checks],   "WolframVersion" -> $Version
        |>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "dipole13_soft_mass_proof.wl"}]];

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
                data
            ];

    Export[FileNameJoin[{out, "dipole13_soft_mass_proof_checks.json"}], json, "RawJSON"];
    Print["Exterior-four mass compatibility checks ", checks];
    If[!data["AllPassed"],
        Exit[2]
    ];
];
