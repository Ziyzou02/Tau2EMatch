(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent audit of metric/momentum attachment to a cached D-dimensional trace.
   Does not alter optimized_projection.wl or its production scalar outputs. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

Module[{root, out, a, b, c, d, k, l, h, r, t, tv, tensors, cases, records = {}, result, fast,
     slow, input, selected, seen = {}, stats = {}, hooks, counts, indices, seconds, eq, defs},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "optimized_projection.wl"}]];
    {a, b, c, d, k, l, h, r} = {"auditA", "auditB", "auditC", "auditD", auditK, auditL, auditH,
         auditR};

    (* Calculation *)

    t = DiracTrace[GAD[a] . GSD[k] . GAD[b] . GSD[l] . GAD[c] . GSD[h] . GAD[d] . GSD[r]];
    tensors = FCI /@ {FVD[k, a] FVD[l, b] FVD[h, c] FVD[r, d], MTD[a, b] MTD[c, d], MTD[a,
        c] MTD[b, d], MTD[a, d] MTD[b, c], MTD[a, b] FVD[k, c] FVD[l, d], MTD[a, "chain1"] MTD["chain1",
         "chain2"] MTD["chain2", b] MTD[c, d], MTD[a, b] MTD[c, d] MTD["cycle1", "cycle2"] MTD["cycle1",
         "cycle2"]};
    tv = DiracSimplify[t, DiracTraceEvaluate -> True];
    Do[
        {seconds, result} =
            AbsoluteTiming[
                fast = FourLoop`OptimizedProjection`Private`contractedTraceCache[t, tensors
                    [[i]]];
                slow = Contract[Expand[tv * tensors[[i]]]];
                eq = Together[ExpandScalarProduct[fast - slow]] === 0;
                <|"Case" -> i, "EqualityPassed" -> eq, "Scalar" -> FreeQ[fast, _LorentzIndex
                    ], "HasRepeatedTensorIndices" -> AnyTrue[Values[Counts[Cases[tensors[[i]], _LorentzIndex, Infinity
                    ]]], # > 1&]|>
            ];
        AppendTo[records, Append[result, "Seconds" -> seconds]],
        {i, Length[tensors]}
    ];

    (* Imports: packages and retained inputs *)

    input = Get[FileNameJoin[{out, "unintegrated_amplitudes.wl"}]];
(* Observe actual light tensor monomials without computing the heavy traces.
   Dynamic localization restores the production routine afterwards. *)
    Do[
        seen = {};
        selected = SelectFirst[input, #["ID"] == id&];
        Block[{FourLoop`OptimizedProjection`Private`contractedTraceCache},
            FourLoop`OptimizedProjection`Private`contractedTraceCache[ht_, ten_] :=
                (
                    AppendTo[seen, {ht, ten}];
                    0
                );
            FourLoop`OptimizedProjection`OptimizedProjectEDM[selected["Hard" <> sector], sector
                ]
        ];
        counts = Counts[Flatten[Cases[#[[2]], _LorentzIndex, Infinity]& /@ seen]];
        AppendTo[
            stats,
            <|
                "ID" -> id,
                "Sector" -> sector,
                "TensorMonomials" -> Length[seen],
                "EveryMonomialHasSingleIndexOccurrences" -> And @@ (AllTrue[Values[Counts[Cases[
                    #[[2]], _LorentzIndex, Infinity]]], # == 1&]& /@ seen),
                "MonomialsWithRepeatedIndices" -> Count[seen, pair_ /;
                AnyTrue[Values[Counts[
                    Cases[pair[[2]], _LorentzIndex, Infinity]]], # > 1&]],
                "EveryTensorIndexAppearsInHeavyTrace" ->
                    AllTrue[
                        seen,
                        Function[pair,
                            AllTrue[
                                DeleteDuplicates[Cases[pair[[2]], _LorentzIndex, Infinity]]
                                    ,
                                Function[idx,
                                    !FreeQ[pair[[1]], idx]
                                ]
                            ]
                        ]
                    ]
            |>
        ],
        {id, {"A-123", "B-123"}},
        {sector, {"Mass", "Momentum"}}
    ];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "tensor_contract_audit.json"}], <|"Version" -> $Version, "FeynCalcVersion"
         -> FeynCalc`$FeynCalcVersion, "SyntheticCases" -> records, "ActualTensorFrequencyChecks" ->
         stats|>, "RawJSON"];
    Print[records];
    Print[stats];
];
