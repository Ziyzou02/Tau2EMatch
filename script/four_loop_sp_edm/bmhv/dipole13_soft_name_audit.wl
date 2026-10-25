(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, dims, objects, cases, actual, expected, tests, sumTrace, sumTest,
    metricTest, checks, data, json},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "four_loop_sp_edm", "bmhv", "pair_graph_contract.wl"}
        ]];
    Get[FileNameJoin[{root, "script", "four_loop_sp_edm", "bmhv", "dipole13_soft_name_contract.wl"
        }]];

    (* Calculation *)

    dims = {4, D, D - 4};
    objects[index_, dim_] :=
        If[dim === 4,
            LorentzIndex[index],
            LorentzIndex[index, dim]
        ];
    cases = Tuples[dims, 4];
    tests =
        Table[
            With[{tr = Pair[objects["a", ds[[1]]], Momentum[l, D]] Pair[objects["b", ds[[2]]
                ], Momentum[k, D]], light = Pair[objects["a", ds[[3]]], objects["b", ds[[4]]]]},
                Together[FourLoop`BMHVNameContract`ContractTensorInterface[tr, light] - Contract[
                    Expand[tr light], FCI -> True, Factoring -> False]] === 0
            ],
            {ds, cases}
        ];
    sumTrace = Pair[LorentzIndex["a"], Momentum[l]] Pair[LorentzIndex["b", D], Momentum[k,
        D]] + Pair[LorentzIndex["a", D - 4], Momentum[l, D - 4]] Pair[LorentzIndex["b", D], Momentum[
        k, D]];
    sumTest = Together[FourLoop`BMHVNameContract`ContractTensorInterface[sumTrace, Pair[LorentzIndex[
        "a"], LorentzIndex["b"]]] - Pair[Momentum[l], Momentum[k]]] === 0;
    metricTest = FourLoop`BMHVNameContract`ContractTensorInterface[Pair[LorentzIndex["a", D
        ], LorentzIndex["b", D]], Pair[LorentzIndex["a"], LorentzIndex["b"]]] === 4;
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All81DimensionalInterfacesMatchCompleteFC"
         -> And @@ tests, "BarHatZeroKillsOnlyAffectedTauMonomial" -> sumTest, "ClosedBarMetricTraceFour"
         -> metricTest|>;
    data = <|"Scope" -> "Dimension-aware tau/light interface substitution compared with complete FC for81 independent space choices and mixed-sum zero/closed-trace tests",
         "Checks" -> checks, "AllPassed" -> And @@ Values[checks],   "WolframVersion"
         -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "dipole13_soft_name_audit.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "dipole13_soft_name_checks.json"}], data, "RawJSON"];
    Print["Name-aware interface checks ", checks];
    If[!data["AllPassed"],
        Print["Failed space tuples ", Pick[cases, tests, False]];
        Exit[2]
    ];
];
