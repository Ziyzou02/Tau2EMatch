(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];
FCClearScalarProducts[];

(* Calculation *)

pgRoot = Nest[DirectoryName, $InputFileName, 4];

pgOut = FileNameJoin[{pgRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

pgSource = FileNameJoin[{pgRoot, "script", "four_loop_sp_edm", "bmhv", "pair_graph_contract.wl"
    }];

    (* Imports: packages and retained inputs *)

    Get[pgSource];

pgN[a_, dim_] :=

    (* Calculation *)

    If[dim === 4,
        LorentzIndex[a],
        LorentzIndex[a, dim]
    ];

pgP[a_, dim_] :=
    If[dim === 4,
        Momentum[a],
        Momentum[a, dim]
    ];

pgTests = Flatten[Table[Pair[pgP[k1, d1], pgN["a", d1]] Pair[pgN["a", d2], pgN["b", d2]] Pair[
    pgN["b", d3], pgP[k2, d3]], {d1, {D, 4, D - 4}}, {d2, {D, 4, D - 4}}, {d3, {D, 4, D - 4}}]];

pgTests = Join[pgTests, Table[Pair[pgN["a", dim], pgN["b", dim]] ^ 2, {dim, {D, 4, D - 4}}],
     {Pair[pgN["a", D], pgP[k1, D]], Pair[pgN["a", D], pgN["a", D]], Pair[pgN["a", D], pgN["b",
     D]] Pair[pgN["b", D - 4], pgN["c", D - 4]] Pair[pgN["c", 4], pgN["a", 4]]}];

pgMatches = Table[Together[Contract[Expand[FourLoop`BMHVPairGraph`PairGraphContract[expr] -
     Contract[expr]]]] === 0, {expr, pgTests}];

pgChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "FullBarHatChainsIndependentFeynCalcMatches"
     -> And @@ pgMatches, "All33DimensionAndFallbackCasesTested" -> Length[pgTests] === 33|>;

(* Exports: computed records *)

Export[FileNameJoin[{pgOut, "trace_pair_graph_checks.json"}], <|"AllPassed" -> And @@ Values[
    pgChecks], "Checks" -> pgChecks, "CaseMatches" -> pgMatches |>, "RawJSON"];

Print["Pair graph independent checks ", Count[pgMatches, True], "/", Length[pgMatches]];

If[!And @@ Values[pgChecks],
    Exit[3]
];
