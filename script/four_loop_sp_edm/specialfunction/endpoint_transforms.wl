(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Exact changes of integration variables; no amplitude or matching is recomputed. *)

ClearAll["Global`*"];

root = Nest[DirectoryName, $InputFileName, 4];

out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "specialfunction", "endpoint13"}
    ];

If[!DirectoryQ[out],
    CreateDirectory[out, CreateIntermediateDirectories -> True]
];

p2 = 10 v^3 - 15 v^4 + 6 v^5;

p3 = 35 v^4 - 84 v^5 + 70 v^6 - 20 v^7;

pde = (1 + Tanh[Pi Sinh[t] / 2]) / 2;

checks = <|"Korobov2Jacobian" -> TrueQ[Expand[D[p2, v] - 30 v^2 (1 - v) ^ 2] === 0], "Korobov3Jacobian"
     -> TrueQ[Expand[D[p3, v] - 140 v^3 (1 - v) ^ 3] === 0], "KorobovEndpoints" -> TrueQ[({p2,
    p3} /. v -> 0) === {0, 0}] && TrueQ[({p2, p3} /. v -> 1) === {1, 1}], "KorobovReflection" ->
     TrueQ[Expand[({p2, p3} /. v -> 1 - v) + {p2, p3} - {1, 1}] === {0, 0}], "KorobovPositiveJacobian"
     -> TrueQ[FullSimplify[D[p2, v] > 0 && D[p3, v] > 0, 0 < v < 1]], "DoubleExponentialJacobian"
     -> TrueQ[FullSimplify[D[pde, t] == Pi Cosh[t] / (4 Cosh[Pi Sinh[t] / 2] ^ 2), Element[t, Reals
    ]]], "DoubleExponentialReflection" -> TrueQ[FullSimplify[(pde /. t -> -t) + pde == 1, Element[
    t, Reals]]], "DoubleExponentialEndpoints" -> TrueQ[Limit[pde, t -> -Infinity] === 0 && Limit[
    pde, t -> Infinity] === 1]|>;

record = <|"AllPassed" -> And @@ Values[checks], "Checks" -> checks, "WolframVersion" -> $Version,
     "PhysicalKernelUnchanged"
     -> True, "HistoricalAcceptedValueReplaced" -> False|>;

(* Exports: computed records *)

Export[FileNameJoin[{out, "transformation_checks.json"}], record, "RawJSON"];

Print[record];
If[!TrueQ[record["AllPassed"]],
    Exit[1]
];
