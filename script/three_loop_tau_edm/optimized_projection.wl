(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Structured D-dimensional dual-tensor projector.
   Contract the epsilon determinant with the light trace BEFORE multiplying
   the separately cached tau trace. Scalar denominators never enter Contract. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`OptimizedProjection`", {"FeynCalc`", "FourLoop`ThreeLoopEDMAmplitude`"
    }];

(* Calculation *)

OptimizedProjectEDM::usage = "OptimizedProjectEDM[coefficient,sector] evaluates the D-dimensional projector without global trace-product expansion.";

ClearProjectionCache::usage = "ClearProjectionCache[] clears the separately evaluated tau-trace cache.";

Begin["`Private`"];

ClearProjectionCache[] :=
    (
        DownValues[traceCache] = Select[DownValues[traceCache], !FreeQ[First[#], _Pattern]&
            ];
        DownValues[contractedTraceCache] = Select[DownValues[contractedTraceCache], !FreeQ[
            First[#], _Pattern]&];
        Null
    );

traceCache[t_] := traceCache[t] =
    DiracSimplify[t, DiracTraceEvaluate -> True];

(* A monomial in the light tensor contains each remaining Lorentz index once.
   Replace those indices in the tau trace instead of expanding two tensor sums.
   PairContract then evaluates the few closed metric chains and keeps D symbolic. *)

contractedTraceCache[t_, tensor_] := contractedTraceCache[t, tensor] =
    Module[{r = traceCache[t], factors, idx, indices},
        indices = Cases[tensor, _LorentzIndex, Infinity];
        If[!DuplicateFreeQ[indices],
            Return[Contract[r tensor]]
        ];
        factors =
            If[Head[tensor] === Times,
                List @@ tensor,
                {tensor}
            ];
        Do[
            If[MatchQ[factor, Pair[_LorentzIndex, _LorentzIndex | _Momentum]],
                idx = factor[[1]];
                If[FreeQ[r, idx],
                    r = r factor,
                    r = r /. idx -> factor[[2]]
                ],
                r = r factor
            ],
            {factor, factors}
        ];
        r = r /. Pair -> PairContract /. PairContract -> Pair;
        If[!FreeQ[r, _LorentzIndex],
            r = Contract[r]
        ];
        r
    ];

epsPair[x_] :=
    x /. FourLoop`ThreeLoopEDMAmplitude`EpsD[a_, b_, c_, d_] FourLoop`ThreeLoopEDMAmplitude`EpsD[
        e_, f_, g_, h_] :> -Det[Outer[MTD, {a, b, c, d}, {e, f, g, h}]];

OptimizedProjectEDM[coefficient_, sector_String] :=
    Module[{x, alpha = "projq", rho = "projp", c = "projc", d = "projd", basis, norm, traces,
         zz, light, parts, result = 0, i, tensor, scalar, expanded, groups, joined},
        x = FCI[DiracGammaExpand[ExpandScalarProduct[coefficient]]] /. Momentum[FourLoop`ThreeLoopEDMAmplitude`q,
             D] -> LorentzIndex[alpha, D];
        If[sector == "Mass",
            x = x / FourLoop`ThreeLoopEDMAmplitude`m;
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[c, d];
            norm = 8 D (D - 1) (D - 2) (D - 3),
            x = x /. Momentum[FourLoop`ThreeLoopEDMAmplitude`p, D] -> LorentzIndex[rho, D];

            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[c, d] . GAD[rho] + GAD[rho] . FourLoop`ThreeLoopEDMAmplitude`SigmaD[
                c, d];
            norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
        ];
(* Nested heavy traces are scalar coefficients, not electron matrix words.
   Hide them before any electron DotSimplify or DiracTrace operation. *)
        traces = DeleteDuplicates[Cases[x, _DiracTrace, Infinity]];
        zz = Table[Unique["tracePlaceholder"], {Length[traces]}];
        x = x /. Thread[traces -> zz];
        x = DotSimplify[x, Expanding -> True];
        light = -FourLoop`ThreeLoopEDMAmplitude`EpsD[alpha, FourLoop`ThreeLoopEDMAmplitude`mu,
             c, d] DiracTrace[x . basis, DiracTraceEvaluate -> True] / norm;
        Do[
            parts = Coefficient[light, zz[[i]]];
            expanded = Expand[FCI[epsPair[parts]]];
            (* Contract terms separately, retaining all rational scalar factors outside. *)

            parts =
                If[Head[expanded] === Plus,
                    List @@ expanded,
                    {expanded}
                ];
            parts =
                Map[
                    Function[term,
                        tensor =
                            Select[
                                If[Head[term] === Times,
                                    List @@ term,
                                    {term}
                                ],
                                !FreeQ[#, _LorentzIndex]&
                            ];
                        scalar =
                            If[tensor === {},
                                term,
                                term / (Times @@ tensor)
                            ];
                        scalar Contract[Times @@ tensor]
                    ],
                    parts
                ];
            parts = Together[Total[parts]];
            Print["projection block ", i, "/", Length[traces], " light leaves ", LeafCount[
                parts]];
            expanded = Expand[Numerator[parts]];
            expanded =
                If[Head[expanded] === Plus,
                    List @@ expanded,
                    {expanded}
                ];
            groups =
                GroupBy[
                    expanded,
                    Function[term,
                        Times @@
                            Select[
                                If[Head[term] === Times,
                                    List @@ term,
                                    {term}
                                ],
                                !FreeQ[#, _LorentzIndex]&
                            ]
                    ]
                ];
            Print["tensor monomials ", Length[groups]];
            joined =
                Total[
                    KeyValueMap[
                        Function[{ten, terms},
                            Together[Total[terms] / ten] contractedTraceCache[traces[[i]],
                                ten]
                        ],
                        groups
                    ]
                ];
            result += joined / Denominator[parts],
            {i, Length[traces]}
        ];
        Together[ExpandScalarProduct[result]]
    ];

End[];

EndPackage[];
