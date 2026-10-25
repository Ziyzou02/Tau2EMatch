(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Independent performance experiment. Contract one common-denominator light
   numerator per tau trace, instead of calling Contract for every epsilon term.
   The frozen production tau-trace/tensor cache is reused without modification. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`FastLightProjection`", {"FeynCalc`", "FourLoop`ThreeLoopEDMAmplitude`",
     "FourLoop`OptimizedProjection`"}];

(* Calculation *)

FastLightProjectEDM::usage = "FastLightProjectEDM[coefficient,sector] tests collective contraction of the light projector numerator.";

Begin["`Private`"];

FastLightProjectEDM[coefficient_, sector_String] :=
    Module[{x, alpha = "projq", rho = "projp", c = "projc", d = "projd", basis, norm, traces,
         zz, light, parts, r, result = 0, expanded, groups, joined},
        x = FCI[DiracGammaExpand[ExpandScalarProduct[coefficient]]] /. Momentum[FourLoop`ThreeLoopEDMAmplitude`q,
             D] -> LorentzIndex[alpha, D];
        If[sector === "Mass",
            x = x / FourLoop`ThreeLoopEDMAmplitude`m;
            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[c, d];
            norm = 8 D (D - 1) (D - 2) (D - 3),
            x = x /. Momentum[FourLoop`ThreeLoopEDMAmplitude`p, D] -> LorentzIndex[rho, D];

            basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[c, d] . GAD[rho] + GAD[rho] . FourLoop`ThreeLoopEDMAmplitude`SigmaD[
                c, d];
            norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
        ];
        traces = DeleteDuplicates[Cases[x, _DiracTrace, Infinity]];
        zz = Table[Unique["tracePlaceholder"], {Length[traces]}];
        x = DotSimplify[x /. Thread[traces -> zz], Expanding -> True];
        light = -FourLoop`ThreeLoopEDMAmplitude`EpsD[alpha, FourLoop`ThreeLoopEDMAmplitude`mu,
             c, d] DiracTrace[x . basis, DiracTraceEvaluate -> True] / norm;
        Do[
            parts = Coefficient[light, zz[[i]]];
            r = Together[FCI[FourLoop`OptimizedProjection`Private`epsPair[parts]]];
            parts = Together[Contract[Numerator[r], FCI -> True, Factoring -> False] / Denominator[
                r]];
            Print["collective light block ", i, "/", Length[traces], " leaves ", LeafCount[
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
            joined =
                Total[
                    KeyValueMap[
                        Function[{tensor, terms},
                            Together[Total[terms] / tensor] FourLoop`OptimizedProjection`Private`contractedTraceCache[
                                traces[[i]], tensor]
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
