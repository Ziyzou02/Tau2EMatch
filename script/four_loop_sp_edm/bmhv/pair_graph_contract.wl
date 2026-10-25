(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Exact metric-chain contraction for terms whose dummy Lorentz names each
   occur twice. Exceptional multiplicities use ordinary FeynCalc Contract.
   Bar and hat projectors are orthogonal, including on D-dimensional ports. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`BMHVPairGraph`", {"FeynCalc`"}];

(* Calculation *)

PairGraphContract::usage = "PairGraphContract[expr] contracts metric chains with unique paired Lorentz names in full/bar/hat space; it falls back to FeynCalc Contract otherwise.";

Begin["`Private`"];

argDimension[arg_] :=
    If[Length[arg] === 1,
        4,
        Last[arg]
    ];

dimensionIntersection[dims_List] :=
    Which[
        MemberQ[dims, 4] && MemberQ[dims, D - 4],
            0,
        MemberQ[dims, 4],
            4,
        MemberQ[dims, D - 4],
            D - 4,
        True,
            D
    ];

setDimension[arg_, dim_] :=
    If[dim === 4,
        Head[arg][First[arg]],
        Head[arg][First[arg], dim]
    ];

indexNameQ[arg_, name_] :=
    Head[arg] === LorentzIndex && First[arg] === name;

pairOther[pair_, name_] :=
    If[indexNameQ[First[pair], name],
        Last[pair],
        First[pair]
    ];

contractTerm[term_] :=
    Module[{factors, pairs = {}, coefficient = 1, names, counts, name, positions, entries,
        endpoints, dims, intersection, newPair},
        factors =
            If[Head[term] === Times,
                List @@ term,
                {term}
            ];
        Do[
            Which[
                Head[factor] === Pair,
                    AppendTo[pairs, factor],
                Head[factor] === Power && Head[First[factor]] === Pair && IntegerQ[Last[factor
                    ]] && Last[factor] > 0,
                    pairs = Join[pairs, ConstantArray[First[factor], Last[factor]]],
                True,
                    coefficient *= factor
            ],
            {factor, factors}
        ];
        names = First /@ Cases[pairs, _LorentzIndex, Infinity];
        counts = Counts[names];
        If[!And @@ (# === 2& /@ Values[counts]),
            Return[Contract[term]]
        ];
        While[
            Length[names] > 0,
            name = First[names];
            positions = Flatten[Position[pairs, pair_Pair /;
            !FreeQ[pair, li_LorentzIndex /;
                 First[li] === name], {1}]];
            entries = pairs[[positions]];
            dims = argDimension /@ Flatten[List @@ #& /@ entries, 1];
            intersection = dimensionIntersection[dims];
            If[intersection === 0,
                Return[0]
            ];
            If[Length[positions] === 1,
                coefficient *= intersection;
                pairs = Delete[pairs, List /@ positions],
                endpoints = pairOther[#, name]& /@ entries;
                newPair = Pair @@ (setDimension[#, intersection]& /@ endpoints);
                pairs = Append[Delete[pairs, List /@ positions], newPair]
            ];
            names = First /@ Cases[pairs, _LorentzIndex, Infinity]
        ];
        coefficient Times @@ pairs
    ];

PairGraphContract[expr_] :=
    Module[{expanded = Expand[expr]},
        Total[
            contractTerm /@
                If[Head[expanded] === Plus,
                    List @@ expanded,
                    {expanded}
                ]
        ]
    ];

End[];

EndPackage[];
