(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Dimension-aware contraction at the tau/light tensor interface. Each
   light Lorentz name must occur once; other cases use the audited complete
   scalar pair-graph contraction. A zero bar/hat intersection kills only
   the affected scalar tau monomial. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`BMHVNameContract`", {"FeynCalc`", "FourLoop`BMHVPairGraph`"}];

(* Calculation *)

ContractTensorInterface::usage = "ContractTensorInterface[tauTraceScalar,lightMonomial] contracts by Lorentz name with explicit dimension intersections before the final pair-graph contraction.";

Begin["`Private`"];

space[x_] :=
    If[Length[x] === 1,
        4,
        x[[2]]
    ];

meet[dimensions_List] :=
    Which[
        MemberQ[dimensions, 4] && MemberQ[dimensions, D - 4],
            0,
        MemberQ[dimensions, D - 4],
            D - 4,
        MemberQ[dimensions, 4],
            4,
        True,
            D
    ];

component[obj_, dim_] :=
    If[dim === 4,
        Head[obj][First[obj]],
        Head[obj][First[obj], dim]
    ];

projectPair[pair_Pair, name_, lightDim_, partner_] :=
    Module[{slots, source, dim, replaced},
        slots = Select[Range[2], Head[pair[[#]]] === LorentzIndex && First[pair[[#]]] === name&
            ];
        If[slots === {},
            Return[pair]
        ];
        source = pair[[First[slots]]];
        dim = meet[{space[source], lightDim, space[partner]}];
        If[dim === 0,
            Return[0]
        ];
        replaced = ReplacePart[pair, First[slots] -> component[partner, dim]];
        replaced
    ];

ContractTensorInterface[trace_, tensor_] :=
    Module[{names, factors, r = trace, index, partner, name, candidates, choose, lightDim},

        names = First /@ Cases[tensor, _LorentzIndex, Infinity];
        If[!DuplicateFreeQ[names],
            Return[FourLoop`BMHVPairGraph`PairGraphContract[trace tensor]]
        ];
        factors =
            If[Head[tensor] === Times,
                List @@ tensor,
                {tensor}
            ];
        Do[
            If[Head[factor] =!= Pair || Length[factor] =!= 2,
                r = r factor;
                Continue[]
            ];
            candidates = Select[Range[2], Head[factor[[#]]] === LorentzIndex&];
            choose = Select[candidates, !FreeQ[r, LorentzIndex[First[factor[[#]]], ___]]&];

            If[choose === {},
                r = r factor;
                Continue[]
            ];
            index = factor[[First[choose]]];
            partner = factor[[3 - First[choose]]];
            name = First[index];
            lightDim = space[index];
            r = r /. pp_Pair :> projectPair[pp, name, lightDim, partner],
            {factor, factors}
        ];
        FourLoop`BMHVPairGraph`PairGraphContract[r]
    ];

End[];

EndPackage[];
