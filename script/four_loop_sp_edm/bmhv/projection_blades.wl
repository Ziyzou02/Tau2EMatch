(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Reusable physical barred projection; no couplings or scalar denominators.
   The caller supplies the already paired tau/physical-epsilon tensor T_cd,
   which is antisymmetric in its two free barred indices c,d. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`BMHVBladeProjection`", {"FeynCalc`"}];

(* Calculation *)

BarBladeProject::usage = "BarBladeProject[T,rows,coefficient,sector,c,d,rho,p] contracts a selected electron Clifford blade with the physical barred EDM projector. Mass rows have length2; Momentum rows length3 and exactly one physical p in the complete term. T already contains minus epsilon4 times the heavy tensor.";

BarBladeProject::scheme = "BMHV must be selected before projecting a barred physical tensor.";

BarBladeProject::rank = "Expected blade rank `1`, received rows `2`.";

BarBladeProject::pdim = "The physical electron momentum p must be barred; a Momentum[p,D] input is inconsistent.";

Begin["`Private`"];

BarBladeProject[tensor_, rows_List, coefficient_, sector_String, c_, d_, rho_, lightP_] :=
    Module[{barRows, expression, t12, t13, t23, rank},
        If[FCGetDiracGammaScheme[] =!= "BMHV",
            Message[BarBladeProject::scheme];
            Abort[]
        ];
        rank =
            If[sector === "Mass",
                2,
                3
            ];
        If[Length[rows] =!= rank,
            Message[BarBladeProject::rank, rank, rows];
            Abort[]
        ];
        barRows = Take[#, 1]& /@ rows;
        t12 = tensor /. {LorentzIndex[c] -> barRows[[1]], LorentzIndex[d] -> barRows[[2]]};

        If[sector === "Mass",
            expression = (-I / 24) coefficient t12,
            t13 = tensor /. {LorentzIndex[c] -> barRows[[1]], LorentzIndex[d] -> barRows[[3
                ]]};
            t23 = tensor /. {LorentzIndex[c] -> barRows[[2]], LorentzIndex[d] -> barRows[[3
                ]]};
            expression = (-I / 96) coefficient (t12 Pair[barRows[[3]], LorentzIndex[rho]] -
                 t13 Pair[barRows[[2]], LorentzIndex[rho]] + t23 Pair[barRows[[1]], LorentzIndex[rho]]);
            If[!FreeQ[expression, Momentum[lightP, D]],
                Message[BarBladeProject::pdim];
                Abort[]
            ];
            expression = expression /. Momentum[lightP] -> LorentzIndex[rho]
        ];
        Contract[Expand[expression]]
    ];

End[];

EndPackage[];
