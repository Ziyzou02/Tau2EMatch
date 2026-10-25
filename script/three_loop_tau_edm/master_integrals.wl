(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Independent all-epsilon master evaluation.
   Euclidean normalization: one loop = integral d^D k / Pi^(D/2).
   No EDM coefficient or literature result is used to derive these values. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`ThreeLoopEDMMasters`"];

(* Calculation *)

TadpoleExact::usage = "TadpoleExact[x,eps] is the one-mass tadpole with d^D k/Pi^(D/2).";

TadpoleProductExact::usage = "TadpoleProductExact[x,eps] is the product of three independent massive tadpoles.";

BasketballExact::usage = "BasketballExact[x,eps] is the two-massless/two-equal-mass basketball with the same Euclidean normalization.";

MinkowskiMaster::usage = "MinkowskiMaster[name,x,eps,muR] converts a named master to plain Minkowski measure muR^(6eps)/(2Pi)^(3D), preserving its Wick phase.";

MasterSeries::usage = "MasterSeries[name,eps,n,L] yields the dimensionless MSbar-normalized Laurent expansion, with L=log(x/Q^2); default L=0.";

MasterIndices::usage = "MasterIndices[] lists the two independently discovered LiteRed2 masters in the project's denominator order.";

Begin["`Private`"];

TadpoleExact[x_, eps_] :=
    x ^ (1 - eps) Gamma[eps - 1];

TadpoleProductExact[x_, eps_] :=
    TadpoleExact[x, eps] ^ 3;

BasketballExact[x_, eps_] :=
    x ^ (2 - 3 eps) Gamma[eps] Gamma[1 - eps] ^ 2 Gamma[3 eps - 2] Gamma[2 eps - 1] ^ 2 / (
        Gamma[2 - eps] Gamma[4 eps - 2]);

MasterIndices[] :=
    <|"TadpoleProduct" -> {0, 0, 0, 1, 1, 1}, "Basketball" -> {0, 1, 1, 1, 1, 0}|>;

(* For positive and negative integer powers alike, Wick rotation gives
   i^3 (-1)^Total[indices].  The physical denominators contain no numerator i. *)

MinkowskiMaster[name_String, x_, eps_, muR_] :=
    Module[{f, pow},
        {f, pow} =
            Switch[name,
                "TadpoleProduct",
                    {TadpoleProductExact[x, eps], 3},
                "Basketball",
                    {BasketballExact[x, eps], 4},
                _,
                    Return[$Failed]
            ];
        I^3 (-1) ^ pow muR ^ (6 eps) / (4 Pi) ^ (3 (2 - eps)) f
    ];

(* Stable all-order expansion after shifting all Gamma arguments to 1.
   log Gamma[1+z]=-EulerGamma z+Sum[(-1)^k Zeta[k] z^k/k].
   e^(3 EulerGamma eps) removes the shared MSbar normalization constant.
   The rational prefactors carry a third-order pole, so n+3 log orders suffice. *)

MasterSeries[name_String, eps_, n_Integer, L_:0] :=
    Module[{rat, logg, k, depth = n + 3},
        If[n < 0,
            Return[$Failed]
        ];
        {rat, logg} =
            Switch[name,
                "TadpoleProduct",
                    {-1 / (eps^3 (1 - eps) ^ 3), Sum[3 (-1) ^ k Zeta[k] eps^k / k, {k, 2, depth
                        }]},
                "Basketball",
                    {2 (4 eps - 1) / (3 eps^3 (1 - eps) (3 eps - 1) (3 eps - 2) (2 eps - 1)
                        ), Sum[(-1) ^ k Zeta[k] (1 + (-1) ^ k + 3^k + 2 * 2^k - 4^k) eps^k / k, {k, 2, depth}]},
                _,
                    Return[$Failed]
            ];
        Series[rat Exp[logg - 3 eps L], {eps, 0, n}]
    ];

End[];

EndPackage[];
