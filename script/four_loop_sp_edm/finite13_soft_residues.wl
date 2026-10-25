(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Derive ordinary-soft residues from the actual current exact-D scalar sum. *)

ClearAll["Global`*"];

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[{root,
     "numer_out", "four_loop_sp_edm", "finite13"}];

(* Imports: packages and retained inputs *)

data = Get[FileNameJoin[{out, "combined_scalar.wl"}]];

(* Calculation *)

z = data["Variables"];

expr = data["ExactD"];
n = Numerator[expr];
den = Denominator[expr];

cD = Factor[den / (z[[1]] ^ 3 z[[2]] ^ 4 z[[3]] ^ 4 z[[4]] ^ 2 z[[5]] z[[6]] ^ 2)];

base = Expand[n /. Thread[z -> {X, Y, X + Y + 2 Z, S + 1, S + 2 T + X + 1, S + 2 T + 2 U +
    X + Y + 2 Z + 1}]];

seriesCoeff[p_, A_, B_, j_] :=
    Sum[
        If[j - 2 s < 0,
            0,
            (-1) ^ (j - s) Pochhammer[p, j - s] A ^ (j - 2 s) B^s / (Factorial[j - 2 s] Factorial[
                s])
        ],
        {s, 0, Floor[j / 2]}
    ];

softLap[f_] :=
    Expand[S D[f, {U, 2}] + X D[f, {Z, 2}] + 2 T D[f, U, Z]];

avg[f_] :=
    Total[Table[(Nest[softLap, f, h] /. {U -> 0, Z -> 0}) / (4^h Factorial[h] Pochhammer[D
        / 2, h]), {h, 0, 2}]];

lap[f_] :=
    Expand[4 S D[f, {S, 2}] + 4 T D[f, S, T] + 2 D D[f, S] + X D[f, {T, 2}]];

records = {};

Do[
    bp =
        If[region === "k2",
            base,
            Expand[base /. {Y -> X - 2 Z + Y, Z -> -X + Z, U -> -T + U}]
        ];
    denTauA =
        If[region === "k2",
            2,
            4
        ];
    denTauB =
        If[region === "k2",
            3,
            1
        ];
    peta = Expand[bp /. {Y -> eta^2, Z -> eta Z, U -> eta U}];
    Print[region, " numerator eta minimal ", Exponent[peta, eta, Min]];
    If[region === "k2",
        dco = Table[Total[Table[seriesCoeff[4, 2 Z / X, 1 / X, j] seriesCoeff[2, 2 (U + Z)
            / (S + 2 T + X + 1), 1 / (S + 2 T + X + 1), k - j], {j, 0, k}]], {k, 0, 4}];
        res = Total[Table[Coefficient[peta, eta, j] dco[[5 - j]], {j, 0, 4}]] / (cD X^7 (S
            + 1) ^ 2 (S + 2 T + X + 1) ^ 3),
        dco = Table[Total[Table[seriesCoeff[4, -2 Z / X, 1 / X, j] seriesCoeff[2, 2 U / (S
            + 1), 1 / (S + 1), k - j], {j, 0, k}]], {k, 0, 4}];
        res = Total[Table[Coefficient[peta, eta, j] dco[[5 - j]], {j, 0, 4}]] / (cD X^7 (S
            + 1) ^ 4 (S + 2 T + X + 1))
    ];
    Print[region, " rational soft residue leaves ", LeafCount[res]];
    ar = Factor[Together[avg[Expand[Numerator[Together[res]]]] / Denominator[Together[res]]
        ]];
    (* Denominators are U,Z independent before averaging once combined. *)
    ar = Cancel[ar /. {S -> za - 1, T -> (zb - za - X) / 2}];
    Print[region, " angular average denominator ", Factor[Denominator[ar]]];
    pa = Exponent[Denominator[ar], za];
    pb = Exponent[Denominator[ar], zb];
    pn = Numerator[ar];
    pref = Cancel[Denominator[ar] / (za^pa zb^pb)];
    physical = Expand[pn /. {za -> S + 1, zb -> S + 2 T + X + 1}];
    shift = {S -> u^2 X, T -> -u X};
    maxh = Floor[Max[Total[First[#]]& /@ CoefficientRules[physical, {S, T}]]];
    moments = NestList[lap, physical, pa + pb - 2];
    last = LengthWhile[moments, # =!= 0&] - 1;
    Print[region, " tau powers ", {pa, pb}, " last nonzero moment ", last];
    terms = Table[Expand[moments[[h + 1]] /. shift] Gamma[pa + pb - D / 2 - h] (1 + u (1 -
        u) X) ^ (D / 2 + h - pa - pb) / (4^h Factorial[h] Gamma[pa] Gamma[pb]) u ^ (pb - 1) (1 - u)
         ^ (pa - 1) / pref, {h, 0, last}];
    f0 = FullSimplify[Total[terms /. D -> 4]];
    f1 = FullSimplify[Total[(D[#, D]& /@ terms) /. D -> 4]];

    (* Exports: computed records *)

    Put[<|"Region" -> region, "AngularResidue" -> ar, "RawSoftResidue" -> res, "TauPowers"
        -> {pa, pb}, "TauMomentCount" -> last + 1, "TauParametricResidueD" -> Total[terms], "TauParametricResidueD4"
         -> f0, "TauParametricDderivativeD4" -> f1, "Scope" -> "Coefficient of soft radial eta^-4 in current Euclidean matched scalar"
        |>, FileNameJoin[{out, "soft_" <> region <> ".wl"}]];
    AppendTo[records, <|"Region" -> region, "TauPowers" -> {pa, pb}, "MomentCount" -> last
        + 1|>],
    {region, {"k2", "k3"}}
];
