(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];
    lap[f_] :=
    Expand[4 S D[f, {S, 2}] + 4 T D[f, S, T] + 4 U D[f, S, U] + 8 D[f, S] + X D[f, {T, 2}]
        + D[f, {U, 2}] + 2 Z D[f, T, U]];

result = 0;
Do[

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "soft_" <> region <> ".wl"}]];

    (* Calculation *)

    res = Cancel[d["RawSoftResidue"] /. D -> 4];
    rat = Cancel[res /. {S -> za - 1, T -> (zb - za - X) / 2}];
    pa = Exponent[Denominator[rat], za];
    pb = Exponent[Denominator[rat], zb];
    pref = Cancel[Denominator[rat] / (za^pa zb^pb)];
    poly = Expand[Numerator[rat] /. {za -> S + 1, zb -> S + 2 T + X + 1}];
    mom = NestList[lap, poly, pa + pb - 2];
    last = LengthWhile[mom, # =!= 0&] - 1;
    Print[region, " powers ", {pa, pb}, " moments ", last];
    f0 = Together[Total[Table[Expand[mom[[h + 1]] /. {S -> u^2 X, T -> -u X, U -> -u Z}] Factorial[
        pa + pb - 3 - h] (1 + u (1 - u) X) ^ (2 + h - pa - pb) / (4^h Factorial[h] Factorial[pa - 1
        ] Factorial[pb - 1]) * u ^ (pb - 1) (1 - u) ^ (pa - 1) / pref, {h, 0, last}]]];
    result += f0,
    {region, {"k2", "k3"}}
];

result = Factor[Together[result /. Z -> Sqrt[X] c]];
Print["unaveraged result ", result];
avg = Together[
    result /. {c^4 -> 1/8, c^2 -> 1/4}];

    (* Imports: packages and retained inputs *)

    combined = Get[FileNameJoin[{out, "soft_combined.wl"}]
    ];
    orig = Get[FileNameJoin[{out, "soft_k2.wl"}]]["TauParametricResidueD4"] + Get[FileNameJoin[
    {out, "soft_k3.wl"}]]["TauParametricResidueD4"];
    Print["angular average same ", Together[avg
     - orig] === 0];

     (* Exports: computed records *)

     Put[<|"UnaveragedCombinedSoftParametricD4" -> result, "AngularAverageMatchesPrevious"
     -> Together[avg - orig] === 0|>, FileNameJoin[{out, "soft_unaveraged.wl"}]];
