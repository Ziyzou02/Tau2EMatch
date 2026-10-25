(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "native_direct_soft_checks.wl"
    }]];

    (* Calculation *)

    f = d["NativeLeadingSoftAfterB"];
    num = Expand[f * t * (1 + a (1 - a) t) ^ 4];
    h = Table[
    HornerForm[Coefficient[num, t, j], {a, c}], {j, 0, 3}];
    jl = StringRiffle[MapIndexed["h" <>
     ToString[First[#2] - 1] <> " = " <> ToString[#1, InputForm]&, h], "\n"];

     (* Exports: computed records *)

     Export[FileNameJoin[
    {out, "soft_kernel.jl"}], "function soft_polynomials13(a,c)\n" <> StringReplace[jl, RegularExpression[
    "(?<![a-zA-Z0-9_.^])([0-9]+)/([0-9]+)"] -> "($1//$2)"] <> "\nreturn h0,h1,h2,h3\nend\n", "Text"
    ];

(* Imports: packages and retained inputs *)

g = Get[FileNameJoin[{out, "tau_parametric.wl"}]]["RadialCoefficients"];

(* Calculation *)

exprs = HornerForm[
    #, {a, b, x, y, zeta}]& /@ {g["7"], g["8"], g["9"]};
    jl = StringRiffle[MapIndexed["g" <> ToString[
    First[#2] + 6] <> " = " <> ToString[#1, InputForm]&, exprs], "\n"];

    (* Exports: computed records *)

    Export[FileNameJoin[{out,
     "kernel.jl"}], "function polynomials13(a,b,x,y,zeta)\n" <> StringReplace[jl, RegularExpression[
    "(?<![a-zA-Z0-9_.^])([0-9]+)/([0-9]+)"] -> "($1//$2)"] <> "\nreturn g7,g8,g9\nend\n", "Text"
    ];
