(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    soft = Get[FileNameJoin[{out, "native_direct_soft_checks.wl"
    }]]["NativeLeadingSoftAfterB"];

    (* Calculation *)

    snum = Expand[soft * t * (1 + a (1 - a) t) ^ 4];
    rawSoft = Table[
    Coefficient[snum, t, j], {j, 0, 3}];

    (* Imports: packages and retained inputs *)

    g = Get[FileNameJoin[{out, "tau_parametric.wl"}]]["RadialCoefficients"
    ];

    (* Calculation *)

    bb = (1 - a) B;
    aa = a + bb;
    raw = {g["7"], g["8"], g["9"]};
    checks = <||>;

Do[
    body =
        Expand[
                # /.
                    If[which === "first",
                        {b -> a B},
                        {a -> aa, b -> bb}
                    ]
            ]& /@ raw;
    Do[
        ex =
            If[reflection,
                Expand[# /. a -> 1 - a]& /@ body,
                body
            ];
        suffix =
            If[reflection,
                "_reflected",
                ""
            ];
        forms = HornerForm[#, {a, B, x, y, zeta}]& /@ ex;
        jl = StringRiffle[MapIndexed["g" <> ToString[First[#2] + 6] <> " = " <> ToString[#1,
             InputForm]&, forms], "\n"];
        jl = StringReplace[jl, RegularExpression["(?<![a-zA-Z0-9_.^])([0-9]+)/([0-9]+)"] ->
             "($1//$2)"];

        (* Exports: computed records *)

        Export[FileNameJoin[{out, "mapped_" <> which <> suffix <> "_kernel.jl"}], "function mapped_"
             <> which <> suffix <> "_polynomials13(a,B,x,y,zeta)\n" <> jl <> "\nreturn g7,g8,g9\nend\n",
             "Text"];
        AssociateTo[
            checks,
            which <> suffix <> "MappingExact" ->
                And @@
                    MapThread[
                        Together[#1 - #2] === 0&,
                        {
                            ex,
                            If[reflection,
                                Expand[# /. a -> 1 - a]& /@ body,
                                body
                            ]
                        }
                    ]
        ],
        {reflection, {False, True}}
    ],
    {which, {"first", "second"}}
];

ref = Expand[# /. a -> 1 - a]& /@ rawSoft;
Print["soft reflected endpoint powers ", Exponent[
    #, a, Min]& /@ ref];
    forms = HornerForm[#, {a, c}]& /@ ref;
    jl = StringRiffle[MapIndexed["h"
     <> ToString[First[#2] - 1] <> " = " <> ToString[#1, InputForm]&, forms], "\n"];
     jl = StringReplace[
    jl, RegularExpression["(?<![a-zA-Z0-9_.^])([0-9]+)/([0-9]+)"] -> "($1//$2)"];

    (* Exports: computed records *)

    Export[FileNameJoin[
    {out, "soft_reflected_kernel.jl"}], "function soft_reflected_polynomials13(a,c)\n" <> jl <>
     "\nreturn h0,h1,h2,h3\nend\n", "Text"];

(* Exports: computed records *)

Export[FileNameJoin[{out, "mapped_kernel_checks.json"}], <|"Checks" -> checks, "AllPassed"
    -> And @@ Values[checks]|>, "RawJSON"];
