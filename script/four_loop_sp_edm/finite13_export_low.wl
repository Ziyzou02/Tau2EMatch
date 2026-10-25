(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    data = Get[FileNameJoin[{out, "tau_parametric.wl"
    }]];

    (* Calculation *)

    g = data["RadialCoefficients"];
    checks = <||>;
    bb = (1 - a) B;
    aa = a + bb;

Do[
    rules =
        If[which === "first",
            {x -> 1, y -> eta^2, zeta -> eta c, b -> a B},
            {x -> 1, y -> 1 + 2 eta c + eta^2, zeta -> -1 - eta c, a -> aa, b -> bb}
        ];
    ex = Expand[# /. rules]& /@ {g["7"], g["8"], g["9"]};
    min = Exponent[#, eta, Min]& /@ ex;
    Print[which, " leading powers ", min];
    low = Cancel[# / eta^3]& /@ ex;
    AssociateTo[checks, which <> "ExactFactoringAndTauAlignment" -> And @@ (Together[#] ===
         0& /@ MapThread[#1 - eta^3 #2&, {ex, low}])];
    Do[
        body =
            If[reflection === False,
                low,
                Expand[# /. a -> 1 - a]& /@ low
            ];
        Print[which, " reflected ", reflection, " tau powers ", Exponent[#, a, Min]& /@ body
            ];
        forms = HornerForm[#, {a, B, c, eta}]& /@ body;
        jl = StringRiffle[MapIndexed["g" <> ToString[First[#2] + 6] <> " = " <> ToString[#1,
             InputForm]&, forms], "\n"];
        jl = StringReplace[jl, RegularExpression["(?<![a-zA-Z0-9_.^])([0-9]+)/([0-9]+)"] ->
             "($1//$2)"];
        suffix =
            If[reflection,
                "_reflected",
                ""
            ];

        (* Exports: computed records *)

        Export[FileNameJoin[{out, "low_" <> which <> suffix <> "_kernel.jl"}], "function low_"
             <> which <> suffix <> "_polynomials13(a,B,c,eta)\n" <> jl <> "\nreturn g7,g8,g9\nend\n", "Text"
            ],
        {reflection, {False, True}}
    ],
    {which, {"first", "second"}}
];

(* Exports: computed records *)

Export[FileNameJoin[{out, "low_kernel_checks.json"}], <|"Checks" -> checks, "AllPassed"
    -> And @@ Values[checks]|>, "RawJSON"];
