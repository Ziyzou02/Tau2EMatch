(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Export purepolynomial Mathematica ASTs to Julia. Rational coefficients are
   replaced as AST nodes; text is never searched for numeric fractions. *)

ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];


(* Imports: packages and retained inputs *)

tau = Get[FileNameJoin[{out, "tau_parametric.wl"}]];

(* Calculation *)

raw = Lookup[tau["RadialCoefficients"],
     {"7", "8", "9"}];

     (* Imports: packages and retained inputs *)

     lead = Get[FileNameJoin[{out, "native_direct_soft_checks.wl"}]]["NativeLeadingSoftAfterB"
    ];
    snum = Expand[lead * t * (1 + a (1 - a) t) ^ 4];
    hs = Table[Coefficient[snum, t, j], {j,
     0, 3}];

kernels = {<|"File" -> "kernel.jl", "Name" -> "polynomials13", "Variables" -> {a, b, x, y,
    zeta}, "Polynomials" -> raw, "OutputPrefix" -> "g", "Offset" -> 6|>, <|"File" -> "soft_kernel.jl",
     "Name" -> "soft_polynomials13", "Variables" -> {a, c}, "Polynomials" -> hs, "OutputPrefix"
     -> "h", "Offset" -> -1|>, <|"File" -> "soft_reflected_kernel.jl", "Name" -> "soft_reflected_polynomials13",
     "Variables" -> {a, c}, "Polynomials" -> (Expand[# /. a -> 1 - a]& /@ hs), "OutputPrefix" ->
     "h", "Offset" -> -1|>};

bb = (1 - a) B;
aa = a + bb;

Do[
    mapped =
        Expand[
                # /.
                    If[which === "first",
                        {b -> a B},
                        {a -> aa, b -> bb}
                    ]
            ]& /@ raw;
    low =
        Cancel[
                Expand[
                        # /.
                            If[which === "first",
                                {x -> 1, y -> eta^2, zeta -> eta c},
                                {x -> 1, y -> 1 + 2 eta c + eta^2, zeta -> -1 - eta c}
                            ]
                    ] / eta^3
            ]& /@ mapped;
    Do[
        suffix =
            If[reflection,
                "_reflected",
                ""
            ];
        AppendTo[
            kernels,
            <|
                "File" -> "mapped_" <> which <> suffix <> "_kernel.jl",
                "Name" -> "mapped_" <> which <> suffix <> "_polynomials13",
                "Variables" -> {a, B, x, y, zeta},
                "Polynomials" ->
                    If[reflection,
                        Expand[# /. a -> 1 - a]& /@ mapped,
                        mapped
                    ],
                "OutputPrefix" -> "g",
                "Offset" -> 6
            |>
        ];
        AppendTo[
            kernels,
            <|
                "File" -> "low_" <> which <> suffix <> "_kernel.jl",
                "Name" -> "low_" <> which <> suffix <> "_polynomials13",
                "Variables" -> {a, B, c, eta},
                "Polynomials" ->
                    If[reflection,
                        Expand[# /. a -> 1 - a]& /@ low,
                        low
                    ],
                "OutputPrefix" -> "g",
                "Offset" -> 6
            |>
        ],
        {reflection, {False, True}}
    ],
    {which, {"first", "second"}}
];

emit[expr_, vars_] :=
    StringReplace[ToString[HornerForm[expr, vars] /. r_Rational :> ("(" <> ToString[Numerator[
        r]] <> "//" <> ToString[Denominator[r]] <> ")"), InputForm], "\"" -> ""];

ratString[r_] :=
    ToString[Numerator[r], InputForm] <> "/" <> ToString[Denominator[r], InputForm];

sets = {{a -> 3/7, b -> 2/5, B -> 2/5, x -> 5/4, y -> 7/3, zeta -> -2/7, c -> 1/3, eta -> 1
    /4}, {a -> 1/1000, b -> 3/8, B -> 3/8, x -> 1/3, y -> 2/3, zeta -> 1/5, c -> -2/5, eta -> 1
    /9}, {a -> 999/1000, b -> 7/13, B -> 7/13, x -> 8/7, y -> 3/2, zeta -> -1/4, c -> 4/7, eta
    -> 1/13}};

text = "";

Do[
    vars = k["Variables"];
    polys = k["Polynomials"];
    names = Table[k["OutputPrefix"] <> ToString[j + k["Offset"]], {j, Length[polys]}];
    body = StringRiffle[MapThread[#1 <> " = " <> emit[#2, vars]&, {names, polys}], "\n"];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, k["File"]}], "function " <> k["Name"] <> "(" <> StringRiffle[
        ToString[#, InputForm]& /@ vars, ","] <> ")\n" <> body <> "\nreturn " <> StringRiffle[names,
         ","] <> "\nend\n", "Text"];
    Do[
        args = vars /. set;
        expected = polys /. set;
        text = text <> "\n[[cases]]\nname = \"" <> k["Name"] <> "\"\nfile = \"" <> k["File"
            ] <> "\"\nargs = [" <> StringRiffle[
            ("\"" <> ratString[#] <> "\"")& /@ args, ", "] <> "]\nexpected = [" <> StringRiffle[("\"" <>
             ratString[#] <> "\"")& /@ expected, ", "] <> "]\n",
        {set, sets}
    ],
    {k, kernels}
];

(* Exports: computed records *)

Export[FileNameJoin[{out, "exact_codegen_cases.toml"}], text, "Text"];

Put[<| "JuliaHelperCount" -> Length[kernels], "ExactRationalPointCount"
     -> Length[kernels] Length[sets], "ExactJuliaCoefficientsChecked" -> Length[sets] Total[Length
     /@ Lookup[kernels, "Polynomials"]], "PolynomialAST" -> kernels, "Method" -> "Replace Wolfram Rational AST nodes by parenthesized Julia rational literals; preserve Power nodes. Julia exact BigInt-rational point checks follow separately."
    |>, FileNameJoin[{out, "codegen_ast.wl"}]];

Print["AST exported ", Length[kernels], " helpers with ", Length[kernels] Length[sets], " exact-point cases."
    ];
