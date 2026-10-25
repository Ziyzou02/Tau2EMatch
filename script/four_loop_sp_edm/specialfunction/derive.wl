(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent finite-integral simplification; does not refresh historical runs. *)

ClearAll["Global`*"];

sfRoot = Nest[DirectoryName, $InputFileName, 4];

sfOut = FileNameJoin[{sfRoot, "numer_out", "four_loop_sp_edm", "specialfunction"}];

If[!DirectoryQ[sfOut],
    CreateDirectory[sfOut, CreateIntermediateDirectories -> True]
];

(* An algebraic proof is insufficient if a lazy runtime library fails during export. *)
sfWriteText[path_, content_] := Module[{written},
    If[!StringQ[content], Return[False]];
    written = Check[Export[path, content, "Text"], $Failed];
    StringQ[written] && FileExistsQ[path] &&
        TrueQ[Check[StringReplace[ReadString[path], "\r\n" -> "\n"] === StringReplace[content, "\r\n" -> "\n"], False]]
];
sfReadInteger[value_Integer] := value;
sfReadInteger[value_String] := If[StringMatchQ[value, RegularExpression["-?[0-9]+"]], ToExpression[value], $Failed];
sfReadInteger[_] := $Failed;
sfKernelExports = <||>;

sfK = Integrate[Log[(1 - v^2) / (1 - aa^2)] / (aa^2 - v^2), {v, 0, 1}, Assumptions -> 0 < aa
     < 1, GenerateConditions -> False];

sfS = 2 / aa (PolyLog[2, (aa - 1) / (aa + 1)] - PolyLog[2, (aa + 1) / (aa - 1)]);

sfRho = (1 - aa) / (1 + aa);

sfReal = 2 / aa (2 PolyLog[2, -sfRho] + Pi^2 / 6 + Log[sfRho] ^ 2 / 2);

sfODE = FullSimplify[-2 / aa D[sfReal, aa] - (2 sfReal + 2 Log[(1 - aa^2) / 4] / ((1 - aa^2
    ) / 4)) / aa^2, Assumptions -> 0 < aa < 1];

sfLp2 = qq ss - Log[qq] - 2;

sfRules = {Derivative[1][s][qq] -> (2 s[qq] + 2 Log[qq] / qq) / (1 - 4 qq)};

sfLp3 = FullSimplify[(sfLp2 + qq D[sfLp2 /. ss -> s[qq], qq]) / 2 /. sfRules /. s[qq] -> ss
    ];

sfLp4 = FullSimplify[(2 sfLp3 + qq D[sfLp3 /. ss -> s[qq], qq]) / 3 /. sfRules /. s[qq] ->
    ss];

sfTaylor = Sum[4 (-1) ^ j (Log[4] + HarmonicNumber[j]) dd^j / (2 j + 1), {j, 0, 12}];

sfChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "DirectIntegrateGivesDilogMaster"
     -> TrueQ[FullSimplify[4 sfK - sfS, Assumptions -> 0 < aa < 1] === 0], "RealBranchDilogInversion"
     -> TrueQ[FullSimplify[FunctionExpand[sfS - sfReal], Assumptions -> 0 < aa < 1] === 0], "MasterDifferentialEquation"
     -> TrueQ[sfODE === 0], "QuarterPointSeriesSolvesODE" -> TrueQ[Normal @ Series[2 dd D[sfTaylor,
     dd] + sfTaylor + 4 (Log[1 + dd] - Log[4]) / (1 + dd), {dd, 0, 12}] === 0], "WeightMomentIdentity"
     -> TrueQ[FullSimplify[Integrate[u^nn (1 - u) ^ nn, {u, 0, 1}, Assumptions -> nn >= 0] - Gamma[
    nn + 1] ^ 2 / Gamma[2 nn + 2], Assumptions -> nn >= 0] === 0], "WeightedRIdentity" -> Together[
    (1 - 2 qq) ss + 2 Log[qq] + 4 - (ss - 2 sfLp2)] === 0|>;

sfPoints = {1/1000, 1/10, 1/4, 1/3, 1, 10, 1000};

sfMaster[q_?NumericQ] :=
    If[q < 1/4,
        With[{a = Sqrt[1 - 4 q]},
            2 / a (2 PolyLog[2, -(1 - a) / (1 + a)] + Pi^2 / 6 + Log[(1 - a) / (1 + a)] ^ 2
                 / 2)
        ],
        If[q == 1/4,
            8 Log[2],
            With[{b = Sqrt[4 q - 1]},
                4 / b Im[PolyLog[2, Exp[2 I ArcTan[1 / b]]]]
            ]
        ]
    ];

sfWeight[u_?NumericQ, q_?NumericQ] :=
    If[u (1 - u) == q,
        1 / q,
        Log[u (1 - u) / q] / (u (1 - u) - q)
    ];

sfNumerics =
    Table[
        With[{q = N[p, 80]},
            With[{direct = NIntegrate[sfWeight[u, q], {u, 0, 1}, WorkingPrecision -> 80, AccuracyGoal
                 -> 60, PrecisionGoal -> 60, Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}]},
                <|"Q" -> p, "Closed" -> sfMaster[q], "Integral" -> direct, "Residual" -> Abs[
                    direct - sfMaster[q]]|>
            ]
        ],
        {p, sfPoints}
    ];

sfChecks["IndependentParameterIntegralChecks"] = And @@ (TrueQ[#["Residual"] < 10^-55]& /@
    sfNumerics);

sfCoeffs = Table[(-1) ^ (j + 1) BernoulliB[2 j] / (2 Factorial[2 j] j (2 j + 1)), {j, 1, 180
    }];

(* Exports: computed records *)

sfCoefficientPath = FileNameJoin[{sfOut, "clausen_coefficients.tsv"}];
sfCoefficientExport = Check[Export[sfCoefficientPath, ({ToString[Numerator[#], InputForm
    ], ToString[Denominator[#], InputForm]}& /@ sfCoeffs), "TSV"], $Failed];
sfChecks["ExactCoefficientTableExported"] = StringQ[sfCoefficientExport] &&
    FileExistsQ[sfCoefficientPath] && TrueQ[Check[
        Map[sfReadInteger,
            StringSplit[#, "\t"]& /@ StringSplit[StringReplace[ReadString[sfCoefficientPath], {"\"" -> "", "\r" -> ""}], "\n"], {2}] ===
            ({Numerator[#], Denominator[#]}& /@ sfCoeffs), False]];

(* Imports: packages and retained inputs *)

sfKernels = Get[FileNameJoin[{sfRoot, "numer_out", "four_loop_sp_edm", "finite13", "codegen_ast.wl"
    }]]["PolynomialAST"];

(* Calculation *)

sfKernelOut = FileNameJoin[{sfOut, "kernels"}];
If[!DirectoryQ[sfKernelOut],
    CreateDirectory[sfKernelOut]
];

sfEmit[expr_, vars_] :=
    StringReplace[ToString[HornerForm[expr, vars] /. r_Rational :> ("(oftype(a," <> ToString[
        Numerator[r]] <> ")/" <> ToString[Denominator[r]] <> ")"), InputForm], "\"" -> ""];

Do[
    With[{names = Table[k["OutputPrefix"] <> ToString[j + k["Offset"]], {j, Length[k["Polynomials"
        ]]}]},

        (* Exports: computed records *)

        sfKernelExports[k["File"]] = sfWriteText[FileNameJoin[{sfKernelOut, k["File"]}], "# Exact AST export, arithmetic in the input type.\nfunction "
             <> k["Name"] <> "(" <> StringRiffle[ToString[#, InputForm]& /@ k["Variables"], ","] <> ")\n"
             <> StringRiffle[MapThread[#1 <> "=" <> sfEmit[#2, k["Variables"]]&, {names, k["Polynomials"
            ]}], "\n"] <> "\nreturn " <> StringRiffle[names, ","] <> "\nend\n"]
    ],
    {k, sfKernels}
];

sfChecks["EveryJuliaKernelExportedExactly"] = Length[sfKernelExports] == Length[sfKernels] &&
    And @@ Values[sfKernelExports];

sfResult = <|"Master" -> sfS, "RealBranch" -> sfReal, "L2Average" -> sfLp2, "L3Average" ->
    sfLp3, "L4Average" -> sfLp4, "QuarterSeries" -> sfTaylor, "NumericalChecks" -> sfNumerics,
    "Checks" -> sfChecks, "AllPassed" -> And @@ Values[sfChecks]|>;

(* Exports: computed records *)

Put[sfResult, FileNameJoin[{sfOut, "analytic.wl"}]];

Export[FileNameJoin[{sfOut, "analytic_checks.json"}], <|"Checks" -> sfChecks, "AllPassed" ->
     And @@ Values[sfChecks], "KernelExportChecks" -> sfKernelExports, "WolframVersion" -> $Version|>, "RawJSON"];

Print["Checks=", sfChecks];
If[!And @@ Values[sfChecks],
    Exit[2]
];
