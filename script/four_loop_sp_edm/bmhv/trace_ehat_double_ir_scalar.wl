(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Direct scalar verification of both actual double-soft quotients against
   the independently derived E3 physical projector kernel. *)

ClearAll["Global`*"];

dsRoot = Nest[DirectoryName, $InputFileName, 4];
dsOut = FileNameJoin[{dsRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

dsInput = FileNameJoin[{dsOut, "trace_ehat_pblock_scalar.wl"}];

(* Imports: packages and retained inputs *)

dsData = Get[dsInput];

(* Calculation *)

dsKernelPath = FileNameJoin[{dsOut, "mixed_feedback_all_eps_kernel.wl"}];

(* Imports: packages and retained inputs *)

dsKernel = Get[dsKernelPath
    ];

(* Calculation *)

dsSoftPath = FileNameJoin[{dsOut, "massless_soft_triangle.wl"}];

(* Imports: packages and retained inputs *)

dsSoft = Get[dsSoftPath];

(* Calculation *)

dsSectors = Append[dsData["AveragedSectorsMassless"], "Combined" -> Together[dsData["AveragedSectorsMassless"
    ]["Mass"] + 2 dsData["AveragedSectorsMassless"]["Momentum"]]];

dsMatrix = {{1, ak, bk}, {ak, aa, ab}, {bk, ab, bb}};

dsDot[a_List, b_List] :=
    Expand[a . dsMatrix . b];

dsGramRule[k_List, l_List] :=
    With[{other = {1, 0, 0} - k},
        {xx -> dsDot[k, k], xy -> dsDot[k, other], xl -> dsDot[k, l], yy -> dsDot[other, other
            ], yl -> dsDot[other, l], ll -> dsDot[l, l]}
    ];

dsLeading[expr_] :=
    Module[{r = Together[expr], num, den, n, m},
        {num, den} = {Numerator[r], Denominator[r]};
        n = Exponent[num, lam, Min];
        m = Exponent[den, lam, Min];
        If[n - m =!= -8,
            Print["Unexpected double-soft power ", n - m];
            Abort[]
        ];
        Together[Coefficient[num, lam, n] / Coefficient[den, lam, m]]
    ];

dsScalar["A", "A"] = aa;
dsScalar["A", "B"] = ab;
dsScalar["B", "A"] = ab;
dsScalar["B", "B"
    ] = bb;

dsPairings[{}] = 1;

dsPairings[labels_List] := dsPairings[labels] =
    If[OddQ[Length[labels]],
        0,
        Total[Table[dsScalar[First[labels], labels[[j]]] dsPairings[Delete[Rest[labels], j
            - 1]], {j, 2, Length[labels]}]]
    ];

dsAngularMoment[u_, v_] :=
    If[OddQ[u + v],
        0,
        dsPairings[Join[ConstantArray["A", u], ConstantArray["B", v]]] / Product[D + 2 j, {
            j, 0, (u + v) / 2 - 1}]
    ];

dsAngle[expr_] :=
    Module[{r = Together[expr], nr, den},
        den = Denominator[r];
        If[!FreeQ[den, ak | bk],
            Print["Nonpolynomial hard-K angular denominator"];
            Abort[]
        ];
        nr = CoefficientRules[Numerator[r], {ak, bk}];
        Together[Total[Last[#] dsAngularMoment @@ First[#]& /@ nr] / den]
    ];

dsZ = {z1, z2};

dsBubble[a_, b_] :=
    If[a <= 0 || b <= 0,
        0,
        Gamma[a + b - 2 + eps] Gamma[2 - eps - a] Gamma[2 - eps - b] / (Gamma[a] Gamma[b] Gamma[
            4 - 2 eps - a - b])
    ];

dsGammaShift[arg_] :=
    Module[{integer = arg /. eps -> 0, slope = Coefficient[arg, eps]},
        If[integer >= 1,
            Gamma[1 + slope eps] Pochhammer[1 + slope eps, integer - 1],
            Gamma[1 + slope eps] / Pochhammer[integer + slope eps, 1 - integer]
        ]
    ];

dsTauIntegral[expr_] :=
    Module[{r = Together[expr /. {aa -> 1, bb -> z1, ab -> (z2 - z1 - 1) / 2}], nr, dr, gammaSum,
         base},
        nr = CoefficientRules[Numerator[r], dsZ];
        dr = CoefficientRules[Denominator[r], dsZ];
(* The second corner uses b=ell+K, so its other soft line is b-a.
   Either exact bubble orientation has the same unit external virtuality. *)
        If[Length[dr] =!= 1,
            r = Together[expr /. {aa -> 1, bb -> z1, ab -> (1 + z1 - z2) / 2}];
            nr = CoefficientRules[Numerator[r], dsZ];
            dr = CoefficientRules[Denominator[r], dsZ]
        ];
        If[Length[dr] =!= 1,
            Print["Nonmonomial tau bubble denominator ", Denominator[r]];
            Exit[3]
        ];
        gammaSum = Total[Last[#] / Last[First[dr]] Apply[dsBubble, First[First[dr]] - First[
            #]]& /@ nr] /. D -> 4 - 2 eps;
        base = Gamma[1 + eps] Gamma[1 - eps] ^ 2 / Gamma[1 - 2 eps];
        FullSimplify[FunctionExpand[(gammaSum /. Gamma[arg_] :> dsGammaShift[arg]) / base]]
             Exp[EulerGamma eps] base
    ];

dsCorners = {{"k1_ell", {0, lam, 0}, {0, 0, lam}}, {"k2_ellplusK", {1, -lam, 0}, {-1, 0, lam
    }}};

dsRecords =
    Flatten[
        Table[
            With[{leading = dsLeading[dsSectors[sector] /. dsGramRule[corner[[2]], corner[[
                3]]]]},
                With[{angular = dsAngle[leading]},
                    <|"Corner" -> First[corner], "Sector" -> sector, "LeadingDoubleSoftScalar"
                         -> leading, "HardKAngularAverage" -> angular, "TauIntegratedExact" -> dsTauIntegral[angular
                        ]|>
                ]
            ],
            {corner, dsCorners},
            {sector, Keys[dsSectors]}
        ],
        1
    ];

dsTotals = Association @ Table[sector -> Total[#["TauIntegratedExact"]& /@ Select[dsRecords,
     #["Sector"] === sector&]], {sector, Keys[dsSectors]}];

dsIncomingE3 =
    Association @
        Table[
            sector ->
                    Total[
                        KeyValueMap[
                            #2 dsSoft["UnitVirtualityFormFactors"][#1]&,
                            dsKernel[
                                Switch[sector,
                                    "Mass",
                                        "GenericMassAngularCoefficients",
                                    "Momentum",
                                        "GenericMomentumAngularCoefficients",
                                    "Combined",
                                        "GenericCombinedAngularCoefficients"
                                ]
                            ]
                        ]
                    ] /. D -> 4 - 2 eps,
            {sector, Keys[dsSectors]}
        ];

dsRatios = Association @ Table[sector -> FullSimplify[dsTotals[sector] / dsIncomingE3[sector
    ]], {sector, Keys[dsSectors]}];

dsChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualMasslessEhatInputAudited"
     -> And @@ Values[dsData["Checks"]], "ActualE3AndSoftTriangleInputsAudited" -> TrueQ[dsKernel[
    "AllPassed"]] && And @@ Values[dsSoft["Checks"]], "AllSixLeadingCornerCographsIntegrated" ->
     Length[dsRecords] === 6, "AllPhysicalSectorsHaveOneCommonExactQuotient" -> And @@ (FullSimplify[
    # - dsRatios["Combined"]] === 0& /@ Values[dsRatios]), "ActualAllDQuotientExactlyTwoOverThreeD"
     -> And @@ (FullSimplify[# - 2 / (3 (4 - 2 eps))] === 0& /@ Values[dsRatios]), "BothTranslatedCornersHaveEqualIntegratedMassAndPResidues"
     -> And @@ Table[FullSimplify[dsRecords[[j]]["TauIntegratedExact"] - dsRecords[[j + 3]]["TauIntegratedExact"
    ]] === 0, {j, 3}]|>;

dsResult = <|"Scope" -> "Actual all-D double-soft Ehat quotient scalar integrated against the independent massless E3 soft tensor; overall hard radial phase is recorded separately",
     "Records" -> dsRecords, "CornerSumTauIntegrated" -> dsTotals, "IndependentIncomingE3Kernel"
     -> dsIncomingE3, "RatioToIncomingE3Kernel" -> dsRatios, "Checks" -> dsChecks, "CompleteFourLoopMatching"
     -> False|>;

dsResultPath = FileNameJoin[{dsOut, "trace_ehat_double_ir_scalar.wl"}];

(* Exports: computed records *)

Put[dsResult, dsResultPath
    ];

Export[FileNameJoin[{dsOut, "trace_ehat_double_ir_scalar_checks.json"}], <|"AllPassed" -> And
     @@ Values[dsChecks], "Checks" -> dsChecks  |>, "RawJSON"];

Print["Actual scalar double-soft ratios to incoming E3: ", dsRatios];

If[!And @@ Values[dsChecks],
    Print[Select[dsChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
