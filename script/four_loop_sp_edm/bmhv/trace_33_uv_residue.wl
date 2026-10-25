(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Direct all-D UV attribution of the raw Gamma33 fixed-K p-block.
   The actual scalar numerator is expanded before any loop integration.
   Its proper tau triangle angular log is O((D-4)^2); the simultaneous
   k/ell-hard subgraph has the independently computed mixed E3 UV pole. *)

ClearAll["Global`*"];

urRoot = Nest[DirectoryName, $InputFileName, 4];

urOut = FileNameJoin[{urRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

urPath = FileNameJoin[{urOut, "trace_33_pblock_fast_scalar.wl"}];

(* Imports: packages and retained inputs *)

urData = Get[urPath];

(* Calculation *)

urSourcePath = FileNameJoin[{urOut, "mixed_contact.wl"}];

(* Imports: packages and retained inputs *)

urSource = Get[urSourcePath];

(* Calculation *)

urSectors = Append[urData["AveragedSectors"], "Combined" -> Together[urData["AveragedSectors"
    ]["Mass"] + 2 urData["AveragedSectors"]["Momentum"]]];

urMatrix = {{1, ak, bk}, {ak, aa, ab}, {bk, ab, bb}};

urDot[a_List, b_List] :=
    Expand[a . urMatrix . b];

urGramRule[k_List, l_List] :=
    With[{other = {1, 0, 0} - k},
        {xx -> urDot[k, k], xy -> urDot[k, other], xl -> urDot[k, l], yy -> urDot[other, other
            ], yl -> urDot[other, l], ll -> urDot[l, l]}
    ];

urScalar["A", "A"] = aa;
urScalar["A", "B"] = ab;

urScalar["B", "A"] = ab;
urScalar["B", "B"] = bb;

urPairings[{}] = 1;

urPairings[labels_List] := urPairings[labels] =
    If[OddQ[Length[labels]],
        0,
        Total[Table[urScalar[First[labels], labels[[j]]] urPairings[Delete[Rest[labels], j
            - 1]], {j, 2, Length[labels]}]]
    ];

urMoment[u_, v_] :=
    If[OddQ[u + v],
        0,
        urPairings[Join[ConstantArray["A", u], ConstantArray["B", v]]] / Product[D + 2 j, {
            j, 0, (u + v) / 2 - 1}]
    ];

urKAngle[expr_] :=
    Module[{r = Together[expr], den, nr},
        den = Denominator[r];
        If[!FreeQ[den, ak | bk],
            Print["Nonpolynomial K angle denominator"];
            Abort[]
        ];
        nr = CoefficientRules[Numerator[r], {ak, bk}];
        Together[Total[Last[#] urMoment @@ First[#]& /@ nr] / den]
    ];

urEllScalar["K", "K"] = 1;
urEllScalar["K", "A"] = ak;

urEllScalar["A", "K"] = ak;
urEllScalar["A", "A"] = aa;

urEllPairs[{}] = 1;

urEllPairs[labels_List] := urEllPairs[labels] =
    If[OddQ[Length[labels]],
        0,
        Total[Table[urEllScalar[First[labels], labels[[j]]] urEllPairs[Delete[Rest[labels],
             j - 1]], {j, 2, Length[labels]}]]
    ];

urEllMoment[u_, v_] :=
    If[OddQ[u + v],
        0,
        urEllPairs[Join[ConstantArray["K", u], ConstantArray["A", v]]] / Product[D + 2 j, {
            j, 0, (u + v) / 2 - 1}]
    ];

urEllAngle[expr_] :=
    Module[{r = Together[expr /. bb -> 1], den, nr},
        den = Denominator[r];
        If[!FreeQ[den, bk | ab],
            Print["Nonpolynomial ell angle denominator"];
            Abort[]
        ];
        nr = CoefficientRules[Numerator[r], {bk, ab}];
        Together[Total[Last[#] urEllMoment @@ First[#]& /@ nr] / den]
    ];

urCoeffInfinity[r_, power_] :=
    Together[SeriesCoefficient[Together[r /. lam -> 1 / t], {t, 0, -power}]];

urProperRecords =
    Table[
        With[{r = Together[urSectors[sector] /. urGramRule[{0, 1, 0}, {0, 0, lam}]]},
            <|"Sector" -> sector, "LinearSuperficialTermAngularAverage" -> urEllAngle[urCoeffInfinity[
                r, -3]], "LogarithmicUVTermAngularAverage" -> urEllAngle[urCoeffInfinity[r, -4]]|>
        ],
        {sector, Keys[urSectors]}
    ];

urBubble[a_, b_] :=
    If[a <= 0 || b <= 0,
        0,
        Gamma[a + b - 2 + eps] Gamma[2 - eps - a] Gamma[2 - eps - b] / (Gamma[a] Gamma[b] Gamma[
            4 - 2 eps - a - b])
    ];

urGammaShift[arg_] :=
    Module[{integer = arg /. eps -> 0, slope = Coefficient[arg, eps]},
        If[integer >= 1,
            Gamma[1 + slope eps] Pochhammer[1 + slope eps, integer - 1],
            Gamma[1 + slope eps] / Pochhammer[integer + slope eps, 1 - integer]
        ]
    ];

urTauIntegral[expr_] :=
    Module[{r, nr, dr, g, base},
        r = Together[expr /. {aa -> 1, bb -> z1, ab -> (z2 - 1 - z1) / 2}];
        nr = CoefficientRules[Numerator[r], {z1, z2}];
        dr = CoefficientRules[Denominator[r], {z1, z2}];
        If[Length[dr] =!= 1,
            Print["Nonmonomial joint-UV bubble denominator", Denominator[r]];
            Abort[]
        ];
        g = Total[Last[#] / Last[First[dr]] Apply[urBubble, First[First[dr]] - First[#]]& /@
             nr] /. D -> 4 - 2 eps;
        base = Gamma[1 + eps] Gamma[1 - eps] ^ 2 / Gamma[1 - 2 eps];
        FullSimplify[FunctionExpand[(g /. Gamma[arg_] :> urGammaShift[arg]) / base]] Exp[EulerGamma
             eps] base
    ];

urJointRecords =
    Table[
        With[{r = Together[urSectors[sector] /. urGramRule[{0, lam, 0}, {0, 0, lam}]]},
            With[{leading = urCoeffInfinity[r, -8]},
                With[{angular = urKAngle[leading]},
                    <|"Sector" -> sector, "ActualJointUVLeadingScalar" -> leading, "KAngularAverage"
                         -> angular, "InnerTauIntegratedExact" -> urTauIntegral[angular]|>
                ]
            ]
        ],
        {sector, Keys[urSectors]}
    ];

urJoint = Association[#["Sector"] -> #["InnerTauIntegratedExact"]& /@ urJointRecords];

urPole = FullSimplify[Limit[urJoint["Combined"] / (I (-2 eps)) Exp[EulerGamma eps] / (2 Gamma[
    2 - eps]), eps -> 0]];

urChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualAllDProjectionAudited"
     -> And @@ Values[urData["Checks"]], "ActualMixedSourceUVTensorAudited" -> TrueQ[urSource["AllPassed"
    ]], "AllThreeProperTauLinearUVTermsAngularOddZero" -> And @@ (#["LinearSuperficialTermAngularAverage"
    ] === 0& /@ urProperRecords), "AllThreeProperTauLogUVTermsHaveTwoEvanescentFactors" -> And
    @@ ((Together[#["LogarithmicUVTermAngularAverage"] / (D - 4)] /. D -> 4) === 0& /@ urProperRecords
    ), "JointUVSimplePoleAfterEvanescentTraceEqualsOne" -> urPole === 1|>;

urResult = <|"Scope" -> "Actual Gamma33 proper tau and joint mixed UV residues from all-D raw scalar expansion",
     "ProperTauUVRecords" -> urProperRecords, "JointMixedUVRecords" -> urJointRecords, "JointTauIntegratedSectors"
     -> urJoint, "HardKRadialIntegral" -> HoldForm[Integrate[v ^ (-1 - 2 eps), {v, 1, Infinity}
    ] == 1 / (2 eps)], "FactoredTraceJointUVPoleResidue" -> urPole, "ProperTauUVPoleZeroAfterFactoringOneTraceDMinus4"
     -> True, "ProperTauFiniteEvanescentRationalTermsRetained" -> True, "FullStaticLeadingGamma33EndpointAuditComplete"
     -> False, "Checks" -> urChecks, "CompleteFourLoopMatching" -> False|>;

urResultPath = FileNameJoin[{urOut, "trace_33_uv_residue.wl"}];

(* Exports: computed records *)

Put[urResult, urResultPath];

Export[FileNameJoin[{urOut, "trace_33_uv_residue_checks.json"}], <|"AllPassed" -> And @@ Values[
    urChecks], "Checks" -> urChecks  |>, "RawJSON"];

Print["Gamma33 direct UV residue checks: ", urChecks];
Print["Joint integrated sectors: ",
    urJoint];

If[!TrueQ[And @@ Values[urChecks]],
    Exit[3]
];
