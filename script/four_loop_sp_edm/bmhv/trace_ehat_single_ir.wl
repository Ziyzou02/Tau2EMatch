(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Integrate the residual tau cograph of each single-soft photon endpoint.
   This distinguishes a nonzero local overlap from a scaleless/zero quotient
   before assigning the massless p-block pole to an E3 R* forest. *)

ClearAll["Global`*"];

siRoot = Nest[DirectoryName, $InputFileName, 4];
siOut = FileNameJoin[{siRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

siInput = FileNameJoin[{siOut, "trace_ehat_pblock_scalar.wl"}];

(* Imports: packages and retained inputs *)

siData = Get[siInput];

(* Calculation *)

siSectors = Append[siData["AveragedSectorsMassless"], "Combined" -> Together[siData["AveragedSectorsMassless"
    ]["Mass"] + 2 siData["AveragedSectorsMassless"]["Momentum"]]];

siMatrix = {{1, ak, bk}, {ak, aa, ab}, {bk, ab, bb}};

siDot[a_List, b_List] :=
    Expand[a . siMatrix . b];

siRules[k_List] :=
    With[{other = {1, 0, 0} - k, l = {0, 0, 1}},
        {xx -> siDot[k, k], xy -> siDot[k, other], xl -> siDot[k, l], yy -> siDot[other, other
            ], yl -> siDot[other, l], ll -> siDot[l, l]}
    ];

siLeading[expr_] :=
    Module[{r = Together[expr], num, den, n, m},
        {num, den} = {Numerator[r], Denominator[r]};
        n = Exponent[num, lam, Min];
        m = Exponent[den, lam, Min];
        If[n - m =!= -4,
            Print["Unexpected single-soft photon power ", n - m];
            Abort[]
        ];
        Together[Coefficient[num, lam, n] / Coefficient[den, lam, m]]
    ];

siScalar["K", "K"] = 1;
siScalar["K", "L"] = bk;
siScalar["L", "K"] = bk;
siScalar["L", "L"
    ] = bb;

siPairings[{}] = 1;

siPairings[labels_List] := siPairings[labels] =
    If[OddQ[Length[labels]],
        0,
        Total[Table[siScalar[First[labels], labels[[j]]] siPairings[Delete[Rest[labels], j
            - 1]], {j, 2, Length[labels]}]]
    ];

siAngularMoment[u_, v_] :=
    If[OddQ[u + v],
        0,
        siPairings[Join[ConstantArray["K", u], ConstantArray["L", v]]] / Product[D + 2 j, {
            j, 0, (u + v) / 2 - 1}]
    ];

siAngle[expr_] :=
    Module[{r = Together[expr /. aa -> 1], nr, den},
        den = Denominator[r];
        If[!FreeQ[den, ak | ab],
            Print["Nonpolynomial photon angular denominator"];
            Abort[]
        ];
        nr = CoefficientRules[Numerator[r], {ak, ab}];
        Together[Total[Last[#] siAngularMoment @@ First[#]& /@ nr] / den]
    ];

siZ = {z1, z2};

siBubble[a_, b_] :=
    If[a <= 0 || b <= 0,
        0,
        Gamma[a + b - 2 + eps] Gamma[2 - eps - a] Gamma[2 - eps - b] / (Gamma[a] Gamma[b] Gamma[
            4 - 2 eps - a - b])
    ];

siGammaShift[arg_] :=
    Module[{integer = arg /. eps -> 0, slope = Coefficient[arg, eps]},
        If[integer >= 1,
            Gamma[1 + slope eps] Pochhammer[1 + slope eps, integer - 1],
            Gamma[1 + slope eps] / Pochhammer[integer + slope eps, 1 - integer]
        ]
    ];

siTauIntegral[expr_] :=
    Module[{r = Together[expr /. {bb -> z1, bk -> (z2 - z1 - 1) / 2}], nr, dr, gammaSum, base
        },
        nr = CoefficientRules[Numerator[r], siZ];
        dr = CoefficientRules[Denominator[r], siZ];
        If[Length[dr] =!= 1,
            Print["Nonmonomial tau bubble denominator"];
            Abort[]
        ];
        gammaSum = Total[Last[#] / Last[First[dr]] Apply[siBubble, First[First[dr]] - First[
            #]]& /@ nr] /. D -> 4 - 2 eps;
        base = Gamma[1 + eps] Gamma[1 - eps] ^ 2 / Gamma[1 - 2 eps];
        FullSimplify[FunctionExpand[(gammaSum /. Gamma[arg_] :> siGammaShift[arg]) / base]]
             base
    ];

siRecords =
    Flatten[
        Table[
            With[{
                leading =
                    siLeading[
                        siSectors[sector] /.
                            siRules[
                                Which[
                                    corner === "k1",
                                        {0, lam, 0},
                                    True,
                                        {1, -lam, 0}
                                ]
                            ]
                    ]
            },
                With[{angular = siAngle[leading]},
                    <|"SoftPhoton" -> corner, "Sector" -> sector, "LeadingPhotonScalar" ->
                        leading, "PhotonAngularAverage" -> angular, "ResidualTauBubbleIntegralExact" -> siTauIntegral[
                        angular]|>
                ]
            ],
            {corner, {"k1", "k2"}},
            {sector, Keys[siSectors]}
        ],
        1
    ];

siZero = And @@ (# === 0& /@ (#["ResidualTauBubbleIntegralExact"]& /@ siRecords));

siChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualMasslessProjectionInputAudited"
     -> And @@ Values[siData["Checks"]], "AllSixSinglePhotonMassMomentumCombinedCographsIntegrated"
     -> Length[siRecords] === 6, "ResidualTauCographsContainNoLoopIntegral" -> FreeQ[siRecords,
     _Integrate | _siBubble | _Pochhammer]|>;

siResult = <|"Scope" -> "Exact finite-K single-soft-photon leading cograph angular and tau integrations before R* overlap assignment",
     "Records" -> siRecords, "AllResidualTauCographsZero" -> siZero, "DoubleSoftOverlapsMustStillBeHandled"
     -> True, "RStarSubtractionComputed" -> False, "CompleteFourLoopMatching" -> False, "Checks"
     -> siChecks|>;

siResultPath = FileNameJoin[{siOut, "trace_ehat_single_ir.wl"}];

(* Exports: computed records *)

Put[siResult, siResultPath
    ];

Export[FileNameJoin[{siOut, "trace_ehat_single_ir_checks.json"}], <|"AllPassed" -> And @@ Values[
    siChecks], "Checks" -> siChecks, "AllResidualTauCographsZero" -> siZero  |>, "RawJSON"];

Print["Single-soft photon exact tau cographs: ", {#["SoftPhoton"], #["Sector"], #["ResidualTauBubbleIntegralExact"
    ]}& /@ siRecords];

If[!And @@ Values[siChecks],
    Exit[3]
];
