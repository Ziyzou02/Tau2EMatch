(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Export only parameter-free coefficients already derived symbolically.
   Regulated kernels and poles remain in Wolfram Language. *)

ClearAll["Global`*"];

(* Calculation *)

ffRoot = Nest[DirectoryName, $InputFileName, 4];

ffOut = FileNameJoin[{ffRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

ffInput = FileNameJoin[{ffOut, "extended_rg.wl"}];

(* Imports: packages and retained inputs *)

ffData = Get[ffInput];

(* Calculation *)

ffValues = <|"BMHVHattedCurrentFiniteFeedback" -> ffData["EhatActualFiniteFeedbackCoefficient"
    ], "BMHVPhysicalSourceRGFiniteSchemeShift" -> ffData["KnownPhysicalSourceRGFiniteSchemeShift"
    ], "BMHVPartialRGFiniteSchemeShift" -> ffData["PartialFiniteSchemeShiftBeforeRank5SourceContact"
    ]|>;

ffRows =
    KeyValueMap[
        Function[{name, value},
            Module[{coeff0, coeff3},
                coeff0 = value /. Zeta[3] -> 0;
                coeff3 = Coefficient[value, Zeta[3]];
                {name, Numerator[coeff0], Denominator[coeff0], Numerator[coeff3], Denominator[
                    coeff3]}
            ]
        ],
        ffValues
    ];

ffChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "OnlyExactRationalAndZeta3" -> And @@ KeyValueMap[Together[#2 - (#2 /. Zeta[3] ->
     0) - Coefficient[#2, Zeta[3]] Zeta[3]] === 0&, ffValues], "NoMassScaleRegulatorOrExternalMomentumInConstants"
     -> FreeQ[Values[ffValues], M | m | muScale | lm | eps | D | gammaSP | etaSP | CSP | CE | eOS
    ], "ExactIntegerRationalExport" -> And @@ (IntegerQ /@ Flatten[ffRows[[All, 2 ;; 5]]])|>;

ffResultPath = FileNameJoin[{ffOut, "finite_feedback_coefficients.wl"}];

(* Exports: computed records *)

Put[<|"Definitions" -> ffValues, "Checks" -> ffChecks, "CompleteFourLoopMatching" -> False|>,
     ffResultPath];

Export[FileNameJoin[{ffOut, "finite_feedback_input.tsv"}], ffRows, "TSV"];

Export[FileNameJoin[{ffOut, "finite_feedback_coefficient_checks.json"}], <|"AllPassed" -> And
     @@ Values[ffChecks], "Checks" -> ffChecks,     "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Finite feedback exact coefficients: ", ffValues];

If[!And @@ Values[ffChecks],
    Exit[2]
];
