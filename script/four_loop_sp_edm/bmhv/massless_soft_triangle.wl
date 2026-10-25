(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* All-epsilon soft-photon gamma5-free H2 form factors at M=0.
   Reuse only the independently derived parameter numerator, not a closed
   gamma5 trace or an EDM matching coefficient. Endpoint continuation is
   performed in the exact Beta functions before expanding eps. *)

ClearAll["Global`*"];

(* Calculation *)

mtRoot = Nest[DirectoryName, $InputFileName, 4];

mtOut = FileNameJoin[{mtRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

mtInput = FileNameJoin[{mtOut, "mixed_feedback_all_eps.wl"}];

(* Imports: packages and retained inputs *)

mtData = Get[mtInput];

(* Calculation *)

mtPieces = mtData["SoftH2ParameterTermsLabelPowerCoefficient"];

(* That audited EDM kernel legitimately omits ffE because its E3 projection
   coefficient is zero. Derive ffE anew from both gamma5-free raw triangles
   rather than filling it by its Ward relation. *)

mtOldInput = FileNameJoin[{DirectoryName[mtOut], "rank3_22_subloops.wl"}];

(* Imports: packages and retained inputs *)

mtOld = Get[mtOldInput];

(* Calculation *)

mtEPolynomials =
    Table[
        Module[{term, v, poly},
            term = First[Select[mtOld["RotationalAverageNumerators"][[order]], First[#] ===
                 {"a", "ka", "kb"}&]];
            v = (term[[2]] /. {rr2 -> 0, D -> 4 - 2 eps}) /. {M -> 0, sa -> 0, sb -> s, kab
                 -> eta tq, metricTag["b", "ka"] -> eta qb, metricTag["b", "kb"] -> kbIndex};
            poly = Expand[-s (v /. eta -> 0) / kbIndex];
            If[order === 2,
                poly = Expand[poly /. z -> 1 - y - z]
            ];
            Expand[Integrate[poly, {y, 0, 1 - z}] /. s -> -1]
        ],
        {order, 2}
    ];

mtNames = {"ffA", "ffB", "ffC", "ffE"};

mtIntegrals =
    Map[
        Function[row,
            Module[{poly, n},
                n = row[[2]];
                poly = Expand[row[[3]] /. {M -> 0, s -> -1}];
                {row[[1]], Total[Table[Coefficient[poly, z, j] Beta[j + 1 - eps - n, 1 - eps
                     - n], {j, 0, Exponent[poly, z]}]]}
            ]
        ],
        mtPieces
    ];

mtIntegrals = Join[mtIntegrals, Table[{"ffE", Total[Table[Coefficient[poly, z, j] Beta[j -
    eps, -eps], {j, 0, Exponent[poly, z]}]]}, {poly, mtEPolynomials}]];

mtSums = GroupBy[mtIntegrals, First -> Last, Total];

mtShift[arg_] :=
    Module[{integer = arg /. eps -> 0, slope = Coefficient[arg, eps]},
        If[integer >= 1,
            Gamma[1 + slope eps] Pochhammer[1 + slope eps, integer - 1],
            Gamma[1 + slope eps] / Pochhammer[integer + slope eps, 1 - integer]
        ]
    ];

mtRules = Gamma[arg_] /;
PolynomialQ[arg, eps] && Exponent[arg, eps] <= 1 && IntegerQ[arg /.
     eps -> 0] :> mtShift[arg];

mtUniversal = Exp[EulerGamma eps] Gamma[1 + eps] Gamma[1 - eps] ^ 2 / Gamma[2 - 2 eps];

mtRationals = Association @ Table[name -> Cancel[((mtSums[name] /. Beta[a_, b_] :> Gamma[a]
     Gamma[b] / Gamma[a + b]) /. mtRules) * ((Gamma[2 - 2 eps] / Gamma[1 - eps] ^ 2) /. mtRules
    )], {name, mtNames}];

mtExact = Map[mtUniversal #&, mtRationals];

mtSeries = Map[FullSimplify[Normal[Series[#, {eps, 0, 2}]]]&, mtExact];

mtFirst = Map[Coefficient[#, eps, 1]&, mtSeries];

mtD4 = Map[# /. eps -> 0&, mtSeries];

mtChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "BothPhotonOrdersRetained" -> Length[mtPieces] >= 8, "AllFourFormFactorsComputed"
     -> Sort[Keys[mtRationals]] === Sort[mtNames], "OnlyUniversalGammaFactorRemains" -> FreeQ[Values[
    mtRationals], _Gamma | _Beta | _Pochhammer], "FourDimensionalSoftTensorReproduced" -> Values[
    mtD4] === {2, -1, -1, 2}, "FullInternalPhotonWardRelation" -> Together[mtRationals["ffE"] -
     mtRationals["ffA"]] === 0, "MasslessFormFactorsPoleFree" -> And @@ (FreeQ[#, Indeterminate
     | ComplexInfinity | _DirectedInfinity]& /@ Values[mtD4]), "NoEulerGammaInFiniteLaurentCoefficients"
     -> FreeQ[Values[mtSeries], EulerGamma]|>;

mtResult = <|"Scope" -> "All-epsilon massless soft-photon H2 gamma3 form factors; no closed gamma5 prescription imported",
     "TensorBasis" -> "Gamma[abq] A + Gamma[abk] (q.k/k^2) B + Gamma[bqk] (k^a/k^2) C + Gamma[aqk] (k^b/k^2) E",
     "CommonVirtualityFactor" -> HoldForm[(mu^2 / (-k^2 - I0)) ^ eps], "UniversalUnitVirtualityFactor"
     -> mtUniversal, "UnitVirtualityFormFactors" -> mtExact, "RationalMultipliers" -> mtRationals,
     "LaurentThroughEpsilonTwo" -> mtSeries, "EpsilonOne" -> mtFirst, "D4FormFactors" -> mtD4,
    "CompleteFourLoopMatching" -> False, "Checks" -> mtChecks|>;

mtResultPath = FileNameJoin[{mtOut, "massless_soft_triangle.wl"}];

(* Exports: computed records *)

Put[mtResult, mtResultPath
    ];

Export[FileNameJoin[{mtOut, "massless_soft_triangle_checks.json"}], <|"AllPassed" -> And @@
     Values[mtChecks], "Checks" -> mtChecks,    "CompleteFourLoopMatching" -> False|>,
     "RawJSON"];

Print["Massless soft form factors: ", mtRationals];
Print["Their eps1 terms: ", mtFirst];

Print["Massless soft checks: ", mtChecks];

If[!And @@ Values[mtChecks],
    Exit[2]
];
