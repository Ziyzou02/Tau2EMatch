(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Global barred-projector orientation average before the massless
   two-loop propagator block is integrated or epsilon-expanded. *)

ClearAll["Global`*"];

(* Calculation *)

csRoot = Nest[DirectoryName, $InputFileName, 4];

csOut = FileNameJoin[{csRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

csRawPath = FileNameJoin[{csOut, "trace_33_pblock_fast_projected.wl"}];

csMom3Path = FileNameJoin[{csOut, "three_momentum_rotations.wl"}];

csMom4Path = FileNameJoin[{csOut, "fourth_rotation_moments.wl"}];

(* Imports: packages and retained inputs *)

csRaw = Get[csRawPath];
csMom3 = Get[csMom3Path];
csMom4 = Get[csMom4Path];

(* Calculation *)

csMoments = Join[csMom3["MomentsThroughDegreeThree"], csMom4["DegreeFourMoments"]];

csLookup = Association[ToString[#["BarredGramPowers"], InputForm] -> #["Average"]& /@ csMoments
    ];

csBarVars = csRaw["BarredGramVariables"];
csFullVars = csRaw["FullGramVariables"];

csAverage[expr_] :=
    Module[{rational, num, den, monomials},
        rational = Together[expr];
        {num, den} = {Numerator[rational], Denominator[rational]};
        If[!FreeQ[den, Alternatives @@ csBarVars],
            Print["Unexpected barred Gram denominator"];
            Abort[]
        ];
        monomials = CoefficientRules[num, csBarVars];
        If[!And @@ (KeyExistsQ[csLookup, ToString[First[#], InputForm]]& /@ monomials),
            Print["Missing projector moment"];
            Abort[]
        ];
        Together[Total[Last[#] csLookup[ToString[First[#], InputForm]]& /@ monomials] / den
            ]
    ];

csAverages = Association[KeyValueMap[#1 -> csAverage[#2]&, csRaw["ProjectedSectors"]]];

csTotal = Together[csAverages["Mass"] + 2 csAverages["Momentum"]];

csZ = Array[z, 5];

(* K=k1+k2 and K^2=1. Five coordinates span the complete two-loop
   propagator scalar-product space, with no irreducible Gram denominator. *)

csRules = {xx -> csZ[[1]], yy -> csZ[[2]], xy -> (1 - csZ[[1]] - csZ[[2]]) / 2, ll -> csZ[[
    3]], xl -> (csZ[[5]] - csZ[[3]] - csZ[[1]]) / 2, yl -> (csZ[[4]] - csZ[[5]] + csZ[[1]] - 1)
     / 2};

csConvert[expr_] :=
    Module[{r, nr, dr},
        r = Together[expr /. csRules];
        nr = CoefficientRules[Expand[Numerator[r]], csZ];
        dr = CoefficientRules[Expand[Denominator[r]], csZ];
        If[Length[dr] =!= 1,
            Print["Nonmonomial p-family denominator"];
            Abort[]
        ];
        Total[Last[#] / Last[First[dr]] HV33PIntegral[First[First[dr]] - First[#]]& /@ nr]
    ];

csInverse[expr_] :=
    expr /. HV33PIntegral[indices_List] :> Times @@ MapThread[Power, {csZ, -indices}];

csFamily = Association[KeyValueMap[#1 -> csConvert[#2]&, csAverages]];

csInverseChecks = Association[KeyValueMap[#1 -> Together[csInverse[csFamily[#1]] - (#2 /. csRules
    )] === 0&, csAverages]];

csCalls = DeleteDuplicates[Cases[Total[Values[csFamily]], _HV33PIntegral, Infinity]];

csDimensionChecks = Association[KeyValueMap[#1 -> Together[(#2 /. Thread[csFullVars -> lam
    csFullVars]) - lam ^ -6 #2] === 0&, csAverages]];

csChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All210GlobalMomentsAvailable"
     -> Length[csMoments] === 210,  "LiteralRawD4Zero" -> csRaw["LiteralD4Zero"], "GlobalDAverageD4Zero" -> Together[csTotal
     /. D -> 4] === 0, "BothFiveCoordinateInverseReconstructions" -> And @@ Values[csInverseChecks
    ], "HomogeneousRawIntegrandDimensionMinus12" -> And @@ Values[csDimensionChecks], "BothMassAndPhysicalPJetsRetained"
     -> Sort[Keys[csFamily]] === {"Mass", "Momentum"}, "NoTensorOrBarredGramRemains" -> FreeQ[csFamily,
     Pair | Momentum | LorentzIndex | DiracGamma | epsBar] && FreeQ[csFamily, Alternatives @@ csBarVars
    ]|>;

csData = <|"Scope" -> "Actual all-D raw hard H2 Γ33 propagator angular block after global orientation average and exact scalar conversion",
     "AveragedSectors" -> csAverages, "AveragedMassPlusTwiceMomentum" -> csTotal, "PFamilySectors"
     -> csFamily, "IntegralIndices" -> (First /@ csCalls), "DenominatorOrder" -> {"k1^2", "(k1-K)^2",
     "ell^2", "(ell+K)^2", "(ell+k1)^2"}, "FixedExternalInvariant" -> HoldForm[K^2 == 1], "RawMomentumChange"
     -> "k2=K-k1, unit absolute Jacobian", "MassDimensionAndEuclideanNormalization" -> "Integrand dimension -12, two normalized D-loop measures give (K_E^2)^(-2-2eps). For Minkowski K^2=1 basis coefficients and masters each have Wick signs; at K^2=-K_E^2 their integer signs cancel by homogeneity. The uniform Euclidean two-loop block is therefore reduced Gamma expression with no additional overall sign.",
     "InverseReconstructionChecks" -> csInverseChecks, "MassDimensionChecks" -> csDimensionChecks,
     "Checks" -> csChecks, "CompleteFourLoopMatching" -> False|>;

csResultPath = FileNameJoin[{csOut, "trace_33_pblock_fast_scalar.wl"}];

(* Exports: computed records *)

Put[csData, csResultPath
    ];

Export[FileNameJoin[{csOut, "trace_33_pblock_fast_scalar_checks.json"}], <|"AllPassed" -> And
     @@ Values[csChecks], "Checks" -> csChecks,    "IntegralCount" -> Length[csCalls], "CompleteFourLoopMatching" -> False
    |>, "RawJSON"];

Print["Γ33 p-block scalar checks: ", csChecks, "; integral count=", Length[csCalls]];

If[!And @@ Values[csChecks],
    Exit[3]
];
