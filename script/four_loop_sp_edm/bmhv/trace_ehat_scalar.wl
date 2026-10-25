(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Exact global O(D) average and six-denominator conversion of raw Ehat.
   Scalar masters are not evaluated here. Both mass and physical-p jets remain. *)

ClearAll["Global`*"];

(* Calculation *)

esRoot = Nest[DirectoryName, $InputFileName, 4];

esOut = FileNameJoin[{esRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

esRawPath = FileNameJoin[{esOut, "trace_ehat_raw_projected.wl"}];

esMom3Path = FileNameJoin[{esOut, "three_momentum_rotations.wl"}];

esMom4Path = FileNameJoin[{esOut, "fourth_rotation_moments.wl"}];

If[!FileExistsQ[esRawPath],
    Print["Actual raw Ehat projection output is required."];
    Exit[2]
];

(* Imports: packages and retained inputs *)

esRaw = Get[esRawPath];
esMom3 = Get[esMom3Path];
esMom4 = Get[esMom4Path];

(* Calculation *)

esMoments = Join[esMom3["MomentsThroughDegreeThree"], esMom4["DegreeFourMoments"]];

esLookup = Association[ToString[#["BarredGramPowers"], InputForm] -> #["Average"]& /@ esMoments
    ];

esBarVars = esRaw["BarredGramVariables"];
esFullVars = esRaw["FullGramVariables"];

esAverage[expr_] :=
    Module[{rational, num, den, monomials},
        rational = Together[expr];
        {num, den} = {Numerator[rational], Denominator[rational]};
        If[!FreeQ[den, Alternatives @@ esBarVars],
            Print["Unexpected barred Gram denominator."];
            Abort[]
        ];
        monomials = CoefficientRules[num, esBarVars];
        If[!And @@ (KeyExistsQ[esLookup, ToString[First[#], InputForm]]& /@ monomials),
            Print["Missing rotation moment."];
            Abort[]
        ];
        Together[Total[Last[#] esLookup[ToString[First[#], InputForm]]& /@ monomials] / den
            ]
    ];

esAverages = Association[KeyValueMap[#1 -> esAverage[#2]&, esRaw["ProjectedSectors"]]];

esAverageTotal = Together[esAverages["Mass"] + 2 esAverages["Momentum"]];

esZ = Array[z, 6];

esRules = {xx -> esZ[[1]], yy -> esZ[[2]], xy -> (esZ[[3]] - esZ[[1]] - esZ[[2]]) / 2, ll ->
     esZ[[4]] + M^2, xl -> (esZ[[5]] - esZ[[4]] - esZ[[1]]) / 2, yl -> (esZ[[6]] - esZ[[5]] + esZ
    [[1]] - esZ[[3]]) / 2};

esConvert[expr_] :=
    Module[{r, numerator, denominator},
        r = Together[expr /. esRules];
        denominator = CoefficientRules[Expand[Denominator[r]], esZ];
        numerator = CoefficientRules[Expand[Numerator[r]], esZ];
        If[Length[denominator] =!= 1,
            Print["Nonmonomial vacuum denominator."];
            Abort[]
        ];
        Total[(Last[#] / Last[First[denominator]]) EhatIntegral[First[First[denominator]] -
             First[#]]& /@ numerator]
    ];

esInverse[expr_] :=
    expr /. EhatIntegral[indices_List] :> Times @@ MapThread[Power, {esZ, -indices}];

esVacuum = Association[KeyValueMap[#1 -> esConvert[#2]&, esAverages]];

esCalls = DeleteDuplicates[Cases[Total[Values[esVacuum]], _EhatIntegral, Infinity]];

esReconstruction = Association[KeyValueMap[#1 -> Together[esInverse[esVacuum[#1]] - (#2 /.
    esRules)] === 0&, esAverages]];

esMassDimension =
    And @@
        Flatten[
            Table[
                With[{coefficient = Coefficient[esVacuum[sector], integral], dimension = 2
                    Total[integral[[1]]] - 12},
                    Together[M D[coefficient, M] - dimension coefficient] === 0
                ],
                {sector, Keys[esVacuum]},
                {integral, esCalls}
            ]
        ];

esChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All210GlobalMomentsAvailable"
     -> Length[esMoments] === 210,  "RawD4ProjectionZero" -> esRaw["LiteralD4Zero"], "GlobalDAverageAtD4Zero" -> Together[
    esAverageTotal /. D -> 4] === 0, "BothSixDenominatorInverseReconstructions" -> And @@ Values[
    esReconstruction], "HomogeneousIntegrandMassDimensionMinus12" -> esMassDimension, "BothLightJetsRetained"
     -> Sort[Keys[esVacuum]] === {"Mass", "Momentum"}|>;

esResult = <|"Scope" -> "Exact allD raw Ehat three-loop physical projection, global rotation and scalar vacuum conversion before IBP and R subtraction",
     "AveragedSectors" -> esAverages, "AveragedMassPlusTwiceMomentum" -> esAverageTotal, "VacuumSectors"
     -> esVacuum, "VacuumIntegralIndices" -> (First /@ esCalls), "DenominatorOrder" -> {"k1^2",
     "k2^2", "(k1+k2)^2", "ell^2-M^2", "(ell+k1)^2-M^2", "(ell+k1+k2)^2-M^2"}, "PhotonPropagatorAtEhatPort"
     -> "Canceled by Maxwell vector Ward identity; K^2 powers may still arise from open-electron propagators",
     "TotalMeasureMassPower" -> "3D-12=-6eps; restore M^(-6eps) and normalized measure only after exact IBP",
     "ReconstructionChecks" -> esReconstruction, "Checks" -> esChecks, "RSubtractedMatrixComputed"
     -> False, "CompleteFourLoopMatching" -> False|>;

(* Exports: computed records *)

Put[esResult, FileNameJoin[{esOut, "trace_ehat_scalar_results.wl"}]];

Export[FileNameJoin[{esOut, "trace_ehat_scalar_checks.json"}], <|"AllPassed" -> And @@ Values[
    esChecks], "Checks" -> esChecks,    "VacuumIntegralCount" -> Length[esCalls], "CompleteFourLoopMatching" -> False|>, "RawJSON"
    ];

Print["Ehat global rotation/vacuum stage: ", esChecks, "; indices=", Length[esCalls]];

If[!And @@ Values[esChecks],
    Exit[3]
];
