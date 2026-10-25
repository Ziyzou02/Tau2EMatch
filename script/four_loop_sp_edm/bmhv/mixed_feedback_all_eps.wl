(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Complete all-epsilon E3 two-loop static EDM matrix element.
   Massive soft H2 is integrated first in its Feynman simplex, followed by
   the exact D-dimensional outer radial integral and one Beta integral.
   No IBP or numerical input is used. Proper mixed forests have zero static
   EDM matrix elements, established separately. *)

ClearAll["Global`*"];

Module[{root, out, oldOut, rotData, rotAudit, kernel, kernelAudit, regions, rot, deltas,
     records, softRules, selectLabel, softRecord, combine, pieces, scalarPieces, projectionCoefficients,
     radialTerms, gammaShift, gammaRules, gammaSum, rational, exactRaw, exactDipole, series, pole,
     finite, epsOne, massChecks, radialCount, checks, data, json},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    oldOut = DirectoryName[out];

    (* Imports: packages and retained inputs *)

    rotData = Get[FileNameJoin[{oldOut, "rank3_22_subloops.wl"}]];
    
    kernel = Get[FileNameJoin[{out, "mixed_feedback_all_eps_kernel.wl"}]];
    
    regions = Get[FileNameJoin[{out, "mixed_feedback_regions.wl"}]];

    (* Calculation *)

    rot = rotData["RotationalAverageNumerators"];
    deltas = rotData["ParameterDeltas"];
    projectionCoefficients = kernel["GenericCombinedAngularCoefficients"];
    softRules = {sa -> 0, sb -> s, kab -> eta tq, metricTag["a", "ka"] -> eta qa, metricTag[
        "b", "ka"] -> eta qb, metricTag["a", "kb"] -> kaIndex, metricTag["b", "kb"] -> kbIndex};
    selectLabel[blade_] :=
        Switch[blade,
            {"a", "b", "ka"},
                {"ffA", 1},
            {"a", "b", "kb"},
                {"ffB", s / tq},
            {"b", "ka", "kb"},
                {"ffC", s / kaIndex},
            {"a", "ka", "kb"},
                {"ffE", s / kbIndex}
        ];
    softRecord[term_, delta_, order_] :=
        Module[{u, v, dd, u0, u1, v0, v1, d0, d1, label, weight, terms},
            u = (Coefficient[term[[2]], rr2] /. D -> 4 - 2 eps) /. softRules;
            v = (term[[2]] /. {rr2 -> 0, D -> 4 - 2 eps}) /. softRules;
            dd = delta /. softRules;
            {u0, u1, v0, v1, d0, d1} = {u /. eta -> 0, D[u, eta] /. eta -> 0, v /. eta -> 0,
                 D[v, eta] /. eta -> 0, dd /. eta -> 0, D[dd, eta] /. eta -> 0};
            {label, weight} = selectLabel[term[[1]]];
            terms =
                If[MemberQ[term[[1]], "ka"],
                    {{0, 2 (1 - eps / 2) u0 / eps}, {1, -v0}},
                    {{0, 2 (1 - eps / 2) u1 / eps}, {1, -2 (1 - eps / 2) u0 d1 - v1}, {2, (
                        1 + eps) v0 d1}}
                ];
            If[order === 2,
                d0 = Together[d0 /. z -> 1 - y - z];
                terms = ({First[#], Last[#] /. z -> 1 - y - z}& /@ terms)
            ];
            If[Together[d0 - (M^2 - s z (1 - z))] =!= 0,
                Print["Soft denominator map failed: ", d0];
                Exit[3]
            ];
            Map[{label, First[#], Together[Integrate[Expand[weight Last[#]], {y, 0, 1 - z}]
                ]}&, terms]
        ];
    pieces = Flatten[Table[softRecord[term, deltas[[order]], order], {order, 2}, {term, rot
        [[order]]}], 2];
    pieces = Select[pieces, Last[#] =!= 0 && projectionCoefficients[First[#]] =!= 0&];
    scalarPieces = Map[{First[#], #[[2]], Expand[(Last[#] /. s -> -t) * (projectionCoefficients[
        First[#]] /. D -> 4 - 2 eps)]}&, pieces];
    massChecks = {};
    radialCount = 0;
    radialTerms =
        Flatten[
            Map[
                Function[rec,
                    Module[{n = rec[[2]], poly = rec[[3]]},
                        Table[
                            With[{coef = Coefficient[Coefficient[poly, t, p], z, j]},
                                If[coef === 0,
                                    0,
                                    AppendTo[massChecks, Exponent[coef, M] / 2 + p === n];
                                    radialCount++;
                                    (coef /. M -> 1) Gamma[p - eps] Gamma[2 eps + n - p] /
                                        (Gamma[2 - eps] Gamma[eps + n]) Beta[j + 1 + eps - p, 1 + eps - p]
                                ]
                            ],
                            {p, 0, Exponent[poly, t]},
                            {j, 0, Exponent[poly, z]}
                        ]
                    ]
                ],
                scalarPieces
            ]
        ];
    gammaSum = Total[radialTerms] Gamma[1 + eps];
    gammaShift[arg_] :=
        Module[{integer = arg /. eps -> 0, slope = Coefficient[arg, eps]},
            If[integer >= 1,
                Gamma[1 + slope eps] Pochhammer[1 + slope eps, integer - 1],
                Gamma[1 + slope eps] / Pochhammer[integer + slope eps, 1 - integer]
            ]
        ];
    gammaRules = Gamma[arg_] /;
    PolynomialQ[arg, eps] && Exponent[arg, eps] <= 1 && IntegerQ[
        arg /. eps -> 0] :> gammaShift[arg];
    gammaSum = gammaSum /. Beta[aa_, bb_] :> Gamma[aa] Gamma[bb] / Gamma[aa + bb];
    rational = Cancel[(gammaSum /. gammaRules) / Gamma[1 + eps] ^ 2];
    Print["All-eps E3 rational leaves ", LeafCount[rational], "; terms ", radialCount];
    exactRaw = Exp[2 EulerGamma eps] Gamma[1 + eps] ^ 2 (muScale^2 / M^2) ^ (2 eps) rational
        ;
(* Raw trace includes closed-tau minus; normalized two-loop phase is +i.
   Physical outgoing measurement is q=-q_e; tree projector is -d/2. *)
    exactDipole = 2 I exactRaw;
    series = FullSimplify[Normal[Series[exactDipole, {eps, 0, 1}]], Assumptions -> M > 0 &&
         muScale > 0];
    pole = FullSimplify[Limit[eps exactDipole, eps -> 0], Assumptions -> M > 0 && muScale >
         0];
    finite = FullSimplify[Limit[exactDipole, eps -> 0], Assumptions -> M > 0 && muScale > 0
        ];
    epsOne = FullSimplify[Coefficient[series, eps, 1], Assumptions -> M > 0 && muScale > 0]
        ;
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],    "ProperForestAndRegionAuditPassed" -> TrueQ[regions["AllPassed"
        ]], "AllRadialTermsMassHomogeneous" -> And @@ massChecks, "OnlyUniversalGammaSquareRemains"
         -> FreeQ[rational, _Gamma | _Beta | _Pochhammer], "NoPhysicalE3DipolePole" -> pole === 0,
        "ActualIntegratedFiniteMatchesIndependentUVResidue" -> finite === 24, "EpsilonOneRetainsScaleDependence"
         -> FullSimplify[muScale D[epsOne, muScale] - 96] === 0|>;
    data = <|"Scope" -> "Exact all-epsilon massive E3 two-loop static EDM matrix element, normalized by eOS^3*m*CE3/(16pi^2)^2",
         "SoftH2ParameterTermsLabelPowerCoefficient" -> pieces, "RadialGammaTermCount" -> radialCount,
         "ExactRawIncomingProjectedScalar" -> exactRaw, "ExactOutgoingDipoleCoefficient" -> exactDipole,
         "UniversalGammaSquareRational" -> rational, "Pole" -> pole, "Finite" -> finite, "EpsilonOne"
         -> epsOne, "LaurentThroughEpsilonOne" -> series, "PhysicalCouplingPrefactor" -> eOS^3 m CE3
         / (16 Pi^2) ^ 2, "E3TwoLoopAllEpsilonComputed" -> And @@ Values[checks], "CompleteSourceFourLoopForestsComputed"
         -> False, "FullLeadingFourLoopMatchingComplete" -> False, "Checks" -> checks, "AllPassed"
        -> And @@ Values[checks],  "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_feedback_all_eps.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks" }, key] || StringQ[value] || BooleanQ[
                            value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "mixed_feedback_all_eps_checks.json"}], json, "RawJSON"];
    Print["All-eps E3 checks ", checks];
    Print["E3 finite,eps1: ", {finite, epsOne}];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
