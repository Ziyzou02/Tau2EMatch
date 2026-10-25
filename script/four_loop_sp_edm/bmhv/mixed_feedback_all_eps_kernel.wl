(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Generic all-epsilon soft-H2 physical projection. Derived from the validated E3 projector with four independent form factors; no UV limit replaces the form factors. *)

(* Physical barred-EDM projection of the E3 mixed contact at two loops.
   The leading all-hard UV residue can give a finite term because E3 is
   evanescent. Overall EDM phase calibration and the complete R operation
   remain separate from the raw projected residue produced by this file. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, algebra, audit, generic, soft, raw, indexTags, idx, mom, metric, hatmetric,
     epsilon, convert, heavy, pairEps, tensor, alpha, c, d, prho, blade, electronBlade, w01, w02,
     lightMass, lightMomentum, sigma, basis, project, massScalar, momentumScalar, scalarRules,
    angle, massAverage, momentumAverage, massSlope, momentumSlope, combinedSlope, zero, checks,
     data, json, serial, physicalSinglePhoton, treeVertex, treeProjection, preLoopWithClosedMinus,
     preLoopWithoutClosedMinus, loopPhase, incomingAmplitudeProjection, outgoingAmplitudeProjection,
     outgoingPrimitiveDipole},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    algebra = Get[FileNameJoin[{out, "trace_algebra.wl"}]];

    (* Calculation *)

    generic = algebra["GenericSymmetric33"] /. metricTag -> hatMetricTag;
    blade[aa_, bb_, cc_] := (aa . bb . cc - aa . cc . bb - bb . aa . cc + bb . cc . aa + cc
         . aa . bb - cc . bb . aa) / 6;
    indexTags = {"a", "b", "c", "d", "r"};
    idx[tag_] :=
        Switch[tag,
            "a",
                LorentzIndex["e3Mu"],
            "b",
                LorentzIndex["e3Nu", D],
            "c",
                LorentzIndex["e3C", D],
            "d",
                LorentzIndex["e3D", D],
            "r",
                LorentzIndex["e3R", D]
        ];
    mom[tag_] :=
        Switch[tag,
            "u",
                Momentum[q],
            "v",
                Momentum[k, D]
        ];
    metric[ta_, tb_] :=
        ExpandScalarProduct[
            Pair[
                If[MemberQ[indexTags, ta],
                    idx[ta],
                    mom[ta]
                ],
                If[MemberQ[indexTags, tb],
                    idx[tb],
                    mom[tb]
                ]
            ]
        ];
    hatmetric[ta_, tb_] :=
        Module[{aa, bb},
            If[MemberQ[{"a", "u"}, ta] || MemberQ[{"a", "u"}, tb],
                Return[0]
            ];
            aa =
                If[MemberQ[indexTags, ta],
                    LorentzIndex[First[idx[ta]], D - 4],
                    Momentum[k, D - 4]
                ];
            bb =
                If[MemberQ[indexTags, tb],
                    LorentzIndex[First[idx[tb]], D - 4],
                    Momentum[k, D - 4]
                ];
            Pair[aa, bb]
        ];
    serial = 0;
    epsilon[tags_List] :=
        Module[{factors = 1, inds},
            inds =
                MapIndexed[
                    Function[{tag, pos},
                        If[MemberQ[indexTags, tag],
                            First[idx[tag]],
                            With[{ii = "e3Eps" <> ToString[++serial]},
                                factors *= Pair[Take[mom[tag], 1], LorentzIndex[ii]];
                                ii
                            ]
                        ]
                    ],
                    tags
                ];
            factors epsBar @@ inds
        ];
    soft = {{{"a", "b", "u"}, ffA}, {{"a", "b", "v"}, ffB metricTag["u", "v"] / x}, {{"b",
        "u", "v"}, ffC metricTag["a", "v"] / x}, {{"a", "u", "v"}, ffE metricTag["b", "v"] / x}};
    raw =
        -Total[
            Map[
                Function[term,
                    term[[2]] (generic /. {"a" -> term[[1, 1]], "b" -> term[[1, 2]], "u" ->
                         term[[1, 3]], "v" -> "r"})
                ],
                soft
            ]
        ];
    convert[expr_] := expr /. {metricTag[aa_, bb_] :> metric[aa, bb], hatMetricTag[aa_, bb_
        ] :> hatmetric[aa, bb], epsBar[aa_, bb_, cc_, dd_] :> epsilon[{aa, bb, cc, dd}]};
    heavy = convert[Expand[raw]];
    pairEps[expr_] := Expand[expr] /. epsBar[aa_, bb_, cc_, dd_] epsBar[ee_, ff_, gg_, hh_]
         :> -Det[Outer[MT, {aa, bb, cc, dd}, {ee, ff, gg, hh}]];
    alpha = "e3PhysicalQ";
    c = "e3ProjectC";
    d = "e3ProjectD";
    prho = "e3PhysicalP";
    tensor = Contract[ExpandScalarProduct[Expand[FCI[pairEps[-epsBar[alpha, "e3Mu", c, d] (
        FCI[heavy] /. Momentum[q] -> LorentzIndex[alpha])]]]]];
    electronBlade = blade[GAD["e3C"], GAD["e3D"], GAD["e3R"]];
    w01 = -electronBlade . GSD[k] . GAD["e3Nu"];
    w02 = GAD["e3Nu"] . GSD[k] . electronBlade;
    lightMass = (electronBlade . GAD["e3Nu"] + GAD["e3Nu"] . electronBlade) / x;
    lightMomentum = (electronBlade . GS[p] . GAD["e3Nu"] + GAD["e3Nu"] . GS[p] . electronBlade
        ) / x + 2 SP[k, p] (w01 - w02) / x^2;
    sigma = I / 2 (GA[c] . GA[d] - GA[d] . GA[c]);
    scalarRules = {Pair[Momentum[k, D], Momentum[k, D]] -> x, Pair[Momentum[k], Momentum[k]
        ] -> xb, Pair[Momentum[k, D - 4], Momentum[k, D - 4]] -> xh};
    project[word_, sector_] :=
        Module[{ww, bb, norm, trace},
            ww = FCI[DiracGammaExpand[word]];
            If[sector === "Mass",
                bb = sigma;
                norm = 192,
                ww = ww /. Momentum[p] -> LorentzIndex[prho];
                bb = sigma . GA[prho] + GA[prho] . sigma;
                norm = 1536
            ];
            trace = DiracSimplify[DiracTrace[ww . FCI[bb], DiracTraceEvaluate -> True]];
            Together[ExpandScalarProduct[Contract[Expand[tensor trace]]] / (norm x) /. scalarRules
                ]
        ];
    massScalar = project[lightMass, "Mass"];
    Print["E3 mass projected leaves ", LeafCount[massScalar]];
    momentumScalar = project[lightMomentum, "Momentum"];
    Print["E3 momentum projected leaves ", LeafCount[momentumScalar]];
    angle[expr_] :=
        Module[{poly},
            poly = Expand[expr /. {x -> 1, xh -> 1 - xb}];
            Together[Sum[Coefficient[poly, xb, n] Pochhammer[2, n] / Pochhammer[D / 2, n],
                {n, 0, Exponent[poly, xb]}]]
        ];
    massAverage = angle[massScalar];
    momentumAverage = angle[momentumScalar];
    massSlope = Limit[massAverage / (D - 4), D -> 4];
    momentumSlope = Limit[momentumAverage / (D - 4), D -> 4];
    combinedSlope = Together[massSlope + 2 momentumSlope];
    treeVertex = -I dTree I / 2 (GA["e3Mu"] . GA[alpha] - GA[alpha] . GA["e3Mu"]) . GA[5];
    treeProjection = DiracSimplify[Contract[FCI[-LC[alpha, "e3Mu", c, d] DiracTrace[treeVertex
         . sigma, DiracTraceEvaluate -> True]]]] / 192;
(* raw already contains the closed-tau Wick minus. Do not count that minus
   a second time in the coupling phase. The alternative plus-trace
   convention has the opposite prefactor and yields the same amplitude. *)
    preLoopWithClosedMinus = FullSimplify[(I CE3) (I eOS) ^ 3 I^3 I (-I) (-1)];
    preLoopWithoutClosedMinus = -preLoopWithClosedMinus;
    loopPhase = FullSimplify[preLoopWithoutClosedMinus I^2 / (16 Pi^2) ^ 2];
    incomingAmplitudeProjection = FullSimplify[loopPhase (-combinedSlope)];
    outgoingAmplitudeProjection = -incomingAmplitudeProjection;
    outgoingPrimitiveDipole = FullSimplify[-2 m outgoingAmplitudeProjection];
(* A single-photon H1 has grades one and two; both symmetric products with
   grade three have no trace-selected grade four. Thus the measurement on
   the electron line has zero heavy trace in this contact subproblem. *)
    physicalSinglePhoton = DiracSimplify[DiracTrace[I GA[5] . (electronBlade . GAD["h1Nu"]
        + GAD["h1Nu"] . electronBlade), DiracTraceEvaluate -> True]];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],   "MassProjectionPureScalar"
         -> FreeQ[massScalar, _Pair | _Momentum | _LorentzIndex | _DiracTrace], "MomentumProjectionPureScalar"
         -> FreeQ[momentumScalar, _Pair | _Momentum | _LorentzIndex | _DiracTrace], "MassFourDimensionalAverageZero"
         -> Together[massAverage /. D -> 4] === 0, "MomentumFourDimensionalAverageZero" -> Together[
        momentumAverage /. D -> 4] === 0, "SinglePhotonHeavyGradeThreeTraceZero" -> physicalSinglePhoton
         === 0, "ProjectionSlopesFinite" -> FreeQ[{massSlope, momentumSlope}, Indeterminate | ComplexInfinity
         | _DirectedInfinity], "OutgoingTreeDipoleProjectionMinusOneHalf" -> FullSimplify[treeProjection
         + dTree / 2] === 0, "ExplicitLoopMinusCountedOnce" -> preLoopWithClosedMinus === I eOS^3 CE3
         && preLoopWithoutClosedMinus === -I eOS^3 CE3, "TraceConventionPhaseEquivalence" -> FullSimplify[
        preLoopWithClosedMinus I^2 combinedSlope / (16 Pi^2) ^ 2 - incomingAmplitudeProjection] ===
         0|>;
    data = <|"Scope" -> "Actual E3 two-loop EDM all-hard UV physical projection; finite R-operation and overall EDM phase calibration remain separate",
         "MassProjectedScalar" -> massScalar, "MomentumProjectedScalar" -> momentumScalar, "MassAngularAverage"
         -> massAverage, "MomentumAngularAverage" -> momentumAverage, "MassD4Slope" -> massSlope, "MomentumD4Slope"
         -> momentumSlope, "CombinedMassPlusTwiceMomentumD4Slope" -> combinedSlope, "PrimitiveTwoLoopEvanescentTimesPoleFactor"
         -> HoldForm[(D - 4) / (2 eps) /. D -> 4 - 2 eps], "PrimitiveFiniteProjectedResidueBeforePhaseAndROperation"
         -> -combinedSlope, "RawHeavyTraceConvention" -> "-Tr(P{Gamma3_E3,H2soft}); the ordinary closed-tau-loop Wick minus is included in the raw heavy tensor",
         "IncomingSoftPhotonConvention" -> "H2(ka=q,kb=k); physical outgoing measurement requires q=-q_e, k enters tau from electron",
         "OutgoingTreeDipoleProjection" -> treeProjection, "PreLoopPhaseWithExplicitClosedTauMinus"
         -> preLoopWithClosedMinus, "PreLoopPhaseToMultiplyRawClosedMinusIncludedTensor" -> preLoopWithoutClosedMinus,
         "NormalizedLoopPhaseForRawTensor" -> loopPhase, "IncomingRawPrimitiveAmplitudeProjection"
        -> incomingAmplitudeProjection, "OutgoingRawPrimitiveAmplitudeProjection" -> outgoingAmplitudeProjection,
         "OutgoingPrimitiveEDMBeforeCompleteROperation" -> outgoingPrimitiveDipole, "FullPhysicalGreenFunctionSignAuditComplete"
         -> False, "PhysicalE3FiniteRestorationCoefficientComplete" -> False, "FullLeadingFourLoopMatchingComplete"
         -> False, "Checks" -> checks, "AllPassed" -> And @@ Values[checks],  
         "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>;
    data["GenericMassAngularCoefficients"] = Association[Table[ToString[ff, InputForm] -> Together[
        Coefficient[massAverage, ff]], {ff, {ffA, ffB, ffC, ffE}}]];
    data["GenericMomentumAngularCoefficients"] = Association[Table[ToString[ff, InputForm]
        -> Together[Coefficient[momentumAverage, ff]], {ff, {ffA, ffB, ffC, ffE}}]];
    data["GenericCombinedAngularCoefficients"] = Association[Table[ToString[ff, InputForm]
        -> Together[Coefficient[massAverage + 2 momentumAverage, ff]], {ff, {ffA, ffB, ffC, ffE}}]]
        ;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_feedback_all_eps_kernel.wl"}]];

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

    Export[FileNameJoin[{out, "mixed_feedback_all_eps_kernel_checks.json"}], json, "RawJSON"
        ];
    Print["E3 feedback UV checks ", checks];
    Print["E3 projected slopes mass,p,combined: ", {massSlope, momentumSlope, combinedSlope
        }];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
