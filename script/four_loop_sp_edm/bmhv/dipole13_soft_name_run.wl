(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual BARONLY source and physical barred electron projector. This pilot
   takes the eta^-4 ordinary-soft residue before trace scalarization. It
   retains barred Gram products for the subsequent exact O(D) averages. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, oldAmp, amp, id, sector, region, k1s, k2s, qs, ps, ms, mus, ds, es,
     sourceInput, x, scaled, linearTrace, traces, soft, sigma, pairEps, project, alpha, rho, c,
     d, basis, norm, zz, light, result, parts, r, expanded, groups, joined, tensor, scalar, i,
    checks, data, json, key, etaCoef, softTerms, traceMarkers, termFactors, etaFactors, independentFactors,
     fullTrace, fullContraction, contractionMethod, reference, referencePath, graphAudit, graphSource,
     electronTrace},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "optimized_projection.wl"}]];

    (* Calculation *)

    graphSource = FileNameJoin[{root, "script", "four_loop_sp_edm", "bmhv", "pair_graph_contract.wl"
        }];

    (* Imports: packages and retained inputs *)

    Get[graphSource];
    Get[FileNameJoin[{root, "script", "four_loop_sp_edm", "bmhv", "dipole13_soft_name_contract.wl"
        }]];

    (* Calculation *)

    contractionMethod =
        If[Environment["DIPOLE13_CONTRACTION"] === "fc",
            "CompleteFeynCalc",
            "DimensionAwarePairGraph"
        ];
    sourceInput = FileNameJoin[{root, "numer_out", "three_loop_tau_edm", "unintegrated_amplitudes.wl"
        }];

    (* Imports: packages and retained inputs *)

    oldAmp = Get[sourceInput];

    (* Calculation *)

    id = Environment["DIPOLE13_ID"];
    If[!StringQ[id] || id === "",
        id = "B-123"
    ];
    sector = Environment["DIPOLE13_SECTOR"];
    If[!MemberQ[{"Mass", "Momentum"}, sector],
        sector = "Mass"
    ];
    region = Environment["DIPOLE13_SOFT"];
    If[!MemberQ[{"k2", "k3"}, region],
        region = "k2"
    ];
    amp = SelectFirst[oldAmp, #["ID"] === id&];
    {k1s, k2s, qs, ps, ms, mus, ds, es} = {FourLoop`ThreeLoopEDMAmplitude`k1, FourLoop`ThreeLoopEDMAmplitude`k2,
         FourLoop`ThreeLoopEDMAmplitude`q, FourLoop`ThreeLoopEDMAmplitude`p, FourLoop`ThreeLoopEDMAmplitude`m,
         FourLoop`ThreeLoopEDMAmplitude`mu, FourLoop`ThreeLoopEDMAmplitude`dtau, FourLoop`ThreeLoopEDMAmplitude`ee
        };
    x = FCI[amp["Hard" <> sector]] /. {DiracGamma[LorentzIndex["edma", D], D] -> FCI[GA["edma"
        ]], DiracGamma[LorentzIndex["edmb", D], D] -> FCI[GA["edmb"]], DiracGamma[LorentzIndex[mus,
         D], D] -> FCI[GA[mus]]};
    x = x / (es^6 ds);
    scaled =
        DiracGammaExpand[
            ExpandScalarProduct[
                x /.
                    If[region === "k2",
                        k2s -> eta k2s,
                        k2s -> -k1s + eta k2s
                    ]
            ]
        ];
    scaled = scaled /. DiracGamma[Momentum[eta k2s, D], D] -> eta FCI[GSD[k2s]];
    scaled = scaled //. {Pair[Momentum[eta k2s, D], vv_] :> eta Pair[Momentum[k2s, D], vv],
         Pair[vv_, Momentum[eta k2s, D]] :> eta Pair[vv, Momentum[k2s, D]]};
    linearTrace[arg_] :=
        Module[{a = Expand[DotSimplify[arg, Expanding -> True]], ts, fs, nc},
            ts =
                If[Head[a] === Plus,
                    List @@ a,
                    {a}
                ];
            Total[
                Map[
                    Function[term,
                        fs =
                            If[Head[term] === Times,
                                List @@ term,
                                {term}
                            ];
                        nc = Select[fs, !FreeQ[#, _DiracGamma]&];
                        If[nc === {},
                            4 term,
                            (term / (Times @@ nc)) DiracTrace[Times @@ nc]
                        ]
                    ],
                    ts
                ]
            ]
        ];
    scaled = scaled /. DiracTrace[arg_] :> linearTrace[arg];
    scaled = scaled /. tr_DiracTrace /;
    OddQ[Length[Cases[tr, _DiracGamma, Infinity]]] :> 0
        ;
    traces = DeleteDuplicates[Cases[scaled, _DiracTrace, Infinity]];
    If[!FreeQ[traces, eta],
        Print["eta remained inside heavy trace: ", Take[Select[traces, !FreeQ[#, eta]&], UpTo[
            2]]];
        Exit[2]
    ];
    traceMarkers = Table[Unique["frozenTau"], {Length[traces]}];
    scaled = Expand[DotSimplify[scaled /. Thread[traces -> traceMarkers], Expanding -> True
        ]];
    softTerms =
        If[Head[scaled] === Plus,
            List @@ scaled,
            {scaled}
        ];
    Print["Soft expansion terms ", Length[softTerms], "; heavy traces ", Length[traces]];
    etaCoef[expr_] := etaCoef[expr] = Coefficient[Normal[Series[eta^6 expr, {eta, 0, 2}]],
        eta, 2];
    soft =
        Total[
                Map[
                    Function[term,
                        termFactors =
                            If[Head[term] === Times,
                                List @@ term,
                                {term}
                            ];
                        etaFactors = Select[termFactors, !FreeQ[#, eta]&];
                        independentFactors = Select[termFactors, FreeQ[#, eta]&];
                        etaCoef[Times @@ etaFactors] Times @@ independentFactors
                    ],
                    softTerms
                ]
            ] /. Thread[traceMarkers -> traces];
    soft = Expand[soft];
    Print["Soft tensor ", id, " ", sector, " ", region, " leaves ", LeafCount[soft]];
    sigma[aa_, bb_] := I / 2 (GA[aa] . GA[bb] - GA[bb] . GA[aa]);
    pairEps[expr_] := expr /. FourLoop`ThreeLoopEDMAmplitude`EpsD[aa_, bb_, cc_, dd_] FourLoop`ThreeLoopEDMAmplitude`EpsD[
        ee_, ff_, gg_, hh_] :> -Det[Outer[MT, {aa, bb, cc, dd}, {ee, ff, gg, hh}]];
    {alpha, rho, c, d} = {"hv13q", "hv13p", "hv13c", "hv13d"};
    x = FCI[DiracGammaExpand[ExpandScalarProduct[soft]]] /. Momentum[qs, D] -> LorentzIndex[
        alpha];
    If[sector === "Mass",
        x = x / ms;
        basis = sigma[c, d];
        norm = 192,
        x = x /. Momentum[ps, D] -> LorentzIndex[rho];
        basis = sigma[c, d] . GA[rho] + GA[rho] . sigma[c, d];
        norm = 1536
    ];
    traces = DeleteDuplicates[Cases[x, _DiracTrace, Infinity]];
    zz = Table[Unique["tauSoft"], {Length[traces]}];
    x = DotSimplify[x /. Thread[traces -> zz], Expanding -> True];
    light = -FourLoop`ThreeLoopEDMAmplitude`EpsD[alpha, mus, c, d] DiracTrace[x . basis, DiracTraceEvaluate
         -> True] / norm;
    result = 0;
    fullTrace[tr_] := fullTrace[tr] = DiracSimplify[tr, DiracTraceEvaluate -> True];
    fullContraction[tr_, ten_] := fullContraction[tr, ten] =
        If[contractionMethod === "CompleteFeynCalc",
            Contract[Expand[fullTrace[tr] ten], FCI -> True, Factoring -> False],
            FourLoop`BMHVNameContract`ContractTensorInterface[fullTrace[tr], ten]
        ];
    Do[
        parts = Coefficient[light, zz[[i]]];
        r = Together[FCI[pairEps[parts]]];
        parts = Together[Contract[Numerator[r], FCI -> True, Factoring -> False] / Denominator[
            r]];
        expanded = Expand[Numerator[parts]];
        expanded =
            If[Head[expanded] === Plus,
                List @@ expanded,
                {expanded}
            ];
        groups =
            GroupBy[
                expanded,
                Function[term,
                    Times @@
                        Select[
                            If[Head[term] === Times,
                                List @@ term,
                                {term}
                            ],
                            !FreeQ[#, _LorentzIndex]&
                        ]
                ]
            ];
        joined =
            Total[
                KeyValueMap[
                    Function[{ten, terms},
                        Together[Total[terms] / ten] fullContraction[traces[[i]], ten]
                    ],
                    groups
                ]
            ];
        result += joined / Denominator[parts];
        If[Mod[i, 10] === 0,
            Print["Soft tau blocks ", i, "/", Length[traces]]
        ],
        {i, Length[traces]}
    ];
    result = Together[ExpandScalarProduct[result]];
    referencePath = FileNameJoin[{out, "dipole13_soft_B-213_mass_k2_reference_fc.wl"}];
    reference =
        If[id === "B-213" && sector === "Mass" && region === "k2",

            (* Imports: packages and retained inputs *)

            Get[referencePath]["RawPhysicalProjectedSoftResidue"],
            Missing["NotThisReference"]
        ];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "ExactCompleteFCReferenceWhenAvailable" -> MissingQ[reference
        ] || Together[result - reference] === 0, "SourceGammaIndicesBarred" -> FreeQ[x, LorentzIndex[
        "edma", D] | LorentzIndex["edmb", D]], "SoftExpansionOutsideHeavyTraces" -> FreeQ[traces, eta
        ], "ActualProjectedScalar" -> FreeQ[result, _DiracTrace | _DiracGamma | _LorentzIndex | _FourLoop`ThreeLoopEDMAmplitude`EpsD
        ], "PhysicalExternalKinematicsRemoved" -> FreeQ[result, qs | ps | ms], "BarGramProductsRetainedOrZeroResidue"
         -> result === 0 || !FreeQ[result, Momentum[_, 4] | Momentum[_]]|>;
    key = "dipole13_soft_name_" <> id <> "_" <> ToLowerCase[sector] <> "_" <> region;
    data = <|"Scope" -> "One actual BARONLY source representative, physical barred EDM projector, ordinary-soft eta^-4 residue before angular/tau integration",
         "ID" -> id, "Sector" -> sector, "Region" -> region, "RawPhysicalProjectedSoftResidue" -> result,
         "ContractionMethod" -> contractionMethod, "TauTraceBlockCount" -> Length[traces], "AllPassed"
         -> And @@ Values[checks], "Checks" -> checks, "AngularAverageComputed" -> False, "TauSoftResidueIntegrated"
         -> False, "FullOrdinarySoftFiniteConversionComputed" -> False,   "WolframVersion" -> $Version, "FeynCalcVersion"
        -> $FeynCalcVersion|>;
    Block[{$ContextPath = {"System`"}, $Context = "Global`"},

        (* Exports: computed records *)

        Put[data, FileNameJoin[{out, key <> ".wl"}]]
    ];

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{kk, vv},
                    kk ->
                        If[MemberQ[{"Checks" }, kk] || StringQ[vv] || BooleanQ[
                            vv] || IntegerQ[vv],
                            vv,
                            ToString[vv, InputForm]
                        ]
                ],
                KeyDrop[data, "RawPhysicalProjectedSoftResidue"]
            ];

    Export[FileNameJoin[{out, key <> "_checks.json"}], json, "RawJSON"];
    Print["Soft physical scalar leaves ", LeafCount[result], "; checks ", checks];
    If[!data["AllPassed"],
        Exit[3]
    ];
];
