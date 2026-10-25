Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Complete linear-d QED current triangles in the tau-pair channel.
   Execute in a fresh -noinit kernel. No reference coefficient is used as input.
   PV normalization: each loop is i/(16 Pi^2) times the scalar PV expression.
   The ratio to the tree vertex is e_OS^2/(16 Pi^2) times the exported coefficient. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];

If[!DirectoryQ[out],
    CreateDirectory[out, CreateIntermediateDirectories -> True]
];

diagramFiles = Tau2EMatch`PortableIO`PresentationFileNames["one_loop_tau*.svg", FileNameJoin[{root, "figs", "feynman_diagrams"
    }]];


SPD[rMinus, rMinus] = M^2;
SPD[rPlus, rPlus] = M^2;

SPD[rMinus, rPlus] = s / 2 - M^2;

q = rMinus + rPlus;

sigma5[mu_, v_] :=
    I / 2 (GAD[mu] . GSD[v] - GSD[v] . GAD[mu]) . GA[5];

trace[mat_] :=
    Factor[ExpandScalarProduct[Contract[DiracSimplify[DiracTrace[DotSimplify[FCI[mat], Expanding
         -> True]], DiracTraceEvaluate -> True]]]];

spinLeft = GSD[rMinus] + M;
spinRight = GSD[rPlus] - M;

edm = sigma5[mu, q];

projector = I FVD[rMinus - rPlus, mu] GA[5];

gram = trace[spinLeft . edm . spinRight . projector];

Print["EDM projector Gram: ", gram];

nm = GSD[rMinus - ell] + M;
np = GSD[-rPlus - ell] + M;

numerators = <|"QV-0" -> GAD[rho] . nm . edm . np . GAD[rho], "QV-L" -> sigma5[rho, ell] .
    nm . GAD[mu] . np . GAD[rho], "QV-R" -> GAD[rho] . nm . GAD[mu] . np . sigma5[rho, -ell]|>;

den = FAD[{ell, lambda}, {ell - rMinus, M}, {ell + rPlus, M}];

longitudinalNumerator = GSD[ell] . nm . edm . np . GSD[ell];

longitudinalProjected = trace[spinLeft . longitudinalNumerator . spinRight . projector] / gram;

dMinus = SPD[ell, ell] - 2 SPD[ell, rMinus];

dPlus = SPD[ell, ell] + 2 SPD[ell, rPlus];

longitudinalDenCancelCheck = TrueQ[FullSimplify[longitudinalProjected - FCI[dMinus dPlus]]
    == 0];

longitudinalInternalChecks = Map[TrueQ[DiracSimplify[Contract[FVD[ell, rho] sigma5[rho, #]]
    ] == 0]&, {ell, -ell}];

longitudinalVertexPV = B0[0, lambda^2, lambda^2];

projected = Map[trace[spinLeft . # . spinRight . projector] / gram&, numerators];

(* Independent Feynman-parameter tensor average, before any PV reduction. *)

ab = s / 2 - M^2;

shiftRules = {Pair[Momentum[ell, D], Momentum[ell, D]] -> tt + 2 x ta - 2 y tb + M^2 (x^2 +
     y^2) - 2 x y ab, Pair[Momentum[ell, D], Momentum[rMinus, D]] -> ta + x M^2 - y ab, Pair[Momentum[
    ell, D], Momentum[rPlus, D]] -> tb + x ab - y M^2};

averageTerm[mon_] :=
    Module[{ea = Exponent[mon, ta], eb = Exponent[mon, tb], coeff},
        coeff = mon / (ta^ea tb^eb);
        Which[
            OddQ[ea + eb],
                0,
            ea == 0 && eb == 0,
                coeff,
            ea == 2 && eb == 0,
                coeff M^2 tt / D,
            ea == 0 && eb == 2,
                coeff M^2 tt / D,
            ea == 1 && eb == 1,
                coeff ab tt / D,
            True,
                Abort[]
        ]
    ];

paramAverage =
    Map[
        Function[f,
            Factor[Total[averageTerm /@ (List @@ Expand[f /. shiftRules])]]
        ],
        projected
    ];

paramK2 = Map[Coefficient[#, tt]&, paramAverage];

paramUV =
    Map[
        Function[f,
            FullSimplify[2 Integrate[f /. D -> 4, {x, 0, 1}, {y, 0, 1 - x}]]
        ],
        paramK2
    ];

(* Exports: computed records *)

Put[<|"TensorAverage" -> paramAverage, "K2" -> paramK2, "UV" -> paramUV|>, FileNameJoin[{out,
     "qed_vertex_parameter_audit.wl"}]];

Put[<|"Gram" -> gram, "ProjectedNumerators" -> projected, "Numerators" -> numerators, "Denominator"
     -> den|>, FileNameJoin[{out, "qed_projected_integrands.wl"
    }]];

Print["Projected numerators generated in symbolic D."];

(* Calculation *)

pv =
    Map[
        Function[n,
            Factor[TID[n den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        projected
    ];

routedScalar = Factor[TID[den, ell, ToPaVe -> True] / (I Pi^2)];

scalarRoutingCheck = TrueQ[FullSimplify[routedScalar - C0[M^2, M^2, s, M^2, lambda^2, M^2]]
     == 0];

(* Exports: computed records *)

Put[pv, FileNameJoin[{out, "qed_vertex_pv.wl"}]];

Print["Three triangle PV reductions completed."];

(* Calculation *)

uvPV =
    Map[
        Function[v,
            v /. {A0[m2_] :> m2 / Epsilon, B0[___] :> 1 / Epsilon, C0[___] -> 0}
        ],
        pv
    ];

uv =
    Map[
        Function[v,
            FullSimplify[Limit[Epsilon (v /. D -> 4 - 2 Epsilon), Epsilon -> 0]]
        ],
        uvPV
    ];

rational =
    Map[
        Function[v,
            FullSimplify[Limit[(v /. D -> 4 - 2 Epsilon) - Limit[Epsilon (v /. D -> 4 - 2 Epsilon
                ), Epsilon -> 0] / Epsilon, Epsilon -> 0]]
        ],
        uvPV
    ];

Print["Triangle UV residues: ", uv, "; sum = ", Total[Values[uv]]];

(* Preserve Abar/Bbar/C0 as the compact analytic basis. PaVeUVPart retains
   the D-dependent coefficients, producing the rational finite terms below. *)

finitePV = Map[(# /. D -> 4)&, pv];

finitePV = MapThread[#1 + #2&, {Values[finitePV], Values[rational]}];

finitePV = AssociationThread[Keys[pv], finitePV];

finitePV = finitePV /. {A0[x_] :> Abar[x], B0[z_, x_, y_] :> Bbar[z, x, y]};

finiteExplicitMu = FullSimplify[Total[Values[finitePV]] /. {Abar[t_] :> t (1 + Log[M^2 / t]
     + muLog), Bbar[t_, m0_, m1_] :> BbarAtM[t, m0, m1] + muLog}];

vertexMuLogCoefficient = FullSimplify[Coefficient[finiteExplicitMu, muLog]];

finiteExplicitMu = finiteExplicitMu /. muLog -> Log[mu^2 / M^2];

(* Exact-lambda independent parameter check at spacelike rational kinematics. *)

delta = M^2 (x + y) ^ 2 - s x y + (1 - x - y) lambda^2;

k0 = Map[(# /. tt -> 0)&, paramAverage];

k20 = Map[(# /. D -> 4)&, paramK2];

k21 =
    Map[
        Function[f,
            FullSimplify[Coefficient[Normal[Series[f /. D -> 4 - 2 Epsilon, {Epsilon, 0, 1}
                ]], Epsilon]]
        ],
        paramK2
    ];

parameterFinite = AssociationThread[Keys[numerators], MapThread[FullSimplify[-#1 / delta +
    #2 (-1 - 2 Log[delta / mu^2]) + 2 #3]&, {Values[k0 /. D -> 4], Values[k20], Values[k21]}]];

testPoint = {M -> 1, lambda -> 1, s -> -1, mu -> 2};

(* Exports: computed records *)

Put[<|"TensorAverage" -> paramAverage, "K2" -> paramK2, "UV" -> paramUV, "FiniteParameterIntegrands"
     -> parameterFinite|>, FileNameJoin[{out, "qed_vertex_parameter_audit.wl"}]];

(* Calculation *)

pvBasis = finitePV /. {Bbar[M^2, lambda^2, M^2] -> bOS, Bbar[s, M^2, M^2] -> bPair, C0[___]
     -> cTriangle};

coefficientStrings[f_] :=
    Map[ToString[#, InputForm]&, CoefficientList[f /. testPoint, {x, y}], {2}];

numericCheckInput =
    <|
        "Point" -> "M=1,lambda=1,s=-1,mu=2; Delta=(x+y)^2+x y+1-x-y",
        "K0" -> Map[coefficientStrings, k0 /. D -> 4],
        "K20" -> Map[coefficientStrings, k20],
        "K21" -> Map[coefficientStrings, k21],
        "PVCoefficients" ->
            Map[
                Function[f,
                    <|"bOS" -> ToString[Coefficient[f /. testPoint, bOS], InputForm], "bPair"
                         -> ToString[Coefficient[f /. testPoint, bPair], InputForm], "cTriangle" -> ToString[Coefficient[
                        f /. testPoint, cTriangle], InputForm], "Constant" -> ToString[(f /. {bOS -> 0, bPair -> 0,
                         cTriangle -> 0}) /. testPoint, InputForm]|>
                ],
                pvBasis
            ],
        "Measure" -> "dx dy on 0<=x<=1, 0<=y<=1-x; finite integrand=-K0/Delta+K20(-1-2ln(Delta/4))+2K21; C0=-int dxdy/Delta"

    |>;

(* Exports: computed records *)

Export[FileNameJoin[{out, "qed_finite_check_input.json"}], numericCheckInput, "RawJSON"];

(* Analytic Package-X scalar functions at the independent check point.
   N only evaluates analytic functions; numerical quadrature is done in Python. *)

(* Calculation *)

scalarPointPax = <|"bOS" -> PaXEvaluate[B0[1, 1, 1], PaXImplicitPrefactor -> (2 Pi) ^ (2 Epsilon
    )], "bPair" -> PaXEvaluate[B0[-1, 1, 1], PaXImplicitPrefactor -> (2 Pi) ^ (2 Epsilon)], "cTriangle"
     -> PaXEvaluate[C0[1, 1, -1, 1, 1, 1], PaXC0Expand -> True, PaXImplicitPrefactor -> (2 Pi)
    ^ (2 Epsilon)]|>;

scalarPointFinite = <|"bOS" -> Limit[scalarPointPax["bOS"] - (1 / Epsilon - EulerGamma + Log[
    4 Pi]), Epsilon -> 0], "bPair" -> Limit[scalarPointPax["bPair"] - (1 / Epsilon - EulerGamma
     + Log[4 Pi]), Epsilon -> 0], "cTriangle" -> scalarPointPax["cTriangle"]|> /. ScaleMu -> 2;

scalarPointNumeric = Map[N[#, 85]&, scalarPointFinite];

decimalString[v_] :=
    ToString[NumberForm[Re[v], {90, 80}, ExponentFunction -> (Null&)], OutputForm];

(* Exports: computed records *)

Export[FileNameJoin[{out, "qed_analytic_scalar_point.json"}], <|"Point" -> "M=lambda=1,s=-1,mu=2",
     "FiniteScalarPV" -> Map[decimalString, scalarPointNumeric], "MaximumImaginaryPart" -> ToString[
    N[Max[Abs[Im[Values[scalarPointNumeric]]]], 5], InputForm], "AnalyticFunctionPrecision" ->
    85, "Normalization" -> "PaXImplicitPrefactor=(2 Pi)^(2 Epsilon); PaXSubstituteEpsilon=True; subtract full MSbar DeltaUV=1/Epsilon-EulerGamma+ln(4 Pi) from B0; no numerical integration in Wolfram Language"
    |>, "RawJSON"];

Put[<|"PackageX" -> scalarPointPax, "FiniteAtMu2" -> scalarPointFinite, "NumericalAnalyticEvaluation"
     -> scalarPointNumeric|>, FileNameJoin[{out, "qed_analytic_scalar_point.wl"}]];

(* Package-X supplies an independent UV evaluation and exact A/B functions.
   Generic massive C0 is retained unless Package-X knows a compact expansion. *)

(* Calculation *)

paxUV =
    Map[
        Function[v,
            PaXEvaluateUV[v, PaXSubstituteEpsilon -> True, PaXImplicitPrefactor -> (2 Pi) ^
                 (2 Epsilon)]
        ],
        pv
    ];

paxUVResidues =
    Map[
        Function[v,
            FullSimplify[Limit[EpsilonUV v, EpsilonUV -> 0]]
        ],
        paxUV
    ];

(* Exports: computed records *)

Put[<|"PV" -> pv, "TriangleProjectedPV" -> pv, "UV" -> uv, "TriangleUVPoleCoefficient" -> uv,
     "UVFromPackageX" -> paxUV, "UVResiduesFromPackageX" -> paxUVResidues, "RationalFiniteTerms"
     -> rational, "FiniteAnalyticPV" -> finitePV, "VertexFinite" -> finiteExplicitMu, "VertexMuLogCoefficient"
     -> vertexMuLogCoefficient, "VertexMuDerivative" -> 2 vertexMuLogCoefficient, "PVDefinitions"
     -> <|"Abar" -> "Abar(m^2)=m^2[1+ln(mu^2/m^2)]", "Bbar" -> "Bbar(t,m0^2,m1^2)=-Integral_0^1 dx ln([x m1^2+(1-x)m0^2-x(1-x)t-i0]/mu^2)",
     "BbarAtM" -> "BbarAtM is Bbar evaluated at mu=M", "C0" -> "FeynCalc order C0(M^2,M^2,s;M^2,lambda^2,M^2), equivalent to C0(M^2,s,M^2;lambda^2,M^2,M^2): -Integral_{x>=0,y>=0,x+y<=1} dxdy/[M^2(x+y)^2-s xy+(1-x-y)lambda^2-i0]"
    |>|>, FileNameJoin[{out, "qed_vertex_results.wl"}]];

(* Independent longitudinal-current and anapole tests use the same traces. *)

(* Calculation *)

wardProjected = Map[trace[spinLeft . (FVD[q, mu] #) . spinRight . GA[5]]&, numerators];

wardPV =
    Map[
        Function[n,
            Factor[TID[n den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        wardProjected
    ];

wardSum = FullSimplify[Total[Values[wardPV]]];

anapole = (s GAD[mu] - FVD[q, mu] GSD[q]) . GA[5];

crossGram = trace[spinLeft . edm . spinRight . anapole];

anapoleProjected = Map[trace[spinLeft . # . spinRight . anapole]&, numerators];

anapolePV =
    Map[
        Function[n,
            Factor[TID[n den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        anapoleProjected
    ];

anapoleSum = FullSimplify[Total[Values[anapolePV]]];

checks = <|"SymbolicDKeptThroughReduction" -> !FreeQ[Values[pv], D], "ProjectorGram" -> ToString[
    gram, InputForm], "ProjectorGramCorrect" -> TrueQ[FullSimplify[gram - 2 s (4 M^2 - s)] == 0
    ], "ExternalDipoleLongitudinal" -> TrueQ[DiracSimplify[Contract[FVD[q, mu] edm]] == 0], "WardSum"
     -> ToString[wardSum, InputForm], "WardSumZero" -> TrueQ[wardSum == 0], "EDMAnapoleGramZero"
     -> TrueQ[crossGram == 0], "AnapoleSum" -> ToString[anapoleSum, InputForm], "AnapoleSumZero"
     -> TrueQ[anapoleSum == 0], "UVByDiagram" -> Map[ToString[#, InputForm]&, uv], "UVTotal" ->
     ToString[Total[Values[uv]], InputForm], "ParameterUVMatchesPV" -> TrueQ[Values[paramUV] ==
     Values[uv]], "Kernel" -> $Version, "FeynCalc" -> $FeynCalcVersion,
     "FeynHelpers" -> $FeynHelpersVersion, "Gamma5" -> "NDR; gamma5 appears in pairs in projected traces, with no anomalous odd trace",
     "Gauge" -> "Feynman gauge; fixed lambda>0 soft regulator", "Normalization" -> "i d T_mu times [1+e_OS^2/(16 Pi^2) times exported PV coefficient]; no photon propagator Pi(s) included"
    |>;

checks = Join[checks, <|"VertexMuLogCoefficient" -> ToString[vertexMuLogCoefficient, InputForm
    ]|>];

checks = Join[checks, <|"ScalarC0RoutingCorrect" -> scalarRoutingCheck, "RoutedScalarC0" ->
     ToString[routedScalar, InputForm]|>];

checks = Join[checks, <|"LongitudinalTauDenominatorsCancel" -> longitudinalDenCancelCheck,
    "LongitudinalInternalDipolesZero" -> And @@ longitudinalInternalChecks, "LongitudinalRegulator"
     -> "g_rho_sigma replaced by ell_rho ell_sigma/(ell^2-lambda^2), in addition to existing photon denominator; external-EDM numerator cancels both tau denominators"
    |>];

(* Exports: computed records *)

Export[FileNameJoin[{out, "qed_vertex_checks.json"}], checks, "RawJSON"];

Put[<|"WardProjected" -> wardProjected, "WardPV" -> wardPV, "AnapoleProjected" -> anapoleProjected,
     "AnapolePV" -> anapolePV|>, FileNameJoin[{out, "qed_vertex_auxiliary_checks.wl"}]];

Print["Ward current sum zero: ", checks["WardSumZero"], "; anapole sum zero: ", checks["AnapoleSumZero"
    ]];

If[Tau2EMatch`PortableIO`HistoricalAssetAvailableQ[FileNameJoin[{out, "qed_self_energy_results.wl"}]],

    (* Imports: packages and retained inputs *)

    selfResults = Get[FileNameJoin[{out, "qed_self_energy_results.wl"}]];

    (* Exports: computed records *)

    Put[<|"TriangleProjectedPV" -> pv, "TriangleUVPoleCoefficient" -> uv, "OnShellZ2" -> selfResults[
        "OnShellZ2"], "Z2UVPoleCoefficient" -> selfResults["Z2UVPoleCoefficient"], "VertexFinite" ->
         finiteExplicitMu, "TotalLoopUVPoleCoefficient" -> Total[Values[uv]] + selfResults["Z2UVPoleCoefficient"
        ], "LoopMuLogCoefficient" -> vertexMuLogCoefficient + selfResults["Z2MuDerivative"], "LoopMuDerivative"
         -> 2 (vertexMuLogCoefficient + selfResults["Z2MuDerivative"]), "CPselfOffShell" -> selfResults[
        "CPselfOffShell"], "RealMassSubtractedPoleResidue" -> selfResults["RealMassSubtractedPoleResidue"
        ], "LongitudinalVertexPV" -> longitudinalVertexPV, "LongitudinalZ2PV" -> selfResults["LongitudinalZ2PV"
        ], "LongitudinalSum" -> FullSimplify[longitudinalVertexPV + selfResults["LongitudinalZ2PV"]
        ], "Checks" -> checks|>, FileNameJoin[{out, "qed_results.wl"
        }]]
];

If[!And @@ Lookup[checks, {"ProjectorGramCorrect", "ExternalDipoleLongitudinal", "WardSumZero",
     "EDMAnapoleGramZero", "AnapoleSumZero", "ParameterUVMatchesPV", "ScalarC0RoutingCorrect",
    "LongitudinalTauDenominatorsCancel", "LongitudinalInternalDipolesZero"}],
    Exit[1]
];
