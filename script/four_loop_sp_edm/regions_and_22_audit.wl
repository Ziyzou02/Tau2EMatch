(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Finite 2+2 outer-region and normalization audit.
   The massive subloops retain their D-dependent rational contributions before
   their finite limit. No archived finite matching coefficient is an input.
   Exact scalar scalings below supplement the Ward/chiral tensor proof. *)

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

raRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

raOut = FileNameJoin[{raRoot, "numer_out", "four_loop_sp_edm"}];


raInputNames = {"sewn_22_scalar.wl", "sewn_22_finite4_kernel.wl", "contractions.wl", "two_photon_triangles.wl",
     "contractions_checks.json", "two_photon_triangle_checks.json", "evanescent_22_audit.wl", "evanescent_22_checks.json"
    };

(* Imports: packages and retained inputs *)

raData = Get[FileNameJoin[{raOut, raInputNames[[1]]}]];

raFinite = Get[FileNameJoin[{raOut, raInputNames[[2]]}]];

raContact = Get[FileNameJoin[{raOut, raInputNames[[3]]}]];

raTri = Get[FileNameJoin[{raOut, raInputNames[[4]]}]];

raContactAudit = Import[FileNameJoin[{raOut, raInputNames[[5]]}], "RawJSON"];

raTriAudit = Import[FileNameJoin[{raOut, raInputNames[[6]]}], "RawJSON"];

raEvan = Get[FileNameJoin[{raOut, raInputNames[[7]]}]];

raEvanAudit = Import[FileNameJoin[{raOut, raInputNames[[8]]}], "RawJSON"];

(* Calculation *)

raTable = raFinite["CoefficientTable"];

raLeading[f_, rules_] :=
    Module[{n, d, fScaled, power},
        fScaled = Together[f /. rules];
        n = Numerator[fScaled];
        d = Denominator[fScaled];
        power = Exponent[n, h, Min] - Exponent[d, h, Min];
        <|"Power" -> power, "Coefficient" -> Together[Limit[fScaled / h^power, h -> 0]]|>
    ];

(* h->0 denotes a soft momentum or the inverse hard momentum.
   The third change explicitly tests k1+k2 soft, rather than treating only
   the named integration momenta k1 and k2 as possible soft combinations. *)

raSoftRules = <|"k1" -> {x -> h^2 X, y -> Y, z -> h Z}, "k2" -> {x -> X, y -> h^2 Y, z -> h
     Z}, "k3=-k1-k2" -> {x -> X, y -> X - 2 h Z + h^2 Y, z -> -X + h Z}, "AllSoft" -> {x -> h^2
     X, y -> h^2 Y, z -> h^2 Z}|>;

raHardRules = <|"k1 hard, k2 fixed" -> {x -> X / h^2, y -> Y, z -> Z / h}, "k2 hard, k1 fixed"
     -> {x -> X, y -> Y / h^2, z -> Z / h}, "k1,k2 hard, k3 fixed" -> {x -> X / h^2, y -> X / h
    ^2 - 2 Z / h + Y, z -> -X / h^2 + Z / h}, "AllHard" -> {x -> X / h^2, y -> Y / h^2, z -> Z
    / h^2}|>;

raSoft =
    Map[
        Function[rules,
            Map[raLeading[#, rules]&, raTable]
        ],
        raSoftRules
    ];

raHard =
    Map[
        Function[rules,
            Map[raLeading[#, rules]&, raTable]
        ],
        raHardRules
    ];

raOddLeading[r_] :=
    If[r["Power"] === -3,
        Together[(r["Coefficient"] /. Z -> -Z) + r["Coefficient"]] === 0,
        True
    ];

raSingleSoftIntegrable = And @@ Flatten[Table[# >= -3& /@ Lookup[Values[raSoft[region]], "Power"
    ], {region, Take[Keys[raSoft], 3]}]];

raOddLeadingCheck = And @@ Flatten[Table[raOddLeading /@ Values[raSoft[region]], {region, Take[
    Keys[raSoft], 3]}]];

(* In a Euclidean massive triangle Delta=M^2+positive quadratic terms.
   A full F1/FP scales at most h^2 log^2(h), F2 at most h^4 log^2(h).
   A soft SS/PS carrying a hard k_i scales h^2 log(h); a fixed k_i gives
   h^0. The full matrix tensors carry the momenta in T1,T2 explicitly.
   In a single-hard region exactly one photon port can remain fixed. *)

raPort[k_String] :=
    First @ ToExpression @ StringCases[k, "[" ~~ d:DigitCharacter ~~ "]" :> d];

raF2[k_String] :=
    StringStartsQ[k, "F2["];

raHardProductPower[key_String, fixedPort_Integer] :=
    If[raF2[key],
            4,
            2
        ] +
        If[raPort[key] === fixedPort,
            0,
            2
        ];

raHardTotal =
    Association @
        Table[
            region ->
                Association @
                    KeyValueMap[
                        Function[{key, leading},
                            key ->
                                (
                                    leading["Power"] +
                                        raHardProductPower[
                                            key,
                                            Switch[region,
                                                "k1 hard, k2 fixed",
                                                    2,
                                                "k2 hard, k1 fixed",
                                                    1,
                                                "k1,k2 hard, k3 fixed",
                                                    3,
                                                "AllHard",
                                                    0
                                            ]
                                        ]
                                )
                        ],
                        raHard[region]
                    ],
            {region, Keys[raHard]}
        ];

raHardConvergent =
    And @@
        Flatten[
            Table[
                (
                        # >
                            If[region === "AllHard",
                                8,
                                4
                            ]&
                    ) /@ Values[raHardTotal[region]],
                {region, Keys[raHardTotal]}
            ]
        ];

raEvanSoft = Map[raLeading[raEvan["D4RemainderSlope"], #]&, raSoftRules];

raEvanHard = Map[raLeading[raEvan["D4RemainderSlope"], #]&, raHardRules];

raEvanHardTotal =
    Association @
        KeyValueMap[
            Function[{region, val},
                region ->
                    val["Power"] +
                        If[MemberQ[{"k1 hard, k2 fixed", "k2 hard, k1 fixed", "AllHard"}, region
                            ],
                            4,
                            2
                        ]
            ],
            raEvanHard
        ];

raEvanRegionConvergent =
    And @@ (#["Power"] >= -3& /@ Values[KeyDrop[raEvanSoft, "AllSoft"]]) && raEvanSoft["AllSoft"
        ]["Power"] + 8 > 0 &&
        And @@
            KeyValueMap[
                (
                    #2 >
                        If[#1 === "AllHard",
                            8,
                            4
                        ]&
                ),
                raEvanHardTotal
            ];

raAllSoftDegree =
    Association @
        KeyValueMap[
            Function[{key, val},
                key -> (8 + val["Power"])
            ],
            raSoft["AllSoft"]
        ];

raSoftConvergent = And @@ (# > 0& /@ Values[raAllSoftDegree]);

(* The D-dependent scalar table itself has no artificial 1/(D-4) factor.
   The heavy rank-four tensors are also finite: only their M times two
   external momenta part survives antisymmetrization; the triangle is C0.
   C-even odd Clifford grades cancel in the symmetric exchange contraction
   before evaluating a gamma5 trace, by cyclicity and anticommutation. *)

raOddWord = GAD[a] . GSD[u] . GAD[b] + GAD[c];

raOddAnticommutator = DiracSimplify[GA[5] . raOddWord + raOddWord . GA[5]];

raEvenWord = GAD[a] . GSD[u] . GAD[b] . GSD[v] + MTD[a, b];

raEvenCommutator = DiracSimplify[GA[5] . raEvenWord - raEvenWord . GA[5]];

raDTableFinite = And @@ (FreeQ[Denominator[Together[#]], Power[-4 + D, _Integer?Positive]]&
     /@ Flatten[Values /@ Values[raData["KernelCoefficientTable"]]]) && And @@ (FreeQ[Limit[#,
    D -> 4], Indeterminate | ComplexInfinity | DirectedInfinity]& /@ Flatten[Values /@ Values[raData[
    "KernelCoefficientTable"]]]);

(* Independent phase accounting. There are six massive and two electron
   fermion propagators, seven vector vertices, three exchanged photons,
   two closed-loop signs and two integrated massive subloops. *)

raPhase = FullSimplify[I^8 (I ee) ^ 7 (I CSP) (-I) ^ 3 (-1) ^ 2 (I / (16 Pi^2)) ^ 2 / 2];

raHalf = Together[raContact["Finite4DExchange22"] - raContact["Finite4DDirect22"] / 2];

raFunctionalFactor = 4 / 4!;
(* differentiate the external photon in A^4/4! *)

raElectronContractionFactor = 3! / 3!;

raOrderedSumFactor = raFunctionalFactor raElectronContractionFactor;

raGenericOrders = Array[orderedElectron, 6];

raPermutationAverage = Total[raGenericOrders] / 6;

raMatching = FullSimplify[(-2) (-1) (-I) I ee^7 CSP m / (2 (16 Pi^2) ^ 4) / (ee^7 CSP m / (
    512 Pi^8))];

(* Regular full-triangle F2 representation, with M=1.
   At c=0, central reflection takes the parameter triangle to its complement
   in the unit square. The complete square integral is odd under alpha->1-alpha,
   so the triangle integral of w2/Delta0 is exactly zero. Subtracting that zero
   removes the artificial 1/(ka.kb), including at orthogonal photon momenta. *)

raW2 = (2 alpha0 - 1) (2 zz - 1);

raDelta0 = 1 + aa alpha0 (1 - alpha0) + bb zz (1 - zz);

raDeltaC = raDelta0 + 2 Sqrt[aa bb] cc alpha0 zz;

raCentralReflection = Together[(raW2 / raDelta0 /. {alpha0 -> 1 - alpha0, zz -> 1 - zz}) -
    raW2 / raDelta0];

raSquareAntisymmetry = Together[(raW2 / raDelta0 /. alpha0 -> 1 - alpha0) + raW2 / raDelta0
    ];

raF2DifferenceIdentity = Together[(8 / (-Sqrt[aa bb] cc)) (raW2 / raDeltaC - raW2 / raDelta0
    ) - 16 raW2 alpha0 zz / (raDeltaC raDelta0)];

raF2Regular = 16 Inactive[Integrate][raW2 alpha0 zz / (raDeltaC raDelta0), {alpha0, 0, 1},
    {zz, 0, 1 - alpha0}];

(* Independent analytic integration of the common outer radial scale.
   a=v,b=v x gives measure v^3 x dv dx. The three coefficient types have
   homogeneities v^-3,v^-3,v^-2. This leaves R or v times a three-denominator
   integral, T. All squared Euclidean scales have been divided by M^2. *)

raR[HH_, BB_] :=
    Log[HH / BB] / (HH - BB);

raT[HH_, H0_, BB_] :=
    (raR[HH, BB] - raR[H0, BB]) / (H0 - HH);

raRPrimitive = Log[(1 + vv HH) / (1 + vv BB)] / (HH - BB);

raRPrimitiveCheck = Together[D[raRPrimitive, vv] - 1 / ((1 + vv HH) (1 + vv BB))] === 0;

raREndpoint = FullSimplify[Limit[raRPrimitive, vv -> Infinity, Assumptions -> HH > 0 && BB
    > 0] - raR[HH, BB], Assumptions -> HH > 0 && BB > 0];

raTIntegrand = Together[(1 / ((1 + vv HH) (1 + vv BB)) - 1 / ((1 + vv H0) (1 + vv BB))) / (
    H0 - HH) - vv / ((1 + vv HH) (1 + vv H0) (1 + vv BB))];

raRLimit = FullSimplify[Limit[raR[HH, BB], BB -> HH], Assumptions -> HH > 0];

raTTripleLimit = FullSimplify[Limit[Limit[raT[HH, H0, BB], H0 -> HH], BB -> HH], Assumptions
     -> HH > 0];

raRadialJacobian = Det[{{D[vv, vv], D[vv, xx]}, {D[vv xx, vv], D[vv xx, xx]}}];

raRadialNormalization = FullSimplify[(3/128) (2 / Pi) (8 * 4)];

raRadialCoefficients =
    Association @
        KeyValueMap[
            Function[{key, value},
                key -> Together[value /. {x -> -1, y -> -xx, z -> -Sqrt[xx] cc}]
            ],
            KeyTake[raTable, {"FP[3]*SS[3]", "F1[3]*PS[3]", "F2[3]*PS[3]"}]
        ];

raInversionCheck =
    And @@
        KeyValueMap[
            Function[{key, value},
                TrueQ[
                    FullSimplify[
                            (value /. xx -> 1 / xx) -
                                xx ^
                                        If[raF2[key],
                                            2,
                                            3
                                        ] value,
                            Assumptions -> xx > 0
                        ] === 0
                ]
            ],
            raRadialCoefficients
        ];

raH0 = alpha0 (1 - alpha0) + xx zz (1 - zz);

raH = raH0 + 2 Sqrt[xx] cc alpha0 zz;

raB = (1 + xx + 2 Sqrt[xx] cc) uu (1 - uu);

raHMinimumIdentity = FullSimplify[(raH /. cc -> -1) - ((1 - alpha0 - zz) (alpha0 + xx zz) +
     (1 - Sqrt[xx]) ^ 2 alpha0 zz), Assumptions -> xx > 0];

raFoldHCheck = And @@ (TrueQ[FullSimplify[(# /. {xx -> 1 / xx, alpha0 -> zz, zz -> alpha0})
     - # / xx, Assumptions -> xx > 0] === 0]& /@ {raH0, raH, raB});

raRScaleCheck = Together[raR[HH / xx, BB / xx] - xx raR[HH, BB]] === 0;

raTScaleCheck = Together[raT[HH / xx, H0 / xx, BB / xx] - xx^2 raT[HH, H0, BB]] === 0;

raRadialKernel = xx ((raRadialCoefficients["FP[3]*SS[3]"] (1 - 2 uu (1 - uu)) + raRadialCoefficients[
    "F1[3]*PS[3]"] (1 - 4 alpha0 zz)) raR[raH, raB] + 2 raRadialCoefficients["F2[3]*PS[3]"] raW2
     alpha0 zz raT[raH, raH0, raB]);

raChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "InputContactChecksPassed"
     -> TrueQ[raContactAudit["AllPassed"]], "InputTriangleChecksPassed" -> TrueQ[raTriAudit["AllPassed"
    ]], "ActualDContactEvanescentChecksPassed"
     -> TrueQ[raEvanAudit["AllPassed"]], "ActualEvanescentSlopeAllRegionsConvergent" -> raEvanRegionConvergent, "AllNineFiniteKernelProducts"
     -> Length[raTable] === 9, "AllThreeSingleSoftCombinationsIntegrable" -> raSingleSoftIntegrable,
     "PotentialOddSingleSoftLeadingTermsIntegrateToZero" -> raOddLeadingCheck, "AllSoftEightDimensionalMeasureConvergent"
     -> raSoftConvergent, "AllSingleHardAndAllHardRegionsConvergent" -> raHardConvergent, "ScalarAndBothSoftTriangleWardIdentities"
     -> And @@ Lookup[raTri["Checks"], {"ScalarWardPhotonAExactD", "ScalarWardPhotonBExactD", "SoftScalarLinearCoefficientExactD"
    }], "HeavyScalarSubloopRationalContributionRetained" -> TrueQ[raContact["ScalarTriangleRationalLimit"
    ] === 1/2], "OddCliffordAnticommutatorExactD" -> TrueQ[raOddAnticommutator === 0], "EvenCliffordCommutatorExactD"
     -> TrueQ[raEvenCommutator === 0], "ElectronScalarTableFiniteAtD4" -> raDTableFinite, "Finite4DExchangeHalfDirect"
     -> TrueQ[raHalf === 0], "ThreeIdenticalPhotonOrderingFactor" -> TrueQ[raOrderedSumFactor ===
     1/6], "ExplicitFeynmanPhase" -> TrueQ[Together[raPhase - raData["PhysicalPhase"]] === 0],
    "JointNormalizationF22OneOver128" -> TrueQ[raMatching === 1/128], "F2ZeroKabCentralReflection"
     -> TrueQ[raCentralReflection === 0], "F2ZeroKabSquareAntisymmetry" -> TrueQ[raSquareAntisymmetry
     === 0], "F2RegularSubtractedIntegrandIdentity" -> TrueQ[raF2DifferenceIdentity === 0], "F2CentralReflectionUnitJacobian"
     -> Det[-IdentityMatrix[2]] === 1, "CommonRadialRPrimitive" -> raRPrimitiveCheck, "CommonRadialREndpoint"
     -> TrueQ[raREndpoint === 0], "CommonRadialTIntegrandDifference" -> TrueQ[raTIntegrand ===
    0], "CommonRadialRCoincidentLimit" -> TrueQ[raRLimit === 1 / HH], "CommonRadialTTripleCoincidentLimit"
     -> TrueQ[raTTripleLimit === 1 / (2 HH^2)], "CommonRadialScaleMeasureJacobian" -> TrueQ[raRadialJacobian
     === vv], "ReducedRadialNormalization" -> TrueQ[raRadialNormalization === 3 / (2 Pi)], "RadialCoefficientInversionHomogeneities"
     -> raInversionCheck, "EuclideanTriangleHNonnegativeDecomposition" -> TrueQ[raHMinimumIdentity
     === 0], "RadialParameterInversionHomogeneities" -> raFoldHCheck, "RadialRScaling" -> raRScaleCheck,
     "RadialTScaling" -> raTScaleCheck|>;

raResults = <|"Scope" -> "Analytic convergence, normalization and radial reduction of the native scalar/pseudoscalar 2+2 kernel, plus the actual finite rank-four evanescent remainder. Rank-three closed-gamma5 matching remains unresolved; no complete 2+2 coefficient is certified",
     "SingleSoftCoefficientScalings" -> raSoft, "HardCoefficientScalings" -> raHard, "HardTotalInversePowerIncludingTriangleBounds"
     -> raHardTotal, "ActualRank4RemainderD4Slope" -> raEvan["D4RemainderSlope"], "ActualRank4SlopeSoftScalings"
     -> raEvanSoft, "ActualRank4SlopeHardScalings" -> raEvanHard, "ActualRank4SlopeHardTotalInversePowers"
     -> raEvanHardTotal, "AllSoftMeasurePlusCoefficientDegree" -> raAllSoftDegree, "SoftRegionExplanation"
     -> "All three exchanged-photon momenta are tested, including the linear combination k1+k2. Each massive triangle is analytic at a soft photon and transverse. A single-soft projected coefficient is at worst |k|^-3, hence integrable in d^4k. Its possible |k|^-3 term is angular-odd and vanishes. The surviving soft correction starts at two additional light powers. When both outer momenta are soft, the measure degree is at least +2. Leading m_e/M matching is therefore the all-hard region; expanded soft terms are scaleless in dimensional regularization and start at a suppressed power.",
     "HardRegionExplanation" -> "The exact massive parameter denominator is positive on spacelike Euclidean arguments. C0 and full F1 are bounded by log^2(K/M)/K^2, F2 by log^2(K/M)/K^4, while soft SS and PS are bounded by log(K/M)/K^2 for a hard attached photon. This follows by splitting the Feynman simplex into its interior and the corners where a parameter is O(M^2/K^2). The exact coefficient powers show degree less than zero in every one-hard subspace and the all-hard space. There is no outer UV or IR pole.",
     "EvanescentProof" -> "Charge conjugation retains Clifford grades 0,3,4 in a two-photon coincidence matrix. The actual rank-four numerator is -M Gamma[ab ka kb] for each photon order, separately transverse. Its explicit symbolic-D sewing at port3 gives an O(D-4) coefficient in every electron mass/momentum record, and its actual D4 slope has convergent outer-region bounds. Massive subloop scalar rational terms are retained. This settles the rank-four remainder only. C-even odd rank-three components obey the open gamma5 anticommutator, but using both that anticommutator and cyclicity to set a regulated closed trace to zero is not compatible with a general formal epsilon trace without an extra prescription. The rank-three remainder is therefore outstanding; the complete finite-D4 representation is not certified by this audit.",
     "FeynmanPhaseDerived" -> raPhase, "IdenticalPhotonFactor" -> raOrderedSumFactor, "FiniteD4TwoTriangleRepresentationValidated"
     -> False, "Rank3ExchangeAssumptionInvalidated" -> True, "FullD22SchemeAuditComplete" -> False,
     "FiniteD4RepresentationOutstandingIssue" -> "The rank-four remainder is explicitly O(D-4) and outer-convergent. The C-even rank-three times rank-three remainder still requires an explicit closed-gamma5 prescription and UV audit. Open gamma5 anticommutation cannot alone certify its closed trace in the formal epsilon continuation; the potential mass-independent epsilon-times-UV-pole contribution is not evaluated here.",
     "F22Normalization" -> HoldForm[F22 == Integrate[EuclideanKernel, d^4 k1 / Pi^2, d^4 k2 / Pi
    ^2] / 128], "EuclideanKernelDefinition" -> "A=(ProjectedMass+2 ProjectedMomentum)/I; replace x,y,z by minus the Euclidean scalar products, and evaluate the exact triangle factors at the same spacelike invariants. M=1 after dimensions are scaled out.",
     "FullScalarF2RegularEuclideanParameter" -> raF2Regular, "F2RegularRepresentationExplanation"
     -> "For M=1 and photon squared lengths a,b with angle cosine c, Delta0=1+a alpha(1-alpha)+b z(1-z), Delta=Delta0+2sqrt(ab)c alpha z. The w2/Delta0 triangle integral vanishes by central reflection to the complementary half of the unit square followed by the square alpha-reflection. Subtracting this zero gives F2=16 integral w2 alpha z/(Delta Delta0), with no 1/c cancellation and regular c=0 limit.",
     "ReducedRadialF22" -> 3 / (2 Pi) Inactive[Integrate][Sqrt[1 - cc^2] raRadialKernel, {xx, 0,
     Infinity}, {cc, -1, 1}, {alpha0, 0, 1}, {zz, 0, 1 - alpha0}, {uu, 0, 1}], "ReducedRadialR"
     -> raR[HH, BB], "ReducedRadialT" -> raT[HH, H0, BB], "ReducedRadialCoefficients" -> raRadialCoefficients,
     "ReducedRadialFoldProof" -> "The change a=v,b=v x has Jacobian v. Exchanging the two full-triangle photon legs gives x->1/x and alpha<->z. H,H0,B divide by x; R multiplies by x and T by x^2. The port-three FP/F1 coefficients multiply by x^3 and F2 by x^2. Therefore f(1/x,z,alpha)/x^2=f(x,alpha,z), including the x measure. The x integral over (0,Infinity) can be replaced by twice the integral over (0,1).",
     "NoFiniteNumericalCoefficientUsedAsInput" -> True, "CompleteFourLoopMatching" -> False, "Checks"
     -> raChecks|>;

(* Exports: computed records *)

Put[raResults, FileNameJoin[{raOut, "regions_and_22_audit.wl"}]];

Export[FileNameJoin[{raOut, "regions_and_22_checks.json"}], <|"Scope" -> raResults["Scope"],
     "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "Checks" -> raChecks,
     "AllPassed" -> And @@ Values[raChecks], "FiniteD4TwoTriangleRepresentationValidated" -> False,
     "RankThreeClosedGamma5SectorOutstanding" -> True, "Rank3ExchangeAssumptionInvalidated" ->
    True, "FullD22SchemeAuditComplete" -> False|>, "RawJSON"];

Print["22 region and normalization checks: ", raChecks];

Print["22 hard total inverse powers: ", raHardTotal];

If[!And @@ Values[raChecks],
    Exit[2]
];
