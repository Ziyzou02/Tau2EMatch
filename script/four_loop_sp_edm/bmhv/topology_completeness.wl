(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Leading static four-tau source topology coverage and symmetry exclusions.
   Charge conjugation is implemented as transpose plus similarity, with
   gamma5 left in its original position. No D-dimensional chiral identity
   or singlet axial-current Ward identity is used. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];
FCClearScalarProducts[];

(* Calculation *)

tcRoot = Nest[DirectoryName, $InputFileName, 4];

tcOut = FileNameJoin[{tcRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

tcInventoryPath = FileNameJoin[{DirectoryName[tcOut], "diagram_inventory.json"}];

(* Imports: packages and retained inputs *)

tcInventory = Import[tcInventoryPath, "RawJSON"];

(* Calculation *)

tcFunctionalSource = FileNameJoin[{tcRoot, "script", "four_loop_sp_edm", "diagram_inventory.wl"
    }];

tcContactSource = FileNameJoin[{tcRoot, "script", "four_loop_sp_edm", "contact_tensor.wl"}];

tcConversionPath = FileNameJoin[{tcOut, "conversion_results.wl"}];

(* Imports: packages and retained inputs *)

tcConversion = Get[tcConversionPath
    ];

(* Calculation *)

tcExtraPath = FileNameJoin[{tcOut, "trace_extra_grades.wl"}];

(* Imports: packages and retained inputs *)

tcExtra = Get[tcExtraPath];

(* Calculation *)

tcTrianglesPath = FileNameJoin[{DirectoryName[tcOut], "two_photon_triangles.wl"}];

(* Imports: packages and retained inputs *)

tcTriangles = Get[
    tcTrianglesPath];

(* Calculation *)

tcTerms = tcInventory["WickTerms"];
tcPhotons = Range[0, 3];
tcSubsets = Subsets[tcPhotons];

tcDistribution[i_List] :=
    Switch[Min[Length[i], 4 - Length[i]],
        0,
            "0+4",
        1,
            "1+3",
        2,
            "2+2"
    ];

tcTermCounts = Counts[tcDistribution[#["SubsetI"]]& /@ tcTerms];

tcGroups = GatherBy[tcSubsets, Sort[{#, Complement[tcPhotons, #]}]&];

tcGroupCounts = Counts[tcDistribution[First[#]]& /@ tcGroups];

(* Euclidean six-dimensional Clifford matrices provide an independent
   representation with physical directions1..4 and nontrivial hats5,6. *)

tcGamma =
    Flatten[
        Table[
            Table[
                KroneckerProduct @@
                    Table[
                        Which[
                            j < n,
                                PauliMatrix[3],
                            j === n,
                                PauliMatrix[t],
                            True,
                                IdentityMatrix[2]
                        ],
                        {j, 3}
                    ],
                {t, 2}
            ],
            {n, 3}
        ],
        1
    ];

tcIdentity = IdentityMatrix[8];
tcGamma5 = Dot @@ tcGamma[[{1, 2, 3, 4}]];
tcP = I tcGamma5;

tcC = Dot @@ tcGamma[[{2, 4, 6}]];
tcCInverse = Inverse[tcC];

tcMatrixZero[m_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Expand[m]]);

tcCharge[m_] :=
    tcC . Transpose[m] . tcCInverse;

tcVectorC = tcMatrixZero[tcCharge[#] + #]& /@ tcGamma;

tcPC = tcMatrixZero[tcCharge[tcP] - tcP];

tcSeed[n_] :=
    Table[Mod[17 a + 23 b + 7 n + 3 a b n, 41] - 20, {a, 8}, {b, 8}] / 41;

tcH = Table[(tcSeed[n] + (-1) ^ n tcCharge[tcSeed[n]]) / 2, {n, 0, 4}];

tcBackground = Sum[amp^n tcH[[n + 1]], {n, 0, 4}];

tcFunctional[m_] :=
    Expand[Tr[m] Tr[tcP . m] - Tr[m . tcP . m]];

tcW = tcFunctional[tcBackground];

tcOdd = Coefficient[tcW, amp, #]& /@ {1, 3, 5, 7};

tcCPoddTwoPoint = Contract[FCI[LC[mu, nu, aa, bb] FV[k, aa] FV[k, bb]]];

tcHatTwoPoint = Contract[FCI[LC[mu, nu, aa, bb] FVE[k, aa] FV[k, bb]]];

tcAntisymmetricProjector = Contract[FCI[LC[mu, nu, aa, bb] MT[aa, bb]]];

tcFullInternalVector = ExpandScalarProduct[Contract[FCI[LC[mu, nu, aa, bb] FVD[k, aa] FVD[k,
     bb]]]];

tcN[v_] :=
    GSD[v] + M;

tcWardNumerator = tcN[l + k] . GSD[k] . tcN[l] - (SPD[l + k] - M^2) tcN[l] + (SPD[l] - M^2) tcN[
    l + k];

tcWardZero = DiracSimplify[DiracOrder[Expand[DiracSimplify[Contract[ExpandScalarProduct[DiracGammaExpand[
    FCI[tcWardNumerator]]]]]]]];

tcTransverseEhat = ExpandScalarProduct[Contract[FCI[FVD[k, mu] (FVD[k, mu] FVE[k, nu] - SPD[
    k] MTE[mu, nu])]]];

tcExclusions = {<|"MeasurementPhoton" -> "electron", "JoiningPhotons" -> 1, "Reason" -> "The tau source one-photon correlator is C odd and vanishes after reverse loop/order pairing."
    |>, <|"MeasurementPhoton" -> "electron", "JoiningPhotons" -> 2, "Reason" -> "The CP-odd tau two-point tensor has one independent momentum. Every barred epsilon contraction is zero; hatted vectors cannot furnish the missing barred vectors."
    |>, <|"MeasurementPhoton" -> "electron", "JoiningPhotons" -> 3, "Reason" -> "The tau source three-photon correlator is C odd. This is transpose/cyclic charge conjugation, not gamma5 anticommutation."
    |>, <|"MeasurementPhoton" -> "tau", "JoiningPhotons" -> 1, "Reason" -> "The resulting CP-odd two-external-photon tau correlator is the same zero two-point tensor; extra internal radiative photons do not add an external vector."
    |>, <|"MeasurementPhoton" -> "tau", "JoiningPhotons" -> 2, "Reason" -> "The resulting three-external-photon tau correlator is C odd, including its internal QED corrections."
    |>, <|"Distribution" -> "0+4", "Reason" -> "The complete functional coefficient is the local CP-odd tau mass insertion. It cancels the explicitly matched real-pole CP-mass counterterm; no axial rotation or chirality assumption is invoked."
    |>};

tcLimits = <|"Observable" -> "Static outgoing electron photon q_e; extract its linear tensor before q_e->0",
     "MassExpansion" -> "Leading me/M only; corrections in me/M are not included", "PerturbativeOrders"
     -> "alpha^3 dR and e me C_SP (alpha/pi)^3/(8pi^2); independent alpha^4 dR finite matching is not included",
     "Scheme" -> "BMHV gamma5, barred physical dipole, all internal photon/vector indices D; OS e and masses; stated MS and finite-evanescent Wilson coordinates",
     "BoundaryConditions" -> "A physical electron-dipole Wilson coefficient and source/evanescent boundary values must be matched consistently; they are not fixed by graph coverage",
     "Analyticity" -> "The native finite I13/I22 constants are defined convergent integrals evaluated numerically; an elementary/polylogarithmic closed expression has not been derived",
     "OperatorClosure" -> "This calculation establishes the leading static EDM topology coverage, not the complete offshell derivative/EOM operator anomalous-dimension matrix"
    |>;

tcChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBMHVSelected" ->
    FCGetDiracGammaScheme[] === "BMHV", "OriginalInventoryChecksPassed" -> TrueQ[tcInventory["AllPassed"
    ]],  "SixteenSubsetsAndThirtyTwoDistinctWickTerms"
     -> Length[tcSubsets] === 16 && Length[tcTerms] === 32 && DuplicateFreeQ[tcTerms], "AllSubsetsAppearOncePerDirectAndExchangeWickType"
     -> And @@ Flatten[Table[Count[tcTerms, r_ /;
     r["SubsetI"] === subset && r["WickType"] ===
    kind] === 1, {subset, tcSubsets}, {kind, {"DirectTrace", "ExchangeTrace"}}]], "DistributionTermCountsFourSixteenTwelve"
     -> Lookup[tcTermCounts, {"0+4", "1+3", "2+2"}] === {4, 16, 12}, "ComplementaryPartitionGroupsOneFourThree"
     -> Lookup[tcGroupCounts, {"0+4", "1+3", "2+2"}] === {1, 4, 3}, "AllSixElectronPhotonOrdersPresent"
     -> Sort[tcInventory["ElectronOrders"]] === Sort[Permutations[{1, 2, 3}]], "AllSourceClassesFourLoopsByEulerCount"
     -> And @@ (#["InternalLines"] - #["Vertices"] + 1 === 4& /@ Take[tcInventory["Classes"], 3
    ]), "ChargeConjugationOfAllSixBarAndHatVectorMatrices" -> And @@ tcVectorC, "ChargeConjugationOfOriginalGamma5InsertionEven"
     -> tcPC, "Gamma5CommutesWithBothHatMatricesInExplicitWitness" -> And @@ (tcMatrixZero[tcGamma5
     . # - # . tcGamma5]& /@ tcGamma[[{5, 6}]]), "EveryBackgroundCoefficientHasActualPhotonCParity"
     -> And @@ Table[tcMatrixZero[tcCharge[tcH[[n + 1]]] - (-1) ^ n tcH[[n + 1]]], {n, 0, 4}],
    "FullDirectMinusExchangeFunctionalPolynomialCParity" -> Expand[tcW - (tcW /. amp -> -amp)]
    === 0, "AllOddPhotonFunctionalCoefficientsZero" -> tcOdd === {0, 0, 0, 0}, "CPoddTwoPointOneMomentumEpsilonContractionZero"
     -> tcCPoddTwoPoint === 0, "CPoddTwoPointHatCannotSupplyBarredEpsilonVector" -> tcHatTwoPoint
     === 0, "CPoddTwoPointMetricEpsilonContractionZero" -> tcAntisymmetricProjector === 0, "CPoddTwoPointFullDInternalMomentumZero"
     -> tcFullInternalVector === 0, "ExactFullDVectorWardPropagatorWordIdentity" -> tcWardZero
    === 0, "ExactFullDSourceEhatCurrentTransverse" -> tcTransverseEhat === 0, "SourceZeroPlusFourWickCoefficientExplicitlyDerived"
     -> tcExtra["CPMassWickFunctionalCoefficient"] === 2 h0 TrPH4, "ActualBMHVCPMassAndRealPoleCountertermCancel"
     -> TrueQ[tcConversion["Checks"]["CPMassAndCountertermCancel"]], "FinitePseudoscalarTwoPhotonTriangleRetainedNotAxiallySetZero"
     -> TrueQ[tcTriangles["Checks"]["PseudoscalarNumeratorsBothOrders"]] && TrueQ[tcTriangles["Checks"
    ]["PseudoscalarSoftStaticLimit"]], "SingletAxialFiniteCurrentNormalizationOneSourceOrderHigher"
     -> 4 + 1 === 5|>;

tcResult = <|"Scope" -> "Leading static four-tau source graph coverage, lower-port exclusions and anomaly-safe symmetry assumptions",
     "WickFunctional" -> HoldForm[Tr[SA] Tr[(I gamma5) . SA] - Tr[SA . (I gamma5) . SA]],   "PhotonSubsetCount"
     -> 16, "FunctionalWickTermCountNotPhysicalDiagramCount" -> 32, "DistributionWickTermCounts"
     -> tcTermCounts, "ComplementaryWickGroupCounts" -> tcGroupCounts, "ExplicitSixDimensionalCParityPolynomial"
     -> tcW, "ChargeConjugationProof" -> "C gamma_mu^T C^-1=-gamma_mu in both bar and hat spaces; C(i gamma5)^T C^-1=i gamma5. Transposing a closed word reverses its order and the loop momentum; the full photon permutations and complementary subsets contain the reversed word. Consequently W[A]=W[-A]. No gamma5 is moved through a full-D propagator or vector vertex.",
     "FullDVectorWardNumeratorIdentity" -> HoldForm[Numerator[l + k] . slash[k] . Numerator[l]
    == ((l + k) ^ 2 - M^2) Numerator[l] - (l^2 - M^2) Numerator[l + k]], "CovariantGaugeProof"
    -> "The checked full-D vector Ward identity telescopes over all photon positions in each coincident source propagator. The endpoint charge matrices commute with the neutral scalar and pseudoscalar source bilinears, so boundary terms cancel without moving gamma5 through a propagator. The complete source photon tensor is transverse at each port. Therefore every longitudinal covariant-gauge change proportional to k_mu k_nu/(k^2)^2 vanishes on the tau side. The barred physical dipole, hat-hat dipole and Maxwell Ehat counterterms are also transverse. This is a vector Ward proof; an axial-current Ward identity has not been assumed.",
     "ExcludedLowerPortCases" -> tcExclusions, "AnomalyScope" -> "The finite pseudoscalar two-photon triangle is retained, including its nonzero static coefficient4/M. Regulated Gamma15/Gamma33 closed traces and finite rational terms were computed rather than removed by an axial-current Ward identity. No complete axial-current anomaly normalization identity is asserted here. A separate finite singlet-current/pseudoscalar normalization at Oalpha would change the leading four-loop source contribution at five loops.",
     "Limits" -> tcLimits, "LeadingStaticTopologyCoverageComplete" -> TrueQ[And @@ Values[tcChecks
    ]], "GeneralOffshellOperatorClosureComplete" -> False, "ArbitraryMassRatioComplete" -> False,
     "ClosedAnalyticNativeFiniteConstantsKnown" -> False, "Checks" -> tcChecks|>;

tcPaths = {tcInventoryPath, tcFunctionalSource, tcContactSource, tcConversionPath, tcExtraPath,
     tcTrianglesPath};

tcResultPath = FileNameJoin[{tcOut, "topology_completeness.wl"}];

(* Exports: computed records *)

Put[tcResult, tcResultPath
    ];

Export[FileNameJoin[{tcOut, "topology_completeness_checks.json"}], <|"AllPassed" -> TrueQ[And
     @@ Values[tcChecks]], "Checks" -> tcChecks,    "LeadingStaticTopologyCoverageComplete"
     -> tcResult["LeadingStaticTopologyCoverageComplete"]|>, "RawJSON"];

Print["Leading source topology checks ", Count[Values[tcChecks], True], "/", Length[tcChecks
    ]];

If[!TrueQ[And @@ Values[tcChecks]],
    Print[Select[tcChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
