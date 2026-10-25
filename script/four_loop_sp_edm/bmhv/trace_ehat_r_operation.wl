(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Independent compact Gamma-master R-operation for the actual Ehat matrix.
   Proper E3 subtraction and the overall physical EDM MS subtraction have
   different canonical epsilon weights. No attachment factor is adjusted. *)

ClearAll["Global`*"];

(* Calculation *)

erRoot = Nest[DirectoryName, $InputFileName, 4];

erOut = FileNameJoin[{erRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

erPaths = FileNameJoin[{erOut, #}]& /@ {"trace_ehat_integrated.wl",
    "trace_ehat_ibp_results.wl", "mixed_feedback_all_eps.wl",
    "mixed_forest.wl", "mixed_forests_all_eps.wl"};

(* Imports: packages and retained inputs *)

erBare = Get[erPaths[[1]]];

erIBP = Get[erPaths[[2]]];
erE3 = Get[erPaths[[3]]];

erForest = Get[erPaths[[4]]];

erPeer = Get[erPaths[[5]]];

Get[FileNameJoin[{erRoot, "script", "three_loop_tau_edm", "master_integrals.wl"}]];

(* Calculation *)

erRawCombined = Together[erIBP["ReducedSectors"]["Mass"] + 2 erIBP["ReducedSectors"]["Momentum"
    ]];

erMasterCalls = DeleteDuplicates[Cases[erRawCombined, h_[basis_, indices__Integer] /;
SymbolName[
    h] === "j", Infinity]];

erGammaRecord[call_] :=
    Module[{indices = Rest[List @@ call], name, exact, phase, coefficient},
        {name, exact} =
            Switch[indices,
                {0, 0, 0, 1, 1, 1},
                    {"TadpoleProduct", FourLoop`ThreeLoopEDMMasters`TadpoleProductExact[1,
                        eps]},
                {0, 1, 1, 1, 1, 0},
                    {"Basketball", FourLoop`ThreeLoopEDMMasters`BasketballExact[1, eps]},
                _,
                    Abort[]
            ];
        phase = I^3 (-1) ^ Total[indices];
        coefficient = Factor[(Coefficient[Expand[erRawCombined], call] /. d -> 4 - 2 eps) phase
            ];
        <|"Name" -> name, "Indices" -> indices, "RationalCoefficient" -> coefficient, "ExactGammaMaster"
             -> exact|>
    ];

erGammaRecords = erGammaRecord /@ erMasterCalls;

erCompactRaw = Exp[3 eps (EulerGamma - L)] Total[#1["RationalCoefficient"] #1["ExactGammaMaster"
    ]& /@ erGammaRecords];

erF3Exact = FullSimplify[erE3["ExactOutgoingDipoleCoefficient"] /. muScale -> M Exp[-L / 2],
     Assumptions -> M > 0 && Element[{L, eps}, Reals]];

erF3Series = FullSimplify[Series[erF3Exact, {eps, 0, 3}], Assumptions -> Element[L, Reals]];

erF3Second = FullSimplify[SeriesCoefficient[erF3Series, 2]];

(* G=e^6 me CE/(16pi^2)^3. The independently derived phase gives bare/G=-2 Jraw. *)

erBareSeries = FullSimplify[-2 erBare["RawMassPlusTwiceMomentumSeries"]];

erForestExact = -erF3Exact / (6 eps);

erForestSeries = FullSimplify[Series[erForestExact, {eps, 0, 2}]];

erRPrime = FullSimplify[erBareSeries + erForestSeries];

erOverallCT = -SeriesCoefficient[erRPrime, -1] / eps;

erRenormalized = FullSimplify[erRPrime + erOverallCT];

erFinite = FullSimplify[SeriesCoefficient[erRenormalized, 0]];

erEpsilonOne = FullSimplify[SeriesCoefficient[erRenormalized, 1]];

erEpsilonTwo = FullSimplify[SeriesCoefficient[erRenormalized, 2]];

erMuPowers = <|"e" -> 1, "CE" -> 1, "CE3" -> 2, "de" -> 1|>;

erMixedWeight = 3 erMuPowers["e"] + erMuPowers["CE"] - erMuPowers["CE3"];

erOverallWeight = 6 erMuPowers["e"] + erMuPowers["CE"] - erMuPowers["de"];

erBetaMixedCoefficient = erMixedWeight (-1/6);

erBetaPhysicalCoefficient = FullSimplify[erOverallWeight eps erOverallCT];

erDGBeta = FullSimplify[erBetaPhysicalCoefficient + erF3Series[[3, 1]] erBetaMixedCoefficient
    ];

erInnerRadial = Integrate[u ^ (-1 - 2 eps) Integrate[v ^ (-1 - eps), {v, u, Infinity}, Assumptions
     -> eps > 0 && u >= 1], {u, 1, Infinity}, Assumptions -> eps > 0];

erCographRadial = Integrate[u ^ (-1 - 2 eps), {u, 1, Infinity}, Assumptions -> eps > 0];

erRatio = FullSimplify[erInnerRadial / (erCographRadial / eps)];

erChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],     "CompactTwoGammaMastersExact"
     -> FullSimplify[erCompactRaw - erBare["ExactGammaExpression"]] === 0, "E3EpsilonTwoCoefficient"
     -> Expand[erF3Second - (70 + 4 Pi^2 + 72 L + 48 L^2)] === 0, "ProperForestCountertermExactlyMinusOneSixth"
     -> FullSimplify[erForest["EhatToE3OneHatCounterterm"] / (eOS^3 CE / (16 Pi^2))] === -1 / (
    6 eps), "OrderedBareToForestRatioTwoThirds" -> erRatio === 2/3, "BarePoleMatchesIndependentRadialRatio"
     -> SeriesCoefficient[erBareSeries, -1] === 4 erRatio, "OnlySimplePoleAfterProperForest" ->
     And @@ (SeriesCoefficient[erRPrime, #] === 0& /@ {-3, -2}), "OverallPhysicalMSCounterterm"
     -> erOverallCT === 4 / (3 eps), "RenormalizedMatrixPoleFree" -> And @@ (SeriesCoefficient[
    erRenormalized, #] === 0& /@ {-3, -2, -1}), "FiniteMatrixIndependentOfScale" -> erFinite ===
     23/9 + 48 Zeta[3] && FreeQ[erFinite, L], "EpsilonOneRetainedExactly" -> Expand[erEpsilonOne
     - (-1313/54 - 5 L / 3 + 4 L^2 - 12 Pi^4 / 5 + (376/3 - 144 L) Zeta[3])] === 0, "IndependentPeerRFiniteAgreement"
     -> FullSimplify[erPeer["EhatMSRenormalizedFiniteDipoleMatrixElement"] / (eOS^6 m CE / (16
    Pi^2) ^ 3)] === erFinite, "CanonicalMixedAndOverallWeights" -> {erMixedWeight, erOverallWeight
    } === {2, 6}, "PhysicalMSBetaAndE3DGBetaCancel" -> erBetaPhysicalCoefficient === 8 && erDGBeta
     === 0|>;

erResult = <|"Scope" -> "Actual leading local Ehat three-loop BMHV matrix after proper E3 and overall physical EDM MS subtraction; not full C_SP four-loop matching",
     "MSbarLogConvention" -> "L=log(M^2/mu^2)", "PrefactorG" -> eOS^6 m CE / (16 Pi^2) ^ 3, "CompactRawGammaMasters"
     -> erGammaRecords, "CompactRawExactGammaExpression" -> erCompactRaw, "BareSeriesPerG" -> erBareSeries,
     "ProperE3ForestExactPerG" -> erForestExact, "ProperE3ForestSeriesPerG" -> erForestSeries,
    "RPrimeSeriesPerG" -> erRPrime, "OverallPhysicalElectronDipoleMSCountertermPerG" -> erOverallCT,
     "RenormalizedSeriesPerG" -> erRenormalized, "FinitePerG" -> erFinite, "EpsilonOnePerG" ->
    erEpsilonOne, "EpsilonTwoPerG" -> erEpsilonTwo, "FinitePerMeCEAlphaPiCubed" -> erFinite / 64,
     "FiniteDGConversionToElectronDipolePerG" -> -erFinite, "CanonicalMuPowers" -> erMuPowers,
    "MixedCountertermCanonicalEpsilonWeight" -> erMixedWeight, "OverallPhysicalCountertermCanonicalEpsilonWeight"
     -> erOverallWeight, "MSPhysicalElectronDipoleBetaPerG" -> erBetaPhysicalCoefficient, "MixedE3BetaTimesFiniteMatrixPerG"
     -> erF3Series[[3, 1]] erBetaMixedCoefficient, "PhysicalBetaAfterE3DGConversionPerG" -> erDGBeta,
     "NestedRadialIntegrals" -> {erInnerRadial, erCographRadial}, "NestedRadialBareToForestRatio"
     -> erRatio, "RSubtractedPhysicalEhatMatrixComputed" -> And @@ Values[erChecks], "CompleteFourLoopMatching"
     -> False, "Checks" -> erChecks|>;

erResultPath = FileNameJoin[{erOut, "trace_ehat_r_operation.wl"}];

(* Exports: computed records *)

Put[erResult, erResultPath
    ];

Export[FileNameJoin[{erOut, "trace_ehat_r_operation_checks.json"}], <|"AllPassed" -> And @@
     Values[erChecks], "Checks" -> erChecks,    "CompleteFourLoopMatching" -> False|>,
     "RawJSON"];

Print["Independent Ehat R-operation checks ", Count[Values[erChecks], True], "/", Length[erChecks
    ]];

Print["Ehat finite/G: ", erFinite];
Print["Ehat epsilon-one/G: ", erEpsilonOne];

If[!And @@ Values[erChecks],
    Print[Select[erChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
