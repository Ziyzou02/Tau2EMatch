(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Actual Gamma15 source -> mixed E3_h1/E3_h3 two-loop pole.
   The H1 bubble has been integrated first, retaining all eps. The local
   UV exchange box uses an auxiliary photon mass only after the massless
   longitudinal electron attachment pair is shown to cancel. No physical
   EDM Ward quotient or finite axial-current condition is substituted. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

msRoot = Nest[DirectoryName, $InputFileName, 4];

msOut = FileNameJoin[{msRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

(* Imports: packages and retained inputs *)

msSubloop = Get[FileNameJoin[{msOut, "evan13_subloop.wl"}]];

msMixed = Get[FileNameJoin[{msOut, "mixed_forest.wl"}]];

(* Degree-zero external-momentum Taylor term, h=-k at the source.
   The two electron attachment orders have intermediate momenta +k,-k.
   At each fixed tau attachment the tau-side slashhat h and C(k²) agree.
   No gamma5 is commuted through a D-dimensional gamma. *)

(* Calculation *)

msElectronB = (-GSD[k]) . (-GSD[k]) . GAD[al] / SPD[k];

msElectronA = GAD[al] . GSD[k] . (-GSD[k]) / SPD[k];

msPair = DiracSimplify[Contract[FCI[msElectronA + msElectronB]]];

msA = DiracSimplify[Contract[FCI[msElectronA]]];

msB = DiracSimplify[Contract[FCI[msElectronB]]];

(* The exchange photon is assigned an auxiliary Euclidean mass mI.
   After k_mu k_nu ->gD_mu_nu k²/D the common scalar integrand is
   (k²)^(-1-sigma)/(k²+mI²). Schwinger/Feynman integration gives J. *)

msOuter[sigma_] :=
    Gamma[1 - eps - sigma] Gamma[eps + sigma] / Gamma[2 - eps];

msLIR = Log[mu^2 / mI^2];

msBare = -2 Exp[2 EulerGamma eps + 2 eps ellIR] Gamma[eps] Beta[2 - eps, 2 - eps] msOuter[eps
    ];

msH1Forest = Exp[EulerGamma eps + eps ellIR] msOuter[0] / (3 eps);

msRPrime = msBare + msH1Forest;

msBarePole = FullSimplify[Normal[Series[FunctionExpand[msBare], {eps, 0, -1}]]];

msForestPole = FullSimplify[Normal[Series[FunctionExpand[msH1Forest], {eps, 0, -1}]]];

msRPrimeSeries = FullSimplify[Series[FunctionExpand[msRPrime], {eps, 0, 0}]];

msRPrimePole = FullSimplify[Normal[Series[FunctionExpand[msRPrime], {eps, 0, -1}]]];

msK = 2 eOS^4 CSP / (16 Pi^2) ^ 2;

msOneHatRPrime = msK 2 / (3 (4 - 2 eps)) msRPrime;

msThreeHatRPrime = msK 2 / (4 - 2 eps) msRPrime;

msOneHatCT = -FullSimplify[Normal[Series[FunctionExpand[msOneHatRPrime], {eps, 0, -1}]]];

msThreeHatCT = -FullSimplify[Normal[Series[FunctionExpand[msThreeHatRPrime], {eps, 0, -1}]]
    ];

msPref = eOS^4 CSP / (16 Pi^2) ^ 2;

msCT1Expected = msPref (-1 / (18 eps^2) + 1 / (108 eps));

msCT3Expected = msPref (-1 / (6 eps^2) + 1 / (36 eps));

msBeta1 = 4 FullSimplify[Coefficient[Expand[msOneHatCT], eps, -1]];

msBeta3 = 4 FullSimplify[Coefficient[Expand[msThreeHatCT], eps, -1]];

msCEBeta = msSubloop["EhatSourceBeta"];

(* The pole consistency follows from the already calculated CE source
   beta and Ehat->E3 one-loop CT. This checks the double pole only. *)

msCECT1 = msMixed["EhatToE3OneHatCounterterm"];

msNestedRG = FullSimplify[-4 Coefficient[Expand[msOneHatCT], eps, -2] + Coefficient[Expand[
    D[msCECT1, CE] msCEBeta], eps, -1]];

msSchwingerBeta = Gamma[1 - eps - sigma] Gamma[eps + sigma] / Gamma[2 - eps];

msRadialBeta = Beta[1 - eps - sigma, eps + sigma] / Gamma[2 - eps];

msChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV",  "UVLongitudinalFirstElectronAttachmentMinusGamma" -> DiracSimplify[
    msA + FCI[GAD[al]]] === 0, "UVLongitudinalSecondElectronAttachmentPlusGamma" -> DiracSimplify[
    msB - FCI[GAD[al]]] === 0, "UVLongitudinalPairCancelsAtEachTauAttachment" -> msPair === 0,
    "OuterAuxiliaryMassRadialBetaDerivation" -> TrueQ[FullSimplify[msSchwingerBeta - msRadialBeta
    ] === 0], "BareSourceBubbleOuterUVDoubleAndSimplePole" -> TrueQ[FullSimplify[msBarePole - (
    -1 / (6 eps^2) - (ellIR / 3 + 4/9) / eps)] === 0], "H1CountertermForestOuterUVDoubleAndSimplePole"
     -> TrueQ[FullSimplify[msForestPole - (1 / (3 eps^2) + (ellIR + 1) / (3 eps))] === 0], "RPrimeAuxiliaryMassLogCancelsFromPoles"
     -> FreeQ[msRPrimePole, ellIR], "RPrimeScalarPoles" -> TrueQ[FullSimplify[msRPrimePole - 1
    / (6 eps^2) + 1 / (9 eps)] === 0], "OneHatSourceCountertermActualDBox" -> TrueQ[FullSimplify[
    msOneHatCT - msCT1Expected] === 0], "ThreeHatSourceCountertermActualDBox" -> TrueQ[FullSimplify[
    msThreeHatCT - msCT3Expected] === 0], "OneHatDoublePoleRenormalizationGroupConsistency" ->
    msNestedRG === 0, "NewSimplePoleNotDeterminedByOneLoopRG" -> TrueQ[FullSimplify[msBeta1 - msPref
     / 27] === 0]|>;

msResult = <|"Scope" -> "Actual leading dimension-six UV pole of Gamma15 source -> mixed E3, in the explicit original-HV-current basis modulo derivative/EOM operators",
     "SourceConvention" -> "OSP=CSP (bar tau tau)(bar tau i gamma5HV tau), no1/2; physical EDM barred; CE current and E3_h1/h3 are independent evanescent operators",
     "UVLongitudinalElectronWords" -> {msElectronA, msElectronB}, "UVLongitudinalSum" -> msPair,
     "UVLongitudinalProofDomain" -> "Degree-zero external-momentum Taylor coefficient of the mixed tau/e UV graph; source h=-k, intermediate electron momenta +k,-k. The pair cancels at each fixed tau attachment with identical C(k²). No claim about the complete nonlocal off-shell Green function or all EOM counterterms.",
     "MasslessSourceBubbleCoefficient" -> -2 Exp[EulerGamma eps] Gamma[eps] Beta[2 - eps, 2 - eps
    ] (mu^2 / H) ^ eps, "AuxiliaryMassOuterRadialGamma" -> msOuter[sigma], "BareSourceWeightedBox"
     -> msBare, "H1SubtractionForest" -> msH1Forest, "RPrimeScalarExact" -> msRPrime, "RPrimeScalarLaurent"
     -> msRPrimeSeries, "RPrimeScalarPoles" -> msRPrimePole, "ActualDOneHatBoxWeight" -> 2 / (3
     D), "ActualDThreeHatBoxWeight" -> 2 / D, "SPToE3OneHatCountertermGamma15" -> msOneHatCT, "SPToE3ThreeHatCountertermGamma15"
     -> msThreeHatCT, "SPToE3OneHatBetaGamma15" -> msBeta1, "SPToE3ThreeHatBetaGamma15" -> msBeta3,
     "OneHatDoublePoleRGResidual" -> msNestedRG, "CouplingPowerCounting" -> "The direct SP->E3 coefficient carries e^4 CSP and two loops. Relative to E3's mu^(2eps), its bare e^4 CSP factor carries four extra eps powers; the simple MS pole therefore gives beta=4*residue. H1 CE subtraction and Ehat->E3 subdivergence fix the nested double pole independently.",
     "Outstanding" -> {"Gamma33 direct SP->E3 contribution must be added", "Derivative/EOM off-shell basis closure is not computed",
     "E3 cograph through sufficient eps and physical electron-dipole R subtraction remain"}, "FullOffshellMixedADMComputed"
     -> False, "CompleteGamma15RSubtraction" -> False, "CompleteFourLoopMatching" -> False, "Checks"
     -> msChecks, "AllPassed" -> And @@ Values[msChecks] |>;

(* Exports: computed records *)

Put[msResult, FileNameJoin[{msOut, "evan13_mixed_source.wl"}]];

Export[FileNameJoin[{msOut, "evan13_mixed_source_checks.json"}], <|"Scope" -> msResult["Scope"
    ], "Checks" -> msChecks, "AllPassed" -> And @@ Values[msChecks],    "CompleteGamma15RSubtraction" -> False, "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["EVAN13_MIXED_SOURCE_CHECKS=", msChecks];

Print["EVAN13_MIXED_SOURCE_COUNTERTERMS=", {msOneHatCT, msThreeHatCT}];

If[!TrueQ[And @@ Values[msChecks]],
    Exit[2]
];
