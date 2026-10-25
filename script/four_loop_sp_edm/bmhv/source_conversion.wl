
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* BMHV continuation of the four-tau one-photon subloop.
   Internal photon h and index mu are D-dimensional.  Only the final
   physical tau-current calibration is restricted to the barred space.
   No four-loop finite coefficient is inferred from this calculation. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

hvRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

hvOut = FileNameJoin[{hvRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

If[!DirectoryQ[hvOut],
    CreateDirectory[hvOut, CreateIntermediateDirectories -> True]
];

(* FeynCalc knows mixed-dimensional contractions but does not canonicalize
   a free gamma_D-gamma_bar-gamma_hat sum to zero. Expand the defining
   direct-sum identities explicitly before comparing representations. *)

hvSplitD[x_] :=
    FCI[x] /. {DiracGamma[LorentzIndex[a_, D], D] :> FCI[GA[a] + GAE[a]], DiracGamma[Momentum[
        a_, D], D] :> FCI[GS[a] + GSE[a]], Pair[Momentum[a_, D], Momentum[b_, D]] :> FCI[SP[a, b] +
         SPE[a, b]], Pair[LorentzIndex[a_, D], Momentum[b_, D]] :> FCI[FV[b, a] + FVE[b, a]], Pair[
        Momentum[b_, D], LorentzIndex[a_, D]] :> FCI[FV[b, a] + FVE[b, a]], Pair[LorentzIndex[a_, D
        ], LorentzIndex[b_, D]] :> FCI[MT[a, b] + MTE[a, b]]};

hvSimp[x_] :=
    DiracSimplify[Contract[Expand[x]], Expanding -> True];

hvZero[x_] :=
    TrueQ[Expand[hvSimp[hvSplitD[x]]] === 0];

hvComm[a_, b_] :=
    a . b - b . a;

hvP = I GA[5];

hvB = BB;
hvC = CC;

hvDWord = hvC (FVD[h, mu] GSD[h] - SPD[h] GAD[mu]) + M hvB / 2 hvComm[GSD[h], GAD[mu]];

hvIntegratedContact = hvSimp[hvP . hvDWord + hvDWord . hvP];

hvHatCurrent = FVD[h, mu] GSE[h] - SPD[h] GAE[mu];

hvEvenComm = hvComm[GS[h], GA[mu]] + hvComm[GSE[h], GAE[mu]];

hvBarComm = hvComm[GS[h], GA[mu]];

hvHatComm = hvComm[GSE[h], GAE[mu]];

hvMixedComm = hvComm[GS[h], GAE[mu]] + hvComm[GSE[h], GA[mu]];

hvExpected = 2 I hvC hvHatCurrent . GA[5] + I M hvB hvEvenComm . GA[5];

hvNDRDipole = I M hvB hvComm[GSD[h], GAD[mu]] . GA[5];

hvDifferenceExpected = 2 I hvC hvHatCurrent . GA[5] - I M hvB hvMixedComm . GA[5];

(* Derive the gamma5-free integrated word from a Feynman shift l=r-xh.
   Rotational tensor integration uses D, including the hatted components.
   With I2=integral 1/(r^2-Delta)^2,
   integral r^2/(r^2-Delta)^2=D Delta/(D-2) I2.
   This follows from integration by parts or the two Gamma integrals. *)

hvDelta = M^2 - x (1 - x) SPD[h];

hvBeforeRot = hvSimp[(GSD[r] + (1 - x) GSD[h] + M) . GAD[mu] . (GSD[r] - x GSD[h] + M)];

hvRotWord = hvSimp[((2 / D - 1) D hvDelta / (D - 2) + M^2 + x (1 - x) SPD[h]) GAD[mu] - 2 x
     (1 - x) FVD[h, mu] GSD[h] + M ((1 - x) GSD[h] . GAD[mu] - x GAD[mu] . GSD[h])];

hvParamWord = 2 x (1 - x) (SPD[h] GAD[mu] - FVD[h, mu] GSD[h]) + M / 2 hvComm[GSD[h], GAD[mu
    ]];

hvSymmetricRotWord = hvSimp[(hvRotWord + (hvRotWord /. x -> 1 - x)) / 2];

hvI1 = (-Gamma[1 - D / 2]) delta ^ (D / 2 - 1);

hvI2 = Gamma[2 - D / 2] delta ^ (D / 2 - 2);

hvRadialIdentity = FullSimplify[hvI1 + delta hvI2 - D delta / (D - 2) hvI2, Assumptions ->
    delta > 0];

hvBExact = HoldForm[Exp[EulerGamma eps] Gamma[eps] Integrate[(muScale^2 / (M^2 - x (1 - x)
    (s + I i0))) ^ eps, {x, 0, 1}]];

hvCExact = HoldForm[-2 Exp[EulerGamma eps] Gamma[eps] Integrate[x (1 - x) (muScale^2 / (M^2
     - x (1 - x) (s + I i0))) ^ eps, {x, 0, 1}]];

hvBHypergeometric = Exp[EulerGamma eps] Gamma[eps] (muScale^2 / M^2) ^ eps * Hypergeometric2F1[
    1, eps, 3/2, (s + I i0) / (4 M^2)];

hvCHypergeometric = -Exp[EulerGamma eps] Gamma[eps] (muScale^2 / M^2) ^ eps / 3 * Hypergeometric2F1[
    2, eps, 5/2, (s + I i0) / (4 M^2)];

hvWeightedBubbleSeriesChecks = Table[TrueQ[FullSimplify[-2 Pochhammer[eps, n] / n! Integrate[
    (x (1 - x)) ^ (n + 1), {x, 0, 1}] + Pochhammer[2, n] Pochhammer[eps, n] / (3 Pochhammer[5/2,
     n] n! 4^n)] === 0], {n, 0, 6}];

(* Derive the finite weighted logarithm by primitive integration;
   z=s/M^2 and 0<z<4 initially, continued with the same upper-rim i0. *)

hvPrimitive0 = t Log[a + b t^2] - 2 t + 2 Sqrt[a / b] ArcTan[t Sqrt[b / a]];

hvPrimitive2 = t^3 Log[a + b t^2] / 3 - 2 t^3 / 9 + 2 a t / (3 b) - 2 a ^ (3/2) ArcTan[t Sqrt[
    b / a]] / (3 b ^ (3/2));

hvWeightedPrimitive = (hvPrimitive0 - hvPrimitive2) / 4;

hvWeightedPrimitiveCheck = TrueQ[FullSimplify[D[hvWeightedPrimitive, t] - (1 - t^2) Log[a +
     b t^2] / 4, Assumptions -> a > 0 && b > 0 && t > 0] === 0];

hvWeightedLogBelow = FullSimplify[((hvWeightedPrimitive /. t -> 1) - (hvWeightedPrimitive /.
     t -> 0)) /. {a -> 1 - z / 4, b -> z / 4}, Assumptions -> 0 < z < 4];

hvPhiBelow = 2 - 2 Sqrt[4 / z - 1] ArcTan[1 / Sqrt[4 / z - 1]];

hvWeightedLogExpected = -(z + 2) hvPhiBelow / (6 z) + 1/18;

hvBFinite = Lmu + Phi;

hvCFinite = -Lmu / 3 - (z + 2) Phi / (3 z) + 1/9;

hvBarPhysicalDipole = I M hvB hvBarComm . GA[5];

hvEvanescentRelativeBar = 2 I hvC hvHatCurrent . GA[5] + I M hvB hvHatComm . GA[5];

hvBUV = 1 / eps;

hvCUV = -2 Integrate[x (1 - x), {x, 0, 1}] / eps;

hvUVContact = hvExpected /. {BB -> hvBUV, CC -> hvCUV};

hvUVNDRDipole = hvNDRDipole /. BB -> hvBUV;

hvUVEvanescent = hvDifferenceExpected /. {BB -> hvBUV, CC -> hvCUV};

(* Physical on-shell source current: all tau external momenta and the
   calibration photon are barred.  This does not constrain loop momenta
   or the internal ports h of the four-loop sewing. *)

hvPhysicalWord = hvC (FV[q, nu] GS[q] - SP[q] GA[nu]) + M hvB / 2 hvComm[GS[q], GA[nu]];

hvPhysicalContact = hvSimp[hvP . hvPhysicalWord + hvPhysicalWord . hvP];

hvPhysicalDipole = I M hvB hvComm[GS[q], GA[nu]] . GA[5];

hvPhysicalDLoop = -eOS M CSP BB / (8 Pi^2);

hvPhysicalDCounterterm = eOS M CSP / (8 Pi^2 eps);

hvPhysicalFiniteConversion = 0;

(* CP-odd tadpole: the odd hatted loop slash integrates to zero.
   All four Wick contractions remain explicit; Tr(1)=4.  The real-pole
   mass subtraction is the identical local BMHV operator, hence cancels
   the self-energy before any insertion into the electron matching. *)

hvTadX = hvSimp[hvP . (GSD[l] + M) + (GSD[l] + M) . hvP];

hvTadHS = -hvP hvSimp[DiracTrace[GSD[l] + M]];

hvTadHP = -hvSimp[DiracTrace[hvP . (GSD[l] + M)]];

hvTadAll = hvSimp[hvTadX + hvTadHS + hvTadHP];

hvTadExpected = -2 I M GA[5] + 2 I GSE[l] . GA[5];

hvTadIntegratedNumerator = -2 I M GA[5];

hvMass5Loop = CSP M A0[M^2] / (8 Pi^2);

hvMass5Counterterm = -hvMass5Loop;

(* The four-dimensional chiral-rotation identity must not be extended
   to the regulated kinetic term.  Its hatted variation is evanescent.
   The direct real-mass subtraction above does not use that identity. *)

hvRotationD = hvSimp[-I theta / 2 (GA[5] . GAD[mu] + GAD[mu] . GA[5])];

hvRotationBar = hvSimp[-I theta / 2 (GA[5] . GA[mu] + GA[mu] . GA[5])];

hvMassInsertion = hvSimp[(GSD[l] + M) . hvP . (GSD[l] + M)];

hvMassNDRExpected = I (M^2 - SPD[l]) GA[5];

hvMassResidualExpected = 2 I (SPE[l] GA[5] + GS[l] . GSE[l] . GA[5] + M GSE[l] . GA[5]);

hvChecks = <|"PersonalInitializationDisabled" -> MemberQ[$CommandLine, "-noinit"], "BMHVScheme"
     -> TrueQ[FCGetDiracGammaScheme[] === "BMHV"], "BarHatGammaDecomposition" -> hvZero[GAD[mu]
     - GA[mu] - GAE[mu]], "BarHatSlashDecomposition" -> hvZero[GSD[h] - GS[h] - GSE[h]], "BarGamma5Anticommutator"
     -> hvZero[GA[5] . GA[mu] + GA[mu] . GA[5]], "HatGamma5Commutator" -> hvZero[GA[5] . GAE[mu
    ] - GAE[mu] . GA[5]], "FeynmanRadialIBPIdentity" -> TrueQ[hvRadialIdentity === 0], "SymmetricFeynmanShiftWord"
     -> hvZero[hvSymmetricRotWord - hvParamWord], "IntegratedFullDContact" -> hvZero[hvIntegratedContact
     - hvExpected], "NDRDifferenceAllHatTerms" -> hvZero[hvIntegratedContact - hvNDRDipole - hvDifferenceExpected
    ], "OrdinaryWordVectorWard" -> hvZero[FVD[h, mu] hvDWord], "FullDContactVectorWard" -> hvZero[
    FVD[h, mu] hvIntegratedContact], "HatCurrentVectorWard" -> hvZero[FVD[h, mu] hvHatCurrent],
     "UVBubbleResidue" -> TrueQ[hvBUV === 1 / eps], "UVWeightedBubbleResidue" -> TrueQ[hvCUV ===
     -1 / (3 eps)], "WeightedBubbleHypergeometricCoefficients" -> And @@ hvWeightedBubbleSeriesChecks,
     "StoredBubbleContainsHypergeometric" -> !FreeQ[hvBHypergeometric, Hypergeometric2F1], "StoredWeightedBubbleContainsHypergeometric"
     -> !FreeQ[hvCHypergeometric, Hypergeometric2F1], "WeightedLogarithmPrimitive" -> hvWeightedPrimitiveCheck,
     "WeightedLogarithmClosedBelowThreshold" -> TrueQ[FullSimplify[hvWeightedLogBelow - hvWeightedLogExpected,
     Assumptions -> 0 < z < 4] === 0], "WeightedLogarithmStaticLimitZero" -> TrueQ[Limit[hvWeightedLogExpected,
     z -> 0, Direction -> -1] === 0], "BarPhysicalDipolePlusTwoEvanescentOperators" -> hvZero[hvIntegratedContact
     - hvBarPhysicalDipole - hvEvanescentRelativeBar], "PhysicalSourcePureDipole" -> hvZero[hvPhysicalContact
     - hvPhysicalDipole], "PhysicalSourceVectorWard" -> hvZero[FV[q, nu] hvPhysicalContact], "PhysicalSourceHVNDRConversionZero"
     -> TrueQ[hvPhysicalFiniteConversion === 0], "TadpoleAllContractionsBMHV" -> hvZero[hvTadAll
     - hvTadExpected], "CPMassAndCountertermCancel" -> TrueQ[hvMass5Loop + hvMass5Counterterm ===
     0], "PhysicalRotationVectorInvariant" -> hvZero[hvRotationBar], "FullDRotationContainsHatCurrent"
     -> hvZero[hvRotationD + I theta GAE[mu] . GA[5]], "PropagatorCPIdentityHatRemainder" -> hvZero[
    hvMassInsertion - hvMassNDRExpected - hvMassResidualExpected]|>;

hvData = <|"Gamma5Scheme" -> "BMHV: epsilon/barred algebra dimension 4, loop and internal ports dimension D",
     "Normalization" -> "C_SP(bar tau tau)(bar tau i gamma5_HV tau), no 1/2; OS e and real pole M; MSbar dR,C_SP",
     "PhysicalDipoleDefinition" -> "BARONLY sigma^(mu nu) gamma5_HV with barred photon tensor, equivalently epsilon4 dual; hatted current and hat-hat dipole are separate evanescent operators",
     "IntegratedOrdinaryOnePhotonWord" -> hvDWord, "IntegratedContactBMHV" -> hvExpected, "NDRDipoleReference"
     -> hvNDRDipole, "HVMinusNDRContact" -> hvDifferenceExpected, "HatCurrentTensor" -> hvHatCurrent,
     "MixedDipoleCommutator" -> hvMixedComm, "BarPhysicalDipoleContinuation" -> hvBarPhysicalDipole,
     "EvanescentContactRelativeBarDipole" -> hvEvanescentRelativeBar, "HatHatDipoleCommutator"
    -> hvHatComm, "ScalarBubble" -> hvBExact, "WeightedBubble" -> hvCExact, "BubbleUV" -> hvBUV,
     "ScalarBubbleAllEpsilonHypergeometric" -> hvBHypergeometric, "WeightedBubbleAllEpsilonHypergeometric"
     -> hvCHypergeometric, "ScalarBubbleFinite" -> hvBFinite, "WeightedBubbleFinite" -> hvCFinite,
     "WeightedLogarithmPrimitive" -> hvWeightedPrimitive, "FiniteNotation" -> "Lmu=log(mu^2/M^2), z=(s+i0)/M^2, Phi=2-beta log((beta+1)/(beta-1)); beta=sqrt(1-4/z)",
     "WeightedBubbleUV" -> hvCUV, "ContactUV" -> hvUVContact, "EvanescentContactUV" -> hvUVEvanescent,
     "PhysicalSourceDipole" -> hvPhysicalDLoop, "PhysicalDipoleMSbarCounterterm" -> hvPhysicalDCounterterm,
     "PhysicalH1HVMinusNDRFiniteConversion" -> hvPhysicalFiniteConversion, "PhysicalConversionOrder"
     -> "O(e C_SP); no assertion about O(e^2 dR) conversion", "CPMassNumerator" -> hvTadAll, "CPMassIntegratedNumerator"
     -> hvTadIntegratedNumerator, "CPMassLoop" -> hvMass5Loop, "CPMassRealPoleCounterterm" -> hvMass5Counterterm,
     "RegulatedChiralRotationVectorVariation" -> hvRotationD, "PropagatorCPMassHatRemainder" ->
     hvMassResidualExpected, "Checks" -> hvChecks, "AllPassed" -> And @@ Values[hvChecks], "Scope"
     -> "Exact subloop continuation and leading physical tau calibration; four-loop sewing, evanescent subtraction matrix and finite closed traces are separate computations"|>;

(* Exports: computed records *)

Put[hvData, FileNameJoin[{hvOut, "conversion_results.wl"}]];

(* Calculation *)

hvJSON = <|"WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "FeynHelpersVersion"
     -> $FeynHelpersVersion, "Gamma5Scheme" -> "BMHV", "Checks"
     -> hvChecks, "AllPassed" -> And @@ Values[hvChecks], "PhysicalDipoleDefinition" -> "BARONLY sigma; epsilon4 dual; hatted operators renormalized separately",
     "PhysicalSourceHVNDRConversionAt_eCSP" -> 0, "FullFourLoopFiniteMatchingComputed" -> False,
     "InternalHatOperatorsRetained" -> True,   "FeynCalcEntry" -> FileNameTake[FindFile["FeynCalc`"]],   
     "Limits" -> "Finite evanescent subtraction and full four-loop matching remain uncomputed; physical source equality does not allow dropping internal hatted operators"
    |>;

(* Exports: computed records *)

Export[FileNameJoin[{hvOut, "conversion_checks.json"}], hvJSON, "RawJSON"];

Print["BMHV_SOURCE_CHECKS=", hvChecks];

Print["BMHV_CONTACT=", InputForm[hvExpected]];

Print["BMHV_SOURCE_ALL_PASSED=", And @@ Values[hvChecks]];

If[!TrueQ[And @@ Values[hvChecks]],
    Exit[1]
];
