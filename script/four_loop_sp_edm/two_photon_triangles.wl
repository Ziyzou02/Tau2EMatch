(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact two-photon scalar/pseudoscalar tau subloops for the 2+2 class.
   Full scalar tensor: symbolic-D TID/PV and covariant Feynman parameters.
   Soft-photon form factors: derived after the linear q coefficient is taken.
   This is a subloop result, not an evaluation of the remaining electron integral. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

DataType[eta, FCVariable] = True;

DataType[y, FCVariable] = True;

DataType[z, FCVariable] = True;

triRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

triOut = FileNameJoin[{triRoot, "numer_out", "four_loop_sp_edm"}];

If[!DirectoryQ[triOut],
    CreateDirectory[triOut, CreateIntermediateDirectories -> True]
];


triZero[x_] :=
    TrueQ[Together[Contract[ExpandScalarProduct[Expand[x]]]] === 0];

triN[v_] :=
    GSD[v] + M;

SPD[ka, ka] = sa;
SPD[kb, kb] = sb;
SPD[ka, kb] = kab;

triK2 = sa + sb + 2 kab;

triDenA = FAD[{l, M}, {l + ka, M}, {l + ka + kb, M}];

triDenB = FAD[{l, M}, {l + kb, M}, {l + ka + kb, M}];

triNumA = DiracSimplify[DiracTrace[triN[l + ka + kb] . GAD[b] . triN[l + ka] . GAD[a] . triN[
    l]], DiracTraceEvaluate -> True];

triNumB = DiracSimplify[DiracTrace[triN[l + ka + kb] . GAD[a] . triN[l + kb] . GAD[b] . triN[
    l]], DiracTraceEvaluate -> True];

triStarted = AbsoluteTime[];

triScalarPV = TID[triNumA triDenA + triNumB triDenB, l, ToPaVe -> True] / (I Pi^2);

triScalarPVSeconds = AbsoluteTime[] - triStarted;

triWardA = Together[Contract[FVD[ka, a] triScalarPV]];

triWardB = Together[Contract[FVD[kb, b] triScalarPV]];

triPolyRules = {Pair[LorentzIndex[a, D], LorentzIndex[b, D]] -> gg, Pair[LorentzIndex[a, D],
     Momentum[ka, D]] -> a1, Pair[LorentzIndex[a, D], Momentum[kb, D]] -> a2, Pair[LorentzIndex[
    b, D], Momentum[ka, D]] -> b1, Pair[LorentzIndex[b, D], Momentum[kb, D]] -> b2};

triPoly = triScalarPV /. triPolyRules;

triF1 = Together[-Coefficient[Coefficient[triPoly, a2], b1]];

triF2 = Together[Coefficient[Coefficient[triPoly, a1], b2] / kab];

triT1 = kab MTD[a, b] - FVD[kb, a] FVD[ka, b];

triT2 = sa sb MTD[a, b] + kab FVD[ka, a] FVD[kb, b] - sb FVD[ka, a] FVD[ka, b] - sa FVD[kb,
     a] FVD[kb, b];

triBasisCheck = triZero[triScalarPV - triF1 triT1 - triF2 triT2];

(* Covariant shift l=r-v. The r-even numerator is 4M[(4/D-1)r^2 g+R].
   Integrating the r^2 term before D->4 gives the required rational term.
   Normalization: integral d^D l/(i pi^2), then (2pi)^(2eps) when converted
   to the conventional i/(16pi^2) loop normalization as in the tau current. *)

triVA = y ka + z (ka + kb);
triVB = y kb + z (ka + kb);

triShiftedA = ExpandScalarProduct[DiracSimplify[DiracTrace[triN[eta r - triVA + ka + kb] .
    GAD[b] . triN[eta r - triVA + ka] . GAD[a] . triN[eta r - triVA]], DiracTraceEvaluate -> True
    ]] / (4 M);

triShiftedB = ExpandScalarProduct[DiracSimplify[DiracTrace[triN[eta r - triVB + ka + kb] .
    GAD[a] . triN[eta r - triVB + kb] . GAD[b] . triN[eta r - triVB]], DiracTraceEvaluate -> True
    ]] / (4 M);

triRA = Simplify[Coefficient[triShiftedA, eta, 0]];

triRB = Simplify[Coefficient[triShiftedB, eta, 0]];

triQuadraticExpected = 4 FVD[r, a] FVD[r, b] - SPD[r] MTD[a, b];

triQuadraticCheck = triZero[Coefficient[triShiftedA, eta, 2] - triQuadraticExpected] && triZero[
    Coefficient[triShiftedB, eta, 2] - triQuadraticExpected];

triDeltaA = M^2 - (1 - y - z) y sa - y z sb - (1 - y - z) z triK2;

triDeltaB = M^2 - (1 - y - z) y sb - y z sa - (1 - y - z) z triK2;

triRationalIdentity = FullSimplify[(4 / (4 - 2 eps) - 1) (1 - eps / 2) Gamma[eps] - Gamma[1
     + eps] / 2];

triScalarParameterD = 4 M Gamma[1 + eps] (4 Pi muR^2) ^ eps Inactive[Integrate][MTD[a, b] triDeltaA
     ^ -eps - triRA triDeltaA ^ (-1 - eps) + MTD[a, b] triDeltaB ^ -eps - triRB triDeltaB ^ (-1
     - eps), {y, 0, 1}, {z, 0, 1 - y}];

triScalarParameter4 = triScalarParameterD /. eps -> 0;

(* Pseudoscalar numerator: only terms with four ordinary gamma matrices
   survive. This finite subloop has no anomalous axial-current insertion;
   the epsilon normalization is calibrated by the explicit trace below. *)

triNP[v_] :=
    GS[v] + M;

triPNumA = DiracSimplify[DiracTrace[(I GA[5]) . triNP[l + ka + kb] . GA[b] . triNP[l + ka]
    . GA[a] . triNP[l]], DiracTraceEvaluate -> True];

triPNumB = DiracSimplify[DiracTrace[(I GA[5]) . triNP[l + ka + kb] . GA[a] . triNP[l + kb]
    . GA[b] . triNP[l]], DiracTraceEvaluate -> True];

triEpsilon = LC[a, b][ka, kb];

triPNumCheck = TrueQ[Contract[triPNumA + 4 M triEpsilon] === 0] && TrueQ[Contract[triPNumB
    + 4 M triEpsilon] === 0];

triCPV = Simplify[TID[triDenA, l, ToPaVe -> True] / (I Pi^2)];

triCPVCheck = TrueQ[triCPV === C0[sa, sb, triK2, M^2, M^2, M^2]];

triPseudoscalarPV = -8 M triEpsilon triCPV;

triPseudoscalarParameterD = 8 M Gamma[1 + eps] (4 Pi muR^2) ^ eps triEpsilon Inactive[Integrate
    ][triDeltaA ^ (-1 - eps), {y, 0, 1}, {z, 0, 1 - y}];

(* Exact symbolic-D soft-q scalar projection with both photon orders.
   Take the linear coefficient before any q->0 substitution. *)

SPD[k, k] = s;
SPD[q, q] = 0;
SPD[k, q] = t;

triSoftNumA = ExpandScalarProduct[DiracSimplify[DiracTrace[triN[l + k + eta q] . GAD[c] . triN[
    l + eta q] . GAD[c] . triN[l]], DiracTraceEvaluate -> True]];

triSoftNumB = ExpandScalarProduct[DiracSimplify[DiracTrace[triN[l + k + eta q] . GAD[c] . triN[
    l + k] . GAD[c] . triN[l]], DiracTraceEvaluate -> True]];

triSoftA = (D[triSoftNumA, eta] /. eta -> 0) FAD[{l, M, 2}, {l + k, M}] - (triSoftNumA /. eta
     -> 0) 2 (SPD[l, q] FAD[{l, M, 3}, {l + k, M}] + (SPD[l, q] + t) FAD[{l, M, 2}, {l + k, M,
    2}]);

triSoftB = (D[triSoftNumB, eta] /. eta -> 0) FAD[{l, M}, {l + k, M, 2}] - (triSoftNumB /. eta
     -> 0) 2 (SPD[l, q] + t) FAD[{l, M}, {l + k, M, 3}];

triSoftScalarPV = Together[TID[triSoftA + triSoftB, l, ToPaVe -> True] / (I Pi^2 (D - 1) t)
    ];

triSoftExpectedPV = M / (D - 1) (8 (2 - D) / s (B0[0, M^2, M^2] - B0[s, M^2, M^2]) - 16 C0[
    0, s, s, M^2, M^2, M^2] - 4 (4 M^2 - s) D0[0, s, 0, s, s, s, M^2, M^2, M^2, M^2]);

triSoftPVCheck = Together[triSoftScalarPV - triSoftExpectedPV] === 0;

(* Parameter reduction by two integration-by-parts identities, with nonzero
   boundary values. U=integral Delta^-eps, J=integral Delta^(-1-eps),
   J1=integral u(1-u)Delta^(-2-eps); v0=M^(-2eps). *)

triDeltaSoft = M^2 - s u (1 - u);

triIBPPrimitive0 = (2 u - 1) triDeltaSoft ^ -eps;

triIBPPrimitive1 = (2 u - 1) triDeltaSoft ^ (-1 - eps);

triIBPDerivative0 = 2 triDeltaSoft ^ -eps - eps s (2 u - 1) ^ 2 triDeltaSoft ^ (-1 - eps);

triIBPDerivative1 = 2 triDeltaSoft ^ (-1 - eps) - (1 + eps) s (2 u - 1) ^ 2 triDeltaSoft ^ (
    -2 - eps);

triIBPCheck = And @@ (TrueQ[FullSimplify[#, Assumptions -> {M > 0, s < 0, 0 < u < 1}] === 0
    ]& /@ {D[triIBPPrimitive0, u] - triIBPDerivative0, D[triIBPPrimitive1, u] - triIBPDerivative1
    });

triSoftMoments = M Gamma[1 + eps] / (3 - 2 eps) (8 (-2 + 2 eps) / s (v0 - uu) / eps + 8 jj
    - 4 (4 M^2 - s) (1 + eps) jj1);

triMomentRules = First[Solve[{2 v0 == (2 - 4 eps) uu + eps (4 M^2 - s) jj, 2 v0 == (2 M^2 -
     (1 + eps) s) jj + (1 + eps) s (4 M^2 - s) jj1}, {v0, jj1}]];

triSoftExpectedMoments = 4 M Gamma[1 + eps] / s (2 uu + (s - 2 M^2) jj);

triSoftMomentCheck = FullSimplify[(triSoftMoments /. triMomentRules) - triSoftExpectedMoments
    ] === 0;

triSoftScalarParameterD = 4 M Gamma[1 + eps] (4 Pi muR^2) ^ eps Inactive[Integrate][(1 - 2
    u (1 - u)) triDeltaSoft ^ (-1 - eps), {u, 0, 1}];

triSoftPseudoscalarParameterD = 4 M Gamma[1 + eps] (4 Pi muR^2) ^ eps Inactive[Integrate][triDeltaSoft
     ^ (-1 - eps), {u, 0, 1}];

(* Closed finite spacelike form, analytic continuation by s+i0.
   Use tE=-s/M^2>0; this is the actual subloop range in the static matching. *)

triJ0Spacelike = 4 ArcTanh[Sqrt[tE / (tE + 4)]] / (M^2 Sqrt[tE (tE + 4)]);

triJ0Primitive = 2 ArcTanh[(2 u - 1) Sqrt[tE / (tE + 4)]] / (M^2 Sqrt[tE (tE + 4)]);

triJ0PrimitiveCheck = TrueQ[FullSimplify[D[triJ0Primitive, u] - 1 / (M^2 (1 + tE u (1 - u))
    ), Assumptions -> {M > 0, tE > 0, 0 < u < 1}] === 0];

triJ0EndpointCheck = TrueQ[FullSimplify[(triJ0Primitive /. u -> 1) - (triJ0Primitive /. u ->
     0) - triJ0Spacelike, Assumptions -> {M > 0, tE > 0}] === 0];

triSoftScalarClosed = 4 M / s (2 + (s - 2 M^2) j0);

triSoftPseudoscalarClosed = 4 M j0;

triSoftScalarSpacelike = Simplify[triSoftScalarClosed /. {s -> -tE M^2, j0 -> triJ0Spacelike
    }, Assumptions -> {M > 0, tE > 0}];

triSoftPseudoscalarSpacelike = Simplify[triSoftPseudoscalarClosed /. j0 -> triJ0Spacelike,
    Assumptions -> {M > 0, tE > 0}];

triSoftScalarStatic = Limit[triSoftScalarSpacelike, tE -> 0, Direction -> -1];

triSoftPseudoscalarStatic = Limit[triSoftPseudoscalarSpacelike, tE -> 0, Direction -> -1];

triChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ScalarWardPhotonAExactD"
     -> TrueQ[triWardA === 0], "ScalarWardPhotonBExactD" -> TrueQ[triWardB === 0], "ScalarTwoTransverseBasisExactD"
     -> triBasisCheck, "CovariantShiftQuadraticNumeratorExactD" -> triQuadraticCheck, "CovariantIntegralRationalGammaIdentity"
     -> TrueQ[triRationalIdentity === 0], "PseudoscalarNumeratorsBothOrders" -> triPNumCheck, "ScalarTrianglePVIntegral"
     -> triCPVCheck, "SoftScalarLinearCoefficientExactD" -> triSoftPVCheck, "SoftParameterIBPPrimitives"
     -> triIBPCheck, "SoftParameterMomentReductionExactEpsilon" -> triSoftMomentCheck, "SpacelikeJ0Primitive"
     -> triJ0PrimitiveCheck, "SpacelikeJ0Endpoint" -> triJ0EndpointCheck, "ScalarSoftStaticLimit"
     -> TrueQ[triSoftScalarStatic === 8 / (3 M)], "PseudoscalarSoftStaticLimit" -> TrueQ[triSoftPseudoscalarStatic
     === 4 / M]|>;

triResults = <|"FullScalarNumerators" -> {triNumA, triNumB}, "FullScalarPV" -> triScalarPV,
     "ScalarBasis" -> {triT1, triT2}, "ScalarFormFactorsPV" -> {triF1, triF2}, "ScalarParameterDelta"
     -> {triDeltaA, triDeltaB}, "ScalarParameterResidual" -> {triRA, triRB}, "FullScalarParameterD"
     -> triScalarParameterD, "FullScalarParameter4" -> triScalarParameter4, "PseudoscalarNumerators"
     -> {triPNumA, triPNumB}, "FullPseudoscalarPV" -> triPseudoscalarPV, "FullPseudoscalarParameterD"
     -> triPseudoscalarParameterD, "SoftScalarPVExactD" -> triSoftScalarPV, "SoftScalarParameterD"
     -> triSoftScalarParameterD, "SoftPseudoscalarParameterD" -> triSoftPseudoscalarParameterD,
     "SoftIBPPrimitives" -> {triIBPPrimitive0, triIBPPrimitive1}, "SoftMomentBoundaryIdentities"
     -> {2 v0 == (2 - 4 eps) uu + eps (4 M^2 - s) jj, 2 v0 == (2 M^2 - (1 + eps) s) jj + (1 + eps
    ) s (4 M^2 - s) jj1}, "SoftJ0Spacelike" -> triJ0Spacelike, "SoftScalarClosed" -> triSoftScalarClosed,
     "SoftPseudoscalarClosed" -> triSoftPseudoscalarClosed, "SoftStaticLimits" -> {triSoftScalarStatic,
     triSoftPseudoscalarStatic}, "Checks" -> triChecks|>;

(* Exports: computed records *)

Put[triResults, FileNameJoin[{triOut, "two_photon_triangles.wl"}]];

Export[FileNameJoin[{triOut, "two_photon_triangle_checks.json"}], <|"WolframVersion" -> $Version,
     "FeynCalcVersion" -> $FeynCalcVersion, "FeynHelpersVersion" -> $FeynHelpersVersion, "Gamma5Scope"
     -> "No gamma5 in regulated scalar trace. Finite pseudoscalar trace contains exactly four ordinary gamma matrices; epsilon normalization checked explicitly.",
     "LoopNormalization" -> "Conventional one-loop i/(16 pi^2) stripped. Parameter expressions include (4pi muR^2)^eps Gamma(1+eps). Both photon orders included.",
     "Kinematics" -> "ka and kb incoming at the heavy triangle; scalar source carries ka+kb. sa=ka^2, sb=kb^2, kab=ka.kb. Every parameter Delta inherits -i0.",
     "ScalarBasis" -> "T1=ka.kb g_ab-kb_a ka_b; T2=ka^2 kb^2 g_ab+(ka.kb)ka_a kb_b-kb^2 ka_a ka_b-ka^2 kb_a kb_b",
     "ScalarPVSeconds" -> triScalarPVSeconds, "ScalarPVLeaves" -> LeafCount[triScalarPV], "SoftScalarClosed"
     -> ToString[triSoftScalarClosed, InputForm], "SoftPseudoscalarClosed" -> ToString[triSoftPseudoscalarClosed,
     InputForm], "SoftJ0Spacelike" -> ToString[triJ0Spacelike, InputForm], "Checks" -> triChecks,
     "AllPassed" -> And @@ Values[triChecks], "Limits" -> "Exact triangle subloops and their soft-photon limit; the remaining electron two-loop integration and complete 2+2 evanescent matching are not evaluated by this script."|>, "RawJSON"];

Print["Two-photon triangle checks: ", triChecks];

If[!And @@ Values[triChecks],
    Exit[1]
];
