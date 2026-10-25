(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Two independently derived candidates for the analytic h²-index family.
   This is not a claim that the complete shifted IBP basis has two masters. *)

ClearAll["Global`*"];

smRoot = Nest[DirectoryName, $InputFileName, 4];

smOut = FileNameJoin[{smRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

smOld = FileNameJoin[{smRoot, "script", "three_loop_tau_edm", "master_integrals.wl"}];

(* Imports: packages and retained inputs *)

Get[smOld];

(* Calculation *)

smTad[a_, dd_] :=
    Gamma[a - dd / 2] / Gamma[a];

smSunset[a_, b_, c_, dd_] :=
    Gamma[dd / 2 - c] Gamma[a + b + c - dd] * Gamma[a + c - dd / 2] Gamma[b + c - dd / 2] /
         (Gamma[a] Gamma[b] Gamma[dd / 2] Gamma[a + b + 2 c - dd]);

smG[a_, b_, dd_] :=
    Gamma[a + b - dd / 2] Gamma[dd / 2 - a] Gamma[dd / 2 - b] / (Gamma[a] Gamma[b] Gamma[dd
         - a - b]);

smT = smTad[1, 4 - 2 eps] smSunset[1, 1, rho, 4 - 2 eps];

smB = smG[1, 1 + rho, 4 - 2 eps] smSunset[1, 1, eps + rho, 4 - 2 eps];

smBExplicit = Gamma[1 - eps] Gamma[1 - eps - rho] Gamma[eps + rho] * Gamma[3 eps + rho - 2] Gamma[
    2 eps + rho - 1] ^ 2 / (Gamma[1 + rho] Gamma[2 - eps] Gamma[4 eps + 2 rho - 2]);

smZSub = xx yy t / (xx + yy);

smZLHS = smZSub ^ (c - 1) / (xx yy + (xx + yy) smZSub) ^ (dd / 2) D[smZSub, t];

smZRHS = (xx yy) ^ (c - dd / 2) / (xx + yy) ^ c t ^ (c - 1) / (1 + t) ^ (dd / 2);

smRSub = {xx -> v u, yy -> v (1 - u)};

smJac = Det[{{D[v u, v], D[v u, u]}, {D[v (1 - u), v], D[v (1 - u), u]}}];

smRLHS = (xx ^ (a + c - dd / 2 - 1) yy ^ (b + c - dd / 2 - 1) (xx + yy) ^ (-c) /. smRSub) (
    -smJac);

smRRHS = v ^ (a + b + c - dd - 1) u ^ (a + c - dd / 2 - 1) (1 - u) ^ (b + c - dd / 2 - 1);

smChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "MasslessSchwingerParameterJacobian"
     -> TrueQ[FullSimplify[smZLHS / smZRHS, Assumptions -> xx > 0 && yy > 0 && t > 0 && Element[
    {c, dd}, Reals]] === 1], "EqualMassScaleSimplexJacobian" -> TrueQ[FullSimplify[smRLHS / smRRHS,
     Assumptions -> v > 0 && 0 < u < 1 && Element[{a, b, c, dd}, Reals]] === 1], "AnalyticLineZeroGivesTwoIndependentTadpoles"
     -> TrueQ[FullSimplify[smSunset[a, b, 0, dd] - smTad[a, dd] smTad[b, dd]] === 0], "ShiftedBasketballBubbleConvolution"
     -> TrueQ[FullSimplify[smB - smBExplicit] === 0], "UnshiftedTadpoleProductRecovered" -> TrueQ[
    FullSimplify[(smT /. rho -> 0) - FourLoop`ThreeLoopEDMMasters`TadpoleProductExact[1, eps]]
    === 0], "UnshiftedBasketballRecovered" -> TrueQ[FullSimplify[(smB /. rho -> 0) - FourLoop`ThreeLoopEDMMasters`BasketballExact[
    1, eps]] === 0]|>;

smResult = <|"Scope" -> "Independent Schwinger/Gamma derivation of two analytic-index candidate masters; complete shifted master list is not inferred",
     "ReorderedDenominators" -> {"h²", "k1²", "k2²", "ell²+M²", "(ell+k1)²+M²", "(ell+h)²+M²"},
     "AnalyticShift" -> {rho, 0, 0, 0, 0, 0}, "EuclideanNormalizedMeasure" -> "Product d^Dk/pi^(D/2), unit M²; MSbar factors external",
     "GeneralEqualMassMasslessSunset" -> smSunset[a, b, c, dd], "MasslessBubbleConvolution" ->
    smG[a, b, dd], "CandidateTadpoleProductIndices" -> {0, 0, 0, 1, 1, 1}, "CandidateBasketballIndices"
     -> {1, 0, 1, 1, 1, 0}, "CandidateTadpoleProductAllRhoEpsilon" -> smT, "CandidateBasketballAllRhoEpsilon"
     -> smBExplicit, "TadpoleMassSquaredPower" -> 3 - 3 eps - rho, "BasketballMassSquaredPower"
     -> 2 - 3 eps - rho, "CompleteShiftedMasterListEstablished" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> smChecks, "AllPassed" -> And @@ Values[smChecks] |>;

(* Exports: computed records *)

Put[smResult, FileNameJoin[{smOut, "evan13_shifted_masters.wl"}]];

Export[FileNameJoin[{smOut, "evan13_shifted_masters_checks.json"}], <|"Scope" -> smResult["Scope"
    ], "Checks" -> smChecks, "AllPassed" -> And @@ Values[smChecks],    "CompleteShiftedMasterListEstablished" -> False|>, "RawJSON"];

Print["EVAN13_SHIFTED_MASTER_CHECKS=", smChecks];

If[!TrueQ[And @@ Values[smChecks]],
    Exit[2]
];
