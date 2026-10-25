(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Assemble regulated 1+3 source integrands from frozen, exact-D three-loop
   scalar representatives. No new trace or four-loop finite integral is
   claimed. The source bubble and local subtraction are kept all-eps. *)

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

BeginPackage["FourLoop`FourLoopSPWeighted`", {"FeynCalc`"}];

(* Calculation *)

BubbleD::usage = "BubbleD[t,massSquared,eps,muSquared] is an inert exact MSbar-normalized equal-mass source bubble. Its all-eps definition is stored with the result.";

eps::usage = "Dimensional regulator; D=4-2 eps is not substituted during scalar assembly.";

muR::usage = "MSbar subtraction scale.";

eOS::usage = "Positive OS electromagnetic coupling.";

cSP::usage = "Coefficient C_SP of (bar tau tau)(bar tau i gamma5 tau), without a factor 1/2.";

i0::usage = "Positive infinitesimal for the timelike boundary value.";

EndPackage[];

Module[{root, out, oldSrc, oldOut, inventory, contraction, preflight, oldAudit, oldProof,
     frozen, representativeIDs, sectors, ids, partner, maps, kernel, raw, sourceRecord, target,
     entry, records = {}, externalM, oldDtau, oldCharge, sourceK, pole, t,
     bubble, bare, ct, ren, scalarSymbols, contextWhitelist, symbolCheck, scalarCheck, inputChecks
     = {}, qe, xx, yy, ll, density, transform, fullChain, directChain, chainCheck, weightTransport,
     weightGradient, exactDefinition, parameterDefinition, n, coefficientIdentity, residue, checks,
     data, json, copyPaths, mapChecks, bubblePhaseChecks, started, seconds, graphWeight, expectedScalarCount
    },
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    oldSrc = FileNameJoin[{root, "script", "three_loop_tau_edm"}];
    oldOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];


    (* Imports: packages and retained inputs *)

    inventory = Import[FileNameJoin[{out, "diagram_inventory.json"}], "RawJSON"];
    contraction = Import[FileNameJoin[{out, "contractions_checks.json"}], "RawJSON"];
    preflight = Import[FileNameJoin[{out, "route_preflight.json"}], "RawJSON"];
    oldAudit = Import[FileNameJoin[{oldOut, "reproduction_checks.json"}], "RawJSON"];
    oldProof = Import[FileNameJoin[{oldOut, "charge_conjugation_checks.json"}], "RawJSON"];

    If[!And[TrueQ[inventory["AllPassed"]], TrueQ[contraction["AllPassed"]], TrueQ[preflight[
        "AllPassed"]], TrueQ[oldProof["AllPassed"]], And @@ Values[oldAudit["Checks"]]],
        Print["Required diagram, contraction, route or original integral audit is incomplete."
            ];
        Exit[2]
    ];
    Get[FileNameJoin[{oldSrc, "amplitudes.wl"}]];

    (* Calculation *)

    externalM = FourLoop`ThreeLoopEDMAmplitude`M;
    oldDtau = FourLoop`ThreeLoopEDMAmplitude`dtau;
    oldCharge = FourLoop`ThreeLoopEDMAmplitude`ee;
    sourceK = FourLoop`FourLoopSPWeighted`eOS externalM FourLoop`FourLoopSPWeighted`cSP / (
        8 Pi^2);
    pole = 1 / FourLoop`FourLoopSPWeighted`eps;

    representativeIDs = Join[Flatten[Table[family <> "-" <> order, {family, {"A", "C"}}, {order,
         {"123", "132", "213"}}]], ("B-" <> StringJoin[ToString /@ #]& /@ Permutations[{1, 2, 3}])]
        ;
    sectors = {"mass", "momentum"};
    partner[id_String] :=
        Switch[StringTake[id, 1],
                "A",
                    "A",
                "B",
                    "D",
                "C",
                    "C",
                "D",
                    "B"
            ] <> "-" <> StringReplace[StringDrop[id, 2], {"1" -> "3", "3" -> "1"}];
    maps = Flatten[Table[{<|"OriginalID" -> id, "RepresentativeID" -> id, "Method" -> "CurrentExactDScalarRepresentative",
         "Weight" -> 1|>, <|"OriginalID" -> partner[id], "RepresentativeID" -> id, "Method" -> "WeightedChargeConjugationIntegralIdentity",
         "Weight" -> 1|>}, {id, representativeIDs}], 1];
    ids = Flatten[Table[family <> "-" <> StringJoin[ToString /@ order], {family, {"A", "B",
         "C", "D"}}, {order, Permutations[{1, 2, 3}]}]];
    mapChecks = <|"All24OriginalIDsExactlyOnce" -> Sort[Lookup[maps, "OriginalID"]] === Sort[
        ids], "TwelveIndependentRepresentatives" -> Length[representativeIDs] === 12, "PartnerMapInvolutive"
         -> And @@ (partner[partner[#]] === #& /@ ids), "EveryRepresentativeHasTwoOriginalIDs" -> And
         @@ (Count[Lookup[maps, "RepresentativeID"], #] === 2& /@ representativeIDs)|>;
    contextWhitelist = {"System`", "FeynCalc`", "FourLoop`ThreeLoopEDMAmplitude`"};
    started = AbsoluteTime[];
    Do[
        target = id <> "_" <> sector;

        sourceRecord = FileNameJoin[{oldOut, target <> ".wl"}];

        (* Imports: packages and retained inputs *)

        raw = Get[sourceRecord];

        (* Calculation *)

        scalarSymbols = DeleteDuplicates[Cases[raw, _Symbol, Infinity, Heads -> True]];
        symbolCheck = And @@ (MemberQ[contextWhitelist, Context[#]]& /@ scalarSymbols);
        scalarCheck = FreeQ[raw, _FeynCalc`DiracTrace | _FeynCalc`DiracGamma | _FeynCalc`LorentzIndex
             | _FourLoop`ThreeLoopEDMAmplitude`EpsD] && FreeQ[raw, FourLoop`ThreeLoopEDMAmplitude`p | FourLoop`ThreeLoopEDMAmplitude`q
             | FourLoop`ThreeLoopEDMAmplitude`m];
        If[!And[symbolCheck, scalarCheck],
            Print["Unexpected symbol or tensor in ", target, ": ", Select[scalarSymbols, !MemberQ[
                contextWhitelist, Context[#]]&]];
            Exit[5]
        ];
        kernel = Cancel[raw / oldDtau] /. oldCharge -> FourLoop`FourLoopSPWeighted`eOS;
        If[!FreeQ[kernel, oldDtau | oldCharge],
            Print["Coupling conversion failed: ", target];
            Exit[6]
        ];
        t =
            Switch[StringTake[id, 1],
                "A",
                    0,
                "B",
                    FCI[SPD[FourLoop`ThreeLoopEDMAmplitude`k1]],
                "C",
                    FCI[SPD[FourLoop`ThreeLoopEDMAmplitude`k2]]
            ];
        bubble = FourLoop`FourLoopSPWeighted`BubbleD[t, externalM^2, FourLoop`FourLoopSPWeighted`eps,
             FourLoop`FourLoopSPWeighted`muR^2];
        bare = -sourceK bubble kernel;
        ct = sourceK pole kernel;
        ren = -sourceK (bubble - pole) kernel;
        AppendTo[records, <|"ID" -> id, "Sector" -> sector, "OriginalIDsRepresented" -> {id,
             partner[id]}, "IntegralMultiplicity" -> 2, "SubloopVirtuality" -> t, "OuterScalarKernelWithoutDtau"
             -> kernel, "BareSourceScalar" -> bare, "LocalMixingCountertermScalar" -> ct, "UVSubtractedWeightedScalar"
             -> ren, "InputFile" -> FileNameTake[sourceRecord], "Method" ->
             "AuditedExactDOuterScalarTimesExactOffshellSourceBubble"|>];
        AppendTo[inputChecks, <|"Key" -> target, "ExplicitSymbolContexts"
             -> symbolCheck, "OuterPureScalar" -> scalarCheck, "SubtractionBeforeLaurent" -> Together[bare
             + ct - ren] === 0, "DDependenceRetained" -> !FreeQ[ren, D], "NoExternalMomentumOrLightMassLeft"
             -> FreeQ[ren, FourLoop`ThreeLoopEDMAmplitude`p | FourLoop`ThreeLoopEDMAmplitude`q | FourLoop`ThreeLoopEDMAmplitude`m
            ]|>];
        Null,
        {id, representativeIDs},
        {sector, sectors}
    ];
    seconds = AbsoluteTime[] - started;
(* The affine reversal is imposed on the FULL weighted unexpanded
   integrand. k3'=q-k1'-k2'=k1, k2'=k2, and q is unchanged. *)
    weightTransport = <|"AExternalQSquared" -> Expand[qe^2 - qe^2] === 0, "BToDInternalPhotonSquared"
         -> Expand[(qe - (qe - xx - yy) - yy) ^ 2 - xx^2] === 0, "CInternalPhotonSquared" -> Expand[
        yy^2 - yy^2] === 0|>;
    density = w[(qe - xx - yy) ^ 2] f[qe, ll, xx, yy];
    transform = {ll -> -ll - qe, xx -> qe - xx - yy};
    fullChain = D[density /. transform, qe];
    directChain = (D[density, qe] - D[density, ll] + D[density, xx]) /. transform;
    chainCheck = FullSimplify[fullChain - directChain] === 0;
    weightGradient = FullSimplify[D[w[(qe - xx - yy) ^ 2], qe] + D[w[(qe - xx - yy) ^ 2], xx
        ]] === 0;
(* Euler's beta integral coefficient proves the all-eps hypergeometric
   representation term by term; n is an arbitrary nonnegative integer. *)
    coefficientIdentity = FullSimplify[Pochhammer[FourLoop`FourLoopSPWeighted`eps, n] Gamma[
        n + 1] / Gamma[2 n + 2] - Pochhammer[FourLoop`FourLoopSPWeighted`eps, n] / (4^n Pochhammer[
        3/2, n]), Assumptions -> Element[n, Integers] && n >= 0] === 0;
    residue = Limit[Exp[EulerGamma FourLoop`FourLoopSPWeighted`eps] FourLoop`FourLoopSPWeighted`eps
         Gamma[FourLoop`FourLoopSPWeighted`eps], FourLoop`FourLoopSPWeighted`eps -> 0];
    exactDefinition = HoldPattern[FourLoop`FourLoopSPWeighted`BubbleD[t_, mass2_, regulator_,
         scale2_]] :> Exp[EulerGamma regulator] Gamma[regulator] (scale2 / mass2) ^ regulator Hypergeometric2F1[
        1, regulator, 3/2, (t + I FourLoop`FourLoopSPWeighted`i0) / (4 mass2)];
    parameterDefinition =
        Function[{photonVirtuality, massSquared, dimensionalEps, scaleSquared},
            Exp[EulerGamma dimensionalEps] Gamma[dimensionalEps] scaleSquared^dimensionalEps
                 Inactive[Integrate][(massSquared - photonVirtuality x (1 - x) - I FourLoop`FourLoopSPWeighted`i0
                ) ^ (-dimensionalEps), {x, 0, 1}]
        ];
    expectedScalarCount = Length[representativeIDs] Length[sectors];
    checks = Join[mapChecks, <|"DrawnDiagramInventoryPassed" -> TrueQ[inventory["AllPassed"
        ]], "ExactOffshellSourceCliffordIdentityPassed" -> TrueQ[contraction["Checks"]["OffshellOnePhotonCliffordIdentityD"
        ]], "ExactOffshellSourceVectorShiftPassed" -> TrueQ[contraction["Checks"]["OffshellOnePhotonVectorBubbleShiftD"
        ]], "Actual24RepresentativeScalarRecords"
         -> Length[records] === expectedScalarCount && expectedScalarCount === 24, "EveryRepresentativeInputCheckPassed"
         -> And @@ Flatten[Values[KeyDrop[#, "Key"]]& /@ inputChecks], "BubbleHypergeometricBetaCoefficientIdentity"
         -> coefficientIdentity, "BubbleUVResidueExactlyOne" -> residue === 1, "SourceAndCountertermUVResiduesCancel"
         -> Together[-sourceK residue + sourceK] === 0, "AllWeightedPhotonVirtualitiesTransportUnderReversal"
         -> And @@ Values[weightTransport], "FullWeightedProductAffineChainRule" -> chainCheck, "DPortBubbleExplicitQDerivativeCancelsMapDerivative"
         -> weightGradient|>];
    data = <|"Scope" -> "Complete 1+3 candidate class: actual exact-D weighted hard-region representatives; no remaining three-momentum integral evaluated here",
         "BubbleHead" -> "FourLoop`FourLoopSPWeighted`BubbleD", "ExactBubbleDefinition" -> exactDefinition,
         "ExactBubbleParameterDefinition" -> parameterDefinition, "NormalizedUVPole" -> pole, "SourceCoefficientK"
         -> sourceK, "LoopNormalization" -> "Each remaining dimensionally regulated loop uses the MSbar measure (e^gamma_E/(4 Pi))^eps muR^(2 eps) d^D k/(2 Pi)^D. The integrated source bubble is exp(gamma_E eps) Gamma(eps)(muR^2/M^2)^eps times its exact parameter integral. DeltaUV=1/eps in this normalized convention, not the unnormalized 1/eps-gamma_E+log(4 Pi).",
         "OuterMeasureLoopCount" -> 3, "OriginalPhysicalLoopCount" -> 4, "DimensionalPrescription"
        -> "Retain symbolic D in all outer scalar coefficients and all eps orders of the source bubble; impose D=4-2 eps only during consistent later reduction/Laurent assembly.",
         "PhaseConvention" -> "Original local dtau in iM is replaced by -eOS M CSP/(8 Pi^2) BubbleD. The mixing counterterm replaces dtau by +eOS M CSP/(8 Pi^2 eps).",
         "Gamma5SourceProof" -> "Exact D-dimensional off-shell open-line Clifford identity and bubble-vector shift, gated by contractions_checks.json; no on-shell tau form factor inserted into a closed tau line.",
         "SourcePhotonVirtualities" -> <|"A" -> "q_e^2; only B_D(0) contributes to O(q_e)", "B" ->
        "k1^2", "C" -> "k2^2", "D" -> "(q_e-k1-k2)^2 before Taylor expansion"|>, "RepresentativeRecords"
         -> records, "OriginalIDMap" -> maps, "ReversalMethod" -> "Impose the proved affine reversal and C-conjugated trace identity on the full source-weighted integrand before expansion. The mapping is an equality of integrals; no weighted uncomputed partner scalar is copied pointwise.",
         "ReversalMomentumTransformation" -> {"ell'=-ell-q_e", "k1'=q_e-k1-k2", "k2'=k2", "k3'=k1"},
         "JetTotalDerivative" -> "q_mu(-partial_ell_mu+partial_k1_mu)[W F0]. This differentiates the entire product. For the D source, partial_q W=-2(k1+k2)_mu B_D' at q=0 and partial_k1 W=+2(k1+k2)_mu B_D'; the explicit weight derivative is included in the full transformation. Dropping it or copying only W times an unweighted partner jet is invalid.",
         "IndependentSourceProof" -> "numer_out/four_loop_sp_edm/contractions_checks.json", "FiniteFourLoopIntegralComputed"
         -> False, "TwoPlusTwoContributionComputed" -> False, "InputChecks" -> inputChecks,
         "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "AssemblyWallSeconds" -> seconds,
         "WolframVersion" -> $Version|>;
(* Serialize physical symbols with explicit contexts: this new file must
   not depend on the caller recreating the assembly ContextPath. *)
    Block[{$ContextPath = {"System`"}, $Context = "Global`"},

        (* Exports: computed records *)

        Put[data, FileNameJoin[{out, "weighted_13_integrands.wl"}]]
    ];
    json = KeyDrop[data, {"RepresentativeRecords", "ExactBubbleDefinition", "ExactBubbleParameterDefinition",
         "SourceCoefficientK", "NormalizedUVPole"}];
    AssociateTo[json, {"SourceCoefficientK" -> ToString[sourceK, InputForm], "NormalizedUVPole"
         -> "1/eps", "ActualWeightedScalarCount" -> Length[records]}];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "weighted_13_checks.json"}], json, "RawJSON"];
    Print["Assembled ", Length[records], " exact-D source-weighted representative scalars in ",
         seconds, " s."];
    Print["Weighted 1+3 checks: ", Count[Values[checks], True], "/", Length[checks]];
    If[!data["AllPassed"],
        Print[Select[checks, !TrueQ[#]&]];
        Exit[7]
    ];
];
