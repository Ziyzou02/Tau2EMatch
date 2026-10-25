(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Maxwell-EOM classification of the actually calculated HV source current.
   This establishes its evanescent tensor structure. It does not evaluate
   its pole-times-evanescent finite mixing into any physical Wilson coefficient. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, input, audit, current, expected, maxwellTensor, sourceCurrent, eomWord,
    ward, physicalProjection, physicalBasis, interference, hatProject, loopNorm, checks, data,
    json, nu, rho},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];

    (* Imports: packages and retained inputs *)

    input = Get[FileNameJoin[{out, "conversion_results.wl"}]];

    (* Calculation *)

    nu = "hvEOMnu";
    rho = "hvEOMrho";
    current = input["HatCurrentTensor"];
    expected = FVD[h, mu] GSE[h] - SPD[h, h] GAE[mu];
    maxwellTensor = FVD[h, nu] FVD[h, mu] - SPD[h, h] MTD[nu, mu];
    sourceCurrent = GAE[nu] . GA[5];
    eomWord = DiracSimplify[Contract[FCI[maxwellTensor sourceCurrent]]];
    ward = DiracSimplify[Contract[FCI[FVD[h, mu] current]]];
    (* Contracting a D-current with the hat projector preserves a hat current. *)
    hatProject = DiracSimplify[Contract[FCI[MTE[nu, rho] GAD[rho]]]];
(* Physical external momenta and a physical free Lorentz index are barred.
   Both pieces of Ehat then vanish; internal h has not been so restricted. *)
    physicalProjection = DiracSimplify[Contract[FCI[MT[mu, "hvPhysicalMu"] current] /. Momentum[
        h, D - 4] -> 0]];
(* A single hatted source current has zero interference with every independent
   barred Clifford grade at a physical external-spinor boundary. The grade
   list includes scalar, pseudoscalar, vector, axial and tensor structures. *)
    physicalBasis = {1, GA[5], GA[rho], GA[rho] . GA[5], I / 2 (GA[rho] . GA["hvEOMsigma"]
        - GA["hvEOMsigma"] . GA[rho])};
    interference = Table[DiracSimplify[DiracTrace[FCI[(GS[r] + M) . GAE[nu] . GA[5] . (GS[rp
        ] + M) . basis], DiracTraceEvaluate -> True]], {basis, physicalBasis}];
(* Two hatted gamma factors can have a nonzero regulated norm. This is why
   the physical-boundary test cannot erase the operator before loop poles. *)
    loopNorm = DiracSimplify[Contract[DiracTrace[FCI[GAE[nu] . GAE[nu]], DiracTraceEvaluate
         -> True]]];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],   "SourceHatCurrentMatchesCalculatedTensor"
         -> DiracSimplify[Contract[FCI[current - expected]]] === 0, "MaxwellTensorMapsToSourceHatCurrent"
         -> DiracSimplify[Contract[FCI[eomWord - current . GA[5]]]] === 0, "SourceHatCurrentTransverse"
         -> ward === 0, "DCurrentHatProjectionRemainsHat" -> DiracSimplify[Contract[FCI[hatProject
        - GAE[nu]]]] === 0, "PhysicalExternalBoundaryVanishes" -> physicalProjection === 0, "AllFivePhysicalCliffordInterferencesVanish"
         -> interference === ConstantArray[0, 5], "RegulatedHatNormIsNotZero" -> FullSimplify[loopNorm
         - 4 (D - 4)] === 0|>;
    data = <|"Gamma5Scheme" -> "BMHV", "Scope" -> "Exact Maxwell-EOM mapping and physical-boundary classification of the computed hatted source current",
         "Current" -> current, "MomentumSpaceMaxwellTensor" -> maxwellTensor, "ContractedHattedAxialCurrent"
         -> eomWord, "MaxwellEOMConvention" -> "L_QED contains +eOS J_mu A^mu (vertex +i eOS gamma^mu); hence partial_nu F^(nu mu) = -eOS sum_f J_f^mu modulo gauge-fixing/EOM terms.",
         "MixedContactAfterMaxwellEOM" -> HoldForm[(barTau gammaHat[nu] gamma5 tau) partialFHat[nu]
         == -eOS (barTau gammaHat[nu] gamma5 tau) (barElectron gammaHat[nu] electron + barTau gammaHat[
        nu] tau + otherChargedHatCurrents[nu])], "PhysicalMixedOperatorGeneratedByThisEOMMap" -> False,
         "HattedMixedContactRetained" -> True, "FivePhysicalCliffordInterferences" -> interference,
         "RegulatedHatDiracNorm" -> loopNorm, "PoleTimesEvanescentFeedbackComputed" -> False, "OffshellOperatorBasisClosureComplete"
         -> False, "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "WolframVersion" -> $Version,
         "FeynCalcVersion" -> $FeynCalcVersion |>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "rg_eom.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks" }, key] || StringQ[value] || BooleanQ[
                            value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "rg_eom_checks.json"}], json, "RawJSON"];
    Print["BMHV Maxwell-EOM checks ", Count[Values[checks], True], "/", Length[checks]];
    Print["Hat norm retained: ", loopNorm];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
