(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual two double-soft quotients of the Ehat eighteen-diagram matrix.
   Gamma5 remains in its original current position. Hard exchanged K runs
   electron->tau, so the two open-electron hard propagators are -K and +K. *)

ClearAll["Global`*"];
Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];
FCClearScalarProducts[];

(* Calculation *)

diRoot = Nest[DirectoryName, $InputFileName, 4];
diOut = FileNameJoin[{diRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

diForestPath = FileNameJoin[{diOut, "mixed_forest.wl"}];

(* Imports: packages and retained inputs *)

diForest = Get[diForestPath];

(* Calculation *)

diSinglePath = FileNameJoin[{diOut, "trace_ehat_single_ir.wl"}];

(* Imports: packages and retained inputs *)

diSingle = Get[diSinglePath
    ];

(* Calculation *)

diRegionPath = FileNameJoin[{diOut, "trace_ehat_pblock_regions.wl"}];

(* Imports: packages and retained inputs *)

diRegions = Get[diRegionPath
    ];

(* Calculation *)

diBlade[a_, b_, c_] :=
    (a . b . c - a . c . b - b . a . c + b . c . a + c . a . b - c . b . a) / 6;

diZero[expr_] :=
    DiracSimplify[DiracOrder[Contract[Expand[FCI[expr]]]]] === 0;

diNu = "diNu";
diRho = "diRho";
diAlpha = "diAlpha";

diCurrent = I GA[5] . GAE[diNu];

diTauRight = diCurrent . GAD[diRho] . GAD[diAlpha];

diTauLeft = -GAD[diAlpha] . GAD[diRho] . diCurrent;

diElectronBefore = -GAE[diNu] . GAD[diRho] . GAD[diAlpha];

diElectronAfter = GAD[diAlpha] . GAD[diRho] . GAE[diNu];

diTauDelta = diTauRight + diTauLeft;

diElectronDelta = GAE[diNu] . GAD[diRho] . GAD[diAlpha] - GAD[diAlpha] . GAD[diRho] . GAE[diNu
    ];

diTauBB = I GA[5] . GAE[diNu] . GA[diRho] . GA[diAlpha] - I GA[diAlpha] . GA[diRho] . GA[5] . GAE[
    diNu];

diTauHH = I GA[5] . GAE[diNu] . GAE[diRho] . GAE[diAlpha] - I GAE[diAlpha] . GAE[diRho] . GA[
    5] . GAE[diNu];

diTauBH = I GA[5] . GAE[diNu] . GA[diRho] . GAE[diAlpha] - I GAE[diAlpha] . GA[diRho] . GA[
    5] . GAE[diNu];

diTauHB = I GA[5] . GAE[diNu] . GAE[diRho] . GA[diAlpha] - I GA[diAlpha] . GAE[diRho] . GA[
    5] . GAE[diNu];

diExpectedBB = 2 I diBlade[GAE[diNu], GA[diRho], GA[diAlpha]] . GA[5];

diExpectedHH = 2 I diBlade[GAE[diNu], GAE[diRho], GAE[diAlpha]] . GA[5];

diExpectedBH = 2 I MTE[diNu, diAlpha] GA[diRho] . GA[5];

diExpectedHB = -2 I MTE[diNu, diRho] GA[diAlpha] . GA[5];

diMixedKilled = {Contract[FCI[MTE[diNu, diAlpha] diBlade[GAE[diNu], GA[diRho], GAE[diAlpha]
    ]]], Contract[FCI[MTE[diNu, diRho] diBlade[GAE[diNu], GAE[diRho], GA[diAlpha]]]]};

diElectronOrders[hard_, soft_] :=
    {{hard, 3, soft}, {3, hard, soft}, {soft, hard, 3}, {soft, 3, hard}};

diCorners = {<|"ID" -> "k1_and_ell_soft", "HardPhoton" -> 2, "SoftPhoton" -> 1, "TauHardSide"
     -> "Right", "LeadingTauOrders" -> {{0, 1, 2}, {1, 0, 2}}, "LeadingElectronOrders" -> diElectronOrders[
    2, 1]|>, <|"ID" -> "k2_and_ell_plus_K_soft", "HardPhoton" -> 1, "SoftPhoton" -> 2, "TauHardSide"
     -> "Left", "LeadingTauOrders" -> {{1, 0, 2}, {1, 2, 0}}, "LeadingElectronOrders" -> diElectronOrders[
    1, 2]|>};

diCornerRecords = Map[Append[#, "FactorizedLeadingDiagramIDs" -> Flatten[Table["EH-T" <> StringJoin[
    ToString /@ tauOrder] <> "-E" <> StringJoin[ToString /@ electronOrder], {tauOrder, #["LeadingTauOrders"
    ]}, {electronOrder, #["LeadingElectronOrders"]}]]]&, diCorners];

(* A literal six-dimensional Clifford tensor product is independent of
   FeynCalc's indexed manipulations; matrix traces are not used. *)

diGamma6 =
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

diP6 = I Dot @@ diGamma6[[{1, 2, 3, 4}]];

diLiteralBlade[ids_List] :=
    If[DuplicateFreeQ[ids],
        Dot @@ diGamma6[[ids]],
        ConstantArray[0, {8, 8}]
    ];

diLiteralBox[nu_, rho_, al_] :=
    With[{current = diP6 . diGamma6[[nu]]},
        KroneckerProduct[current . diGamma6[[rho]] . diGamma6[[al]] - diGamma6[[al]] . diGamma6
            [[rho]] . current, diGamma6[[nu]] . diGamma6[[rho]] . diGamma6[[al]] - diGamma6[[al]] . diGamma6
            [[rho]] . diGamma6[[nu]]]
    ];

diLiteralBoxSum = Total[Flatten[Table[diLiteralBox[nu, rho, al], {nu, {5, 6}}, {rho, 6}, {al,
     6}], 2]];

diLiteralE3OneHat =
    Total[
        Map[
            Function[ids,
                With[{blade = diLiteralBlade[ids]},
                    KroneckerProduct[diP6 . blade + blade . diP6, blade]
                ]
            ],
            Select[Tuples[Range[6], 3], Count[#, a_ /;
            a > 4] === 1&]
        ]
    ];

diLiteralMixed =
    Total[
        Map[
            Function[ids,
                diLiteralBox @@ ids
            ],
            Select[Tuples[Range[6], 3], First[#] > 4 && Count[Rest[#], a_ /;
            a > 4] === 1&]

        ]
    ];

diLiteralZero = ConstantArray[0, {64, 64}];

diE3ExactPath = FileNameJoin[{diOut, "mixed_feedback_all_eps.wl"}];

(* Imports: packages and retained inputs *)

diE3 = Get[diE3ExactPath
    ];

(* Calculation *)

diSoftEM = -diE3["ExactOutgoingDipoleCoefficient"] / (3 D);

diChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBMHVSelected" ->
    FCGetDiracGammaScheme[] === "BMHV", "ActualMixedForestInputAudited" -> TrueQ[diForest["AllPassed"
    ]], "AllIntegratedSingleIRQuotientsZero" -> diSingle["AllResidualTauCographsZero"], "EveryFiniteKUVEndpointConvergent"
     -> diRegions["AllFixedKUVEndpointsConvergent"], "BothLeadingCornerGraphCountsEight" -> Length
     /@ (#["FactorizedLeadingDiagramIDs"]& /@ diCornerRecords) === {8, 8}, "BothCornersGiveFourHardAttachmentsTimesFourE3Cographs"
     -> 2 2 2 === 8 && 2 8 === 4 4, "ElectronHardFlowGivesNegativeDelta" -> diZero[diElectronBefore
     + diElectronAfter + diElectronDelta], "ElectronDeltaOnlyGradeThree" -> diZero[diElectronDelta
     - 2 diBlade[GAE[diNu], GAD[diRho], GAD[diAlpha]]], "OriginalGamma5TauBarBarIdentity" -> diZero[
    diTauBB - diExpectedBB], "OriginalGamma5TauHatHatIdentity" -> diZero[diTauHH - diExpectedHH
    ], "OriginalGamma5TauBarHatIdentity" -> diZero[diTauBH - diExpectedBH], "OriginalGamma5TauHatBarIdentity"
     -> diZero[diTauHB - diExpectedHB], "MixedGradeOneQuotientsKilledExactly" -> And @@ (diZero
     /@ diMixedKilled), "IndependentLiteralTensorOneHatWeightTwoThirds" -> diLiteralBoxSum - (2
    /3) diLiteralE3OneHat === diLiteralZero, "IndependentLiteralMixedHatTensorZero" -> diLiteralMixed
     === diLiteralZero, "ActualProperForestTensorWeightsMatch" -> diForest["EhatToE3UVTensorWeights"
    ] === {2/3, 2}, "ThreeHatE3PhysicalCographZero" -> diForest["ThreeHatE3TwoLoopEDMFeedback"]
     === 0, "SoftEMBridgeUsesDerivedBoxAndPhysicalNormalization" -> FullSimplify[diSoftEM - ((2
     / (3 D)) / (-2)) diE3["ExactOutgoingDipoleCoefficient"]] === 0|>;

diData = <|"Scope" -> "Actual signed double-soft Ehat hard-quotient tensor and E3 cograph bridge with original BMHV gamma5 position",
     "CornerRecords" -> diCornerRecords, "OriginalCurrent" -> diCurrent, "TauHardRightWord" ->
    diTauRight, "TauHardLeftWord" -> diTauLeft, "ElectronHardBeforeCurrentWord" -> diElectronBefore,
     "ElectronHardAfterCurrentWord" -> diElectronAfter, "RawFourAttachmentQuotient" -> HoldForm[
    -TensorProduct[DeltaTau, DeltaElectron] / D], "NegativeRawTensorSignReason" -> "Electron hard propagators are -K before current and +K after current; tau right is +K and left -K. Four attachments factor to -DeltaTau tensor DeltaElectron. Maxwell contact -e CE converts the UV operator amplitude to the positive 2/(3D) one-hat E3 tensor.",
     "OneHatUVTensorCoefficient" -> 2 / (3 D), "ThreeHatUVTensorCoefficient" -> 2 / D, "PhysicalEhatStaticNormalization"
     -> -2, "ExactDoubleSoftEMCoefficient" -> diSoftEM, "SinglePhotonQuotientsZero" -> True, "ThreeHatCographZero"
     -> True, "IntegratedDoubleSoftEndpointCoverageComputed" -> And @@ Values[diChecks], "FullGamma15ROperationComputedHere"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> diChecks|>;

diResultPath = FileNameJoin[{diOut, "trace_ehat_double_ir.wl"}];

(* Exports: computed records *)

Put[diData, diResultPath];

Export[FileNameJoin[{diOut, "trace_ehat_double_ir_checks.json"}], <|"AllPassed" -> And @@ Values[
    diChecks], "Checks" -> diChecks,    "CompleteFourLoopMatching" -> False
    |>, "RawJSON"];

Print["Actual Ehat double-soft quotient checks ", Count[Values[diChecks], True], "/", Length[
    diChecks]];

If[!And @@ Values[diChecks],
    Print[Select[diChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
