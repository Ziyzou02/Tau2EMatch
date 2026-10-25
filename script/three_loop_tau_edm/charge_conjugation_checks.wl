(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact graph-integral relations from charge conjugation of the CLOSED tau
   line. The change of variables is made BEFORE the soft-momentum Taylor jet.
   No unsolved raw projection is copied or fabricated. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

ccRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

ccOut = FileNameJoin[{ccRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{ccRoot, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

ccAmps = Get[FileNameJoin[{ccOut, "unintegrated_amplitudes.wl"}]];

(* Calculation *)

ccAmpByID = Association[#["ID"] -> #& /@ ccAmps];

ccSwap[0] = 0;
ccSwap[1] = 3;
ccSwap[2] = 2;
ccSwap[3] = 1;

ccFamily[0] = "A";
ccFamily[1] = "B";
ccFamily[2] = "C";
ccFamily[3] = "D";

ccRelabelRules = {FourLoop`ThreeLoopEDMAmplitude`ell -> -FourLoop`ThreeLoopEDMAmplitude`ell
     - FourLoop`ThreeLoopEDMAmplitude`q, FourLoop`ThreeLoopEDMAmplitude`k1 -> FourLoop`ThreeLoopEDMAmplitude`q
     - FourLoop`ThreeLoopEDMAmplitude`k1 - FourLoop`ThreeLoopEDMAmplitude`k2, FourLoop`ThreeLoopEDMAmplitude`k2
     -> FourLoop`ThreeLoopEDMAmplitude`k2, "nu1" -> "nu3", "nu3" -> "nu1"};

ccPhoto = {FourLoop`ThreeLoopEDMAmplitude`k1, FourLoop`ThreeLoopEDMAmplitude`k2, FourLoop`ThreeLoopEDMAmplitude`q
     - FourLoop`ThreeLoopEDMAmplitude`k1 - FourLoop`ThreeLoopEDMAmplitude`k2};

ccH = {FourLoop`ThreeLoopEDMAmplitude`ell, FourLoop`ThreeLoopEDMAmplitude`ell + FourLoop`ThreeLoopEDMAmplitude`k1,
     FourLoop`ThreeLoopEDMAmplitude`ell + FourLoop`ThreeLoopEDMAmplitude`k1 + FourLoop`ThreeLoopEDMAmplitude`k2,
     FourLoop`ThreeLoopEDMAmplitude`ell + FourLoop`ThreeLoopEDMAmplitude`q};

ccNu = {FourLoop`ThreeLoopEDMAmplitude`mu, "nu1", "nu2", "nu3"};

ccDen[v_, mass_] :=
    FCI[ExpandScalarProduct[SPD[v] - mass^2]];

ccCanon[x_] :=
    DiracGammaExpand[ExpandScalarProduct[FCI[x]]];

ccWord[port_, mom_List] :=
    Module[{v},
        v =
            Table[
                If[i === port,
                    FourLoop`ThreeLoopEDMAmplitude`SigmaD["edma", "edmb"],
                    GAD[ccNu[[i + 1]]]
                ],
                {i, 0, 3}
            ];
        Dot[v[[1]], FourLoop`ThreeLoopEDMAmplitude`M + GSD[mom[[4]]], v[[4]], FourLoop`ThreeLoopEDMAmplitude`M
             + GSD[mom[[3]]], v[[3]], FourLoop`ThreeLoopEDMAmplitude`M + GSD[mom[[2]]], v[[2]], FourLoop`ThreeLoopEDMAmplitude`M
             + GSD[mom[[1]]]]
    ];

(* Conjugating a TRANSPOSE reverses the factor order. All four vertices are
   C-odd: C gamma^T C^-1=-gamma and C sigma^T C^-1=-sigma. Their four minus
   signs multiply to +1. Propagator numerators become M+slash(-h).
   A cyclic rotation places vertex 0 first again. *)

ccReversedWord[port_] :=
    Module[{v},
        v =
            Table[
                If[i === port,
                    FourLoop`ThreeLoopEDMAmplitude`SigmaD["edma", "edmb"],
                    GAD[ccNu[[i + 1]]]
                ],
                {i, 0, 3}
            ];
        Dot[v[[1]], FourLoop`ThreeLoopEDMAmplitude`M + GSD[-ccH[[1]]], v[[2]], FourLoop`ThreeLoopEDMAmplitude`M
             + GSD[-ccH[[2]]], v[[3]], FourLoop`ThreeLoopEDMAmplitude`M + GSD[-ccH[[3]]], v[[4]], FourLoop`ThreeLoopEDMAmplitude`M
             + GSD[-ccH[[4]]]]
    ];

ccSourceRecords = {};

Do[
    ccPort = amp["EDMTauPort"];
    ccOrder = amp["Order"];
    ccTargetPort = ccSwap[ccPort];
    ccTargetOrder = ccSwap /@ ccOrder;
    ccTargetID = ccFamily[ccTargetPort] <> "-" <> StringJoin[ToString /@ ccTargetOrder];
    ccTarget = ccAmpByID[ccTargetID];
    ccSourceTraces = Cases[amp["Integrand"], _DiracTrace, Infinity];
    ccTargetTraces = Cases[ccTarget["Integrand"], _DiracTrace, Infinity];
    If[Length[ccSourceTraces] =!= 1 || Length[ccTargetTraces] =!= 1,
        Print["Unexpected trace count"];
        Exit[2]
    ];
    ccSourceRoutingPassed = ccCanon[ccSourceTraces[[1, 1]]] === ccCanon[ccWord[ccPort, ccH]
        ];
    ccTargetRoutingPassed = ccCanon[ccTargetTraces[[1, 1]]] === ccCanon[ccWord[ccTargetPort,
         ccH]];
    ccTauWordPassed = ccCanon[ccTargetTraces[[1, 1]] /. ccRelabelRules] === ccCanon[ccReversedWord[
        ccPort]];
    ccFourMomentaPassed = Expand[(ccH /. ccRelabelRules) + Reverse[ccH]] === ConstantArray[
        0, 4];
    ccTauDensPassed = Together[ccCanon[(Times @@ (ccDen[#, FourLoop`ThreeLoopEDMAmplitude`M
        ]& /@ ccH) /. ccRelabelRules) - Times @@ (ccDen[#, FourLoop`ThreeLoopEDMAmplitude`M]& /@ ccH
        )]] === 0;
    ccPhotDensPassed = Together[ccCanon[(Times @@ (ccDen[#, 0]& /@ ccPhoto) /. ccRelabelRules
        ) - Times @@ (ccDen[#, 0]& /@ ccPhoto)]] === 0;
    ccElectron = FoldList[Subtract, FourLoop`ThreeLoopEDMAmplitude`p, ccPhoto[[ccOrder]]];
    ccTargetElectron = FoldList[Subtract, FourLoop`ThreeLoopEDMAmplitude`p, ccPhoto[[ccTargetOrder
        ]]];
    ccElectronRoutingPassed = Expand[(ccTargetElectron /. ccRelabelRules) - ccElectron] ===
         ConstantArray[0, 4];
    ccElectronDensPassed = Together[ccCanon[(Times @@ (ccDen[#, FourLoop`ThreeLoopEDMAmplitude`m
        ]& /@ ccTargetElectron[[2 ;; 3]]) /. ccRelabelRules) - Times @@ (ccDen[#, FourLoop`ThreeLoopEDMAmplitude`m
        ]& /@ ccElectron[[2 ;; 3]])]] === 0;
(* Strip exactly the actual tau trace and compare EVERY remaining factor in
   the stored full integrands: light word, EDM epsilon and momentum, common
   phase, all photon, electron and heavy scalar denominators. *)
    ccSourceRest = amp["Integrand"] /. ccSourceTraces[[1]] -> ccTauTracePlaceholder;
    ccTargetRest = (ccTarget["Integrand"] /. ccTargetTraces[[1]] -> ccTauTracePlaceholder)
        /. ccRelabelRules;
    ccRestDifference = Together[ccCanon[ccSourceRest] - ccCanon[ccTargetRest]];
    If[ccRestDifference =!= 0,
        ccRestDifference = Together[DiracSimplify[DiracOrder[ccRestDifference]]]
    ];
    ccAllRemainingFactorsPassed = ccRestDifference === 0;
    ccChecks = <|"ActualSourceTauWordMatchesRouting" -> ccSourceRoutingPassed, "ActualTargetTauWordMatchesRouting"
         -> ccTargetRoutingPassed, "ActualTauWordMatchesConjugatedTranspose" -> ccTauWordPassed, "AllFourTauMomentaMapToReversedNegatives"
         -> ccFourMomentaPassed, "TauDenominators" -> ccTauDensPassed, "PhotonDenominators" -> ccPhotDensPassed,
         "ElectronMomentumRouting" -> ccElectronRoutingPassed, "ElectronDenominators" -> ccElectronDensPassed,
         "AllOtherFactorsOfActualIntegrands" -> ccAllRemainingFactorsPassed|>;
    AppendTo[ccSourceRecords, <|"ID" -> amp["ID"], "MappedID" -> ccTargetID, "Port" -> ccPort,
         "MappedPort" -> ccTargetPort, "ElectronOrder" -> ccOrder, "MappedElectronOrder" -> ccTargetOrder,
         "VertexSignProduct" -> (-1) ^ 4, "Checks" -> ccChecks, "AllPassed" -> And @@ Values[ccChecks
        ]|>];
    Print[amp["ID"], " -> ", ccTargetID, " : ", And @@ Values[ccChecks]],
    {amp, ccAmps}
];

(* The reversal is an anti-automorphism of the D-dimensional Clifford algebra:
   reversing gamma_a gamma_b+gamma_b gamma_a and changing both signs preserves
   2 g_ab. Transposition of the commutator necessarily gives -sigma_ab.
   These finite D-algebra identities use no gamma5 prescription. *)

ccClifford = DiracSimplify[DiracOrder[GAD["ca"] . GAD["cb"] + GAD["cb"] . GAD["ca"] - 2 MTD[
    "ca", "cb"]]];

ccSigmaReversal = DiracSimplify[DiracOrder[I / 2 (GAD["cb"] . GAD["ca"] - GAD["ca"] . GAD["cb"
    ]) + FourLoop`ThreeLoopEDMAmplitude`SigmaD["ca", "cb"]]];

ccCliffordPassed = ccClifford === 0;
ccSigmaReversalPassed = ccSigmaReversal === 0;

ccJacobian = Det[{{-1, 0, 0}, {0, -1, -1}, {0, 0, 1}}];

(* Independent exact 4D Dirac-representation calibration. The regulated traces
   above remain D-dimensional; these matrices only calibrate C and its signs. *)

ccGamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[0,
     {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};

ccC = I ccGamma[[3]] . ccGamma[[1]];
ccCinv = Inverse[ccC];

ccGamma5 = I Dot @@ ccGamma;

ccSigma[a_, b_] :=
    I / 2 (ccGamma[[a]] . ccGamma[[b]] - ccGamma[[b]] . ccGamma[[a]]);

ccZeroQ[x_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Expand[x]]);

ccMatrixGammaPassed = And @@ Table[ccZeroQ[ccC . Transpose[ccGamma[[a]]] . ccCinv + ccGamma
    [[a]]], {a, 4}];

ccMatrixSigmaPassed = And @@ Flatten[Table[ccZeroQ[ccC . Transpose[ccSigma[a, b]] . ccCinv
    + ccSigma[a, b]], {a, 4}, {b, 4}]];

ccMatrixGamma5Passed = ccZeroQ[ccC . Transpose[ccGamma5] . ccCinv - ccGamma5];

ccMatrixEDMPassed = And @@ Flatten[Table[ccZeroQ[ccC . Transpose[ccSigma[a, b] . ccGamma5]
    . ccCinv + ccSigma[a, b] . ccGamma5], {a, 4}, {b, 4}]];

ccMetric = {1, -1, -1, -1};
ccSlash[v_] :=
    Sum[ccMetric[[a]] v[[a]] ccGamma[[a]], {a, 4}];

ccSymbolicMomentum = Array[Unique["h"]&, 4];
ccMass = Unique["mass"];

ccMatrixPropPassed = ccZeroQ[ccC . Transpose[ccMass IdentityMatrix[4] + ccSlash[ccSymbolicMomentum
    ]] . ccCinv - (ccMass IdentityMatrix[4] + ccSlash[-ccSymbolicMomentum])];

ccMatrixChecks = <|"GammaCodd" -> ccMatrixGammaPassed, "SigmaCodd" -> ccMatrixSigmaPassed,
    "Gamma5Ceven" -> ccMatrixGamma5Passed, "SigmaGamma5Codd" -> ccMatrixEDMPassed, "PropagatorNumerator"
     -> ccMatrixPropPassed|>;

ccCoveragePassed = Sort[Lookup[ccSourceRecords, "ID"]] === Sort[Lookup[ccSourceRecords, "MappedID"
    ]] && Length[DeleteDuplicates[Lookup[ccSourceRecords, "ID"]]] === 24;

ccMapAssoc = Association[#["ID"] -> #["MappedID"]& /@ ccSourceRecords];

ccInvolutionPassed = And @@ (ccMapAssoc[ccMapAssoc[#]] === #& /@ Keys[ccMapAssoc]);

ccPassed = And @@ Lookup[ccSourceRecords, "AllPassed"] && ccCliffordPassed && ccSigmaReversalPassed &&
     And @@ Values[ccMatrixChecks] && ccCoveragePassed && ccInvolutionPassed && Abs[ccJacobian] ===
     1;

(* Exports: computed records *)

Export[FileNameJoin[{ccOut, "charge_conjugation_checks.json"}], <|"WolframVersion" -> $Version,
     "FeynCalcVersion" -> $FeynCalcVersion, "Scope" -> "Exact complete unexpanded integrand relation after closed-tau-line C-conjugated transposition and affine dummy-momentum transformation",
     "Map" -> "A-rho -> A-swap13(rho); B-rho -> D-swap13(rho); C-rho -> C-swap13(rho); D-rho -> B-swap13(rho)",
     "MomentumTransformation" -> {"ell'=-ell-q_e", "k1'=q_e-k1-k2", "k2'=k2", "k3'=k1"}, "LorentzLabelTransformation"
     -> {"nu1'=nu3", "nu2'=nu2", "nu3'=nu1"}, "JacobianDeterminant" -> ccJacobian, "CVertexSignProduct"
     -> 1, "DCliffordCheck" -> ccCliffordPassed, "DSigmaTransposeSignCheck" -> ccSigmaReversalPassed,
     "Independent4DMatrixChecks" -> ccMatrixChecks, "Records" -> ccSourceRecords, "Coverage24Passed"
     -> ccCoveragePassed, "InvolutionPassed" -> ccInvolutionPassed, "AllPassed" -> ccPassed, "TaylorOrderCaveat"
     -> "The q-dependent loop-variable transformation must be made before Taylor expansion. The original raw jets are NOT pointwise identical: both ell'=-ell-q and k1'=q-k1-k2 generate derivatives of the zeroth-order integrand. In primed integration variables the difference is q_mu(-d/d ell'_mu+d/d k1'_mu)F_0. The two dimensionally regulated total derivatives integrate to zero. Integrated mass and external-p sectors can be mapped independently, with the same EDM projector and no additional sign or multiplicity.",
     "Assumptions" -> {"Cyclic closed-line traces and translation-invariant dimensionally regulated integration",
     "The local EDM is the same C-odd dual-sigma vertex used in the stored full integrands", "The all-hard region is unchanged by a shift of a hard loop momentum by soft q_e"
    }|>, "RawJSON"];

Print["Full 24-ID C-conjugation checks: ", ccPassed];

If[!ccPassed,
    Print["Charge conjugation proof failed"];
    Exit[1]
];
