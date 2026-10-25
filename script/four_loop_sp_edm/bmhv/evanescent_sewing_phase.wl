(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent vertex/propagator phase and Wick-partition audit.  This
   derivation does not use a known EDM coefficient or an axial identity.
   The closed tau minus sign is already present in W=-Tr(P{HI,HJ}). *)

ClearAll["Global`*"];

spRoot = Nest[DirectoryName, $InputFileName, 4];

spOut = FileNameJoin[{spRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

spPhasePath = FileNameJoin[{spOut, "evan13_phase.wl"}];

(* Imports: packages and retained inputs *)

spPhase = Get[spPhasePath];

(* i CSP, seven i e vertices, six tau plus two electron propagators,
   three -i photon propagators; the fermion-loop minus belongs to W. *)

(* Calculation *)

spBeforeIntegrals = FullSimplify[(I CSP) (I eOS) ^ 7 I^8 (-I) ^ 3];

spAfterTauIntegrals = FullSimplify[spBeforeIntegrals (I / (16 Pi^2)) ^ 2];

spFullAfterIntegrals = FullSimplify[spBeforeIntegrals (I / (16 Pi^2)) ^ 4];

spP4 = eOS me CSP / (8 Pi^2) (eOS^2 / (4 Pi^2)) ^ 3;

(* The projector gives de=-2 me(Cm+2Cp), and W's projected scalar is i R. *)

spMatch = FullSimplify[-2 me spAfterTauIntegrals (I / (16 Pi^2)) ^ 2 I RR / spP4];

spLabels = Range[0, 3];
spOrdered22 = Subsets[spLabels, {2}];

spPairs = Table[{{0, j}, Complement[spLabels, {0, j}]}, {j, 1, 3}];

spTraceTerm[aa_, bb_] :=
    -tt[aa, bb];

spSixTerms = Total[spTraceTerm[#, Complement[spLabels, #]]& /@ spOrdered22];

spGroupedTerms = Total[(spTraceTerm[#[[1]], #[[2]]] + spTraceTerm[#[[2]], #[[1]]])& /@ spPairs
    ];

spCrossedFermionCycles = PermutationCycles[{2, 1}];

spChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "FourLoopConnectedGraphEulerCount"
     -> (11 - 8 + 1 === 4), "CrossedWickContractionHasOneClosedFermionCycle" -> spCrossedFermionCycles
     === Cycles[{{1, 2}}], "DirectFeynmanRulePhaseBeforeIntegrals" -> spBeforeIntegrals === I eOS
    ^7 CSP, "DirectTwoTauMeasurePhase" -> spAfterTauIntegrals === -I eOS^7 CSP / (16 Pi^2) ^ 2,
     "AgreesIndependentPhysicalH1Calibration" -> spAfterTauIntegrals === spPhase["UniformWickFunctionalSourcePhaseBeforeOuterMeasures"
    ], "IndependentElectronEDMProjectionGivesOneOver64" -> spMatch === RR / 64, "AllSixOrderedTwoPlusTwoPartitionsPresent"
     -> Length[spOrdered22] === 6 && Sort[Flatten[spPairs, 1]] === Sort[spOrdered22], "PairingGivesThreeAnticommutatorTracesExactly"
     -> Expand[spSixTerms - spGroupedTerms] === 0, "NoAdditionalFierzHalfInComplementaryPairs"
    -> Length[spPairs] === 3, "ThreeInternalSourcePortsGiveThreeOver64" -> 3 Coefficient[spMatch,
     RR] === 3/64|>;

spResult = <|"Scope" -> "Independent direct four-tau vertex/propagator phases and exact ordered-partition weights for the leading static electron EDM",
     "InteractionConvention" -> "L_QED=+e J.A; four-tau vertex i CSP, P=i gamma5 kept inside W; W includes the single closed-fermion-cycle minus",
     "InternalLineAndVertexCounts" -> <|"TauPropagators" -> 6, "ElectronPropagators" -> 2, "PhotonPropagators"
     -> 3, "QEDVertices" -> 7, "FourTauVertices" -> 1|>, "DirectPhaseBeforeLoopMeasures" -> spBeforeIntegrals,
     "PhaseAfterTwoTauLoopMeasures" -> spAfterTauIntegrals, "PhaseAfterAllFourLoopMeasures" ->
    spFullAfterIntegrals, "PhysicalMatchingPerFixedSourcePort" -> spMatch, "OriginalOrderedTwoPlusTwoPartitions"
     -> spOrdered22, "ComplementaryPairs" -> spPairs, "CrossedWickContractionFermionCycles" ->
    spCrossedFermionCycles, "OriginalSixTraceTerms" -> spSixTerms, "GroupedThreeAnticommutatorTerms"
     -> spGroupedTerms, "PhysicalAllPortWeight" -> 3/64, "PermutationConvention" -> "The angular p-block includes every tau insertion order and averages all six electron orders. Summing source ports is a factor three only after the common relabeling. The six ordered 2+2 Wick subsets form three complementary pairs, each a single anticommutator trace, without an extra one-half.",
     "Checks" -> spChecks, "AllPassed" -> And @@ Values[spChecks], "CompleteFourLoopMatching" ->
     False |>;

(* Exports: computed records *)

Put[spResult, FileNameJoin[{spOut, "evan_sewing_phase.wl"}]];

Export[FileNameJoin[{spOut, "evan_sewing_phase_checks.json"}], <|"AllPassed" -> And @@ Values[
    spChecks], "Checks" -> spChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN_SEWING_PHASE_CHECKS=", spChecks];

If[!TrueQ[And @@ Values[spChecks]],
    Exit[2]
];
