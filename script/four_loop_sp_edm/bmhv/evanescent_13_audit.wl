(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Ward audit for the full unexpanded open electron line. This proof precedes
   the m_e,p,q Taylor jets and justifies the local Ehat-current replacement
   only in the on-shell electron EDM amplitude. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

w13Root = Nest[DirectoryName, $InputFileName, 4];

w13Out = FileNameJoin[{w13Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

w13N[r_] :=
    GSD[r] + m;

w13D[r_] :=
    SPD[r] - m^2;

w13Left = DiracSimplify[Contract[Expand[w13N[r - k] . GSD[k] . w13N[r]]]];

w13Right = DiracSimplify[Expand[w13N[r - k] w13D[r] - w13N[r] w13D[r - k]]];

w13PropagatorIdentity = DiracSimplify[DiracOrder[DiracSimplify[Contract[DiracGammaExpand[ExpandScalarProduct[
    Expand[w13Left - w13Right]]]]]]];

w13GE =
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

w13G =
    MapIndexed[
        If[First[#2] === 1,
            #1,
            I #1
        ]&,
        w13GE
    ];

w13Eta = {1, -1, -1, -1, -1, -1};

w13Slash[v_List] :=
    Sum[w13Eta[[j]] v[[j]] w13G[[j]], {j, 6}];

w13SP[a_List, b_List] :=
    Total[w13Eta a b];

w13Mass = 3;
w13P = {3, 0, 0, 0, 0, 0};
w13Pprime = {5, 4, 0, 0, 0, 0};

w13Q = w13P - w13Pprime;

w13K1 = {1, 2, 3, 1, 1, -1};
w13K2 = {2, 1, -1, 2, -2, 1};

w13K3 = w13Q - w13K1 - w13K2;
w13Moms = {w13K1, w13K2, w13K3};

w13Numer[v_] :=
    w13Slash[v] + w13Mass IdentityMatrix[8];

w13Den[v_] :=
    w13SP[v, v] - w13Mass^2;

w13Open[order_, i_, j_] :=
    Module[{vertices, h1, h2},
        vertices = {w13G[[i]], w13G[[j]], w13Slash[w13K3]};
        h1 = w13P - w13Moms[[order[[1]]]];
        h2 = h1 - w13Moms[[order[[2]]]];
        vertices[[order[[3]]]] . w13Numer[h2] . vertices[[order[[2]]]] . w13Numer[h1] . vertices
            [[order[[1]]]] / (w13Den[h1] w13Den[h2])
    ];

w13ZeroMat[x_] :=
    And @@ (TrueQ[# === 0]& /@ Flatten[Expand[x]]);

w13Literal =
    Flatten[
        Table[
            With[{sum = Total[w13Open[#, i, j]& /@ Permutations[Range[3]]]},
                <|"OtherPhotonIndices" -> {i, j}, "Passed" -> w13ZeroMat[w13Numer[w13Pprime
                    ] . sum . w13Numer[w13P]]|>
            ],
            {i, 6},
            {j, 6}
        ],
        1
    ];

w13Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "FullDPropagatorWardIdentity" -> TrueQ[w13PropagatorIdentity === 0], "ExternalMomentaBarred"
     -> TrueQ[Take[w13P, -2] === Take[w13Pprime, -2] === {0, 0}], "ExternalMomentaOnShell" -> TrueQ[
    w13SP[w13P, w13P] === w13SP[w13Pprime, w13Pprime] === w13Mass^2], "MomentumConservation" ->
     TrueQ[Total[w13Moms] === w13Q], "InternalPhotonMomentaHaveHatComponents" -> And @@ (# =!=
    {0, 0}& /@ (Take[#, -2]& /@ w13Moms)), "AllThirtySixSixDimensionalOpenLineWardTests" -> And
     @@ Lookup[w13Literal, "Passed"]|>;

w13Result = <|"Scope" -> "Full unexpanded open-line electron Ward identity, on-shell external barred electron momenta; all three internal photon momenta may be D-dimensional",
     "PropagatorIdentity" -> HoldForm[S[r - k] . slash[k] . S[r] == S[r - k] - S[r]], "AlgebraicProof"
     -> "The three placements of photon3 for each order of photons1,2 telescope by S(r-k) slash(k) S(r)=S(r-k)-S(r). Remaining endpoint terms contain the external inverse electron propagators and vanish on-shell. Sum all six orders before Taylor expansion.",
     "LocalEhatReplacement" -> HoldForm[(h[mu] slashHat[h] / h^2 - gammaHat[mu]) . gamma5 -> -gammaHat[
    mu] . gamma5], "ReplacementDomain" -> "On-shell EDM amplitude after complete six-order open-line sum, including both m_e and p jets; not an off-shell matrix identity",
     "FiniteDimensionalCrosscheck" -> w13Literal, "Checks" -> w13Checks, "AllPassed" -> And @@
    Values[w13Checks]|>;

(* Exports: computed records *)

Put[w13Result, FileNameJoin[{w13Out, "evan13_ward.wl"}]];

Export[FileNameJoin[{w13Out, "evan13_ward_checks.json"}], <|"Scope" -> w13Result["Scope"],
    "Checks" -> w13Checks, "AllPassed" -> And @@ Values[w13Checks], "WolframVersion" -> $Version,
     "FeynCalcVersion" -> $FeynCalcVersion,   "CompleteFourLoopMatching" -> False|>,
     "RawJSON"];

Print["EVAN13_WARD_CHECKS=", w13Checks];

If[!TrueQ[And @@ Values[w13Checks]],
    Exit[2]
];

(* Independent phase calibration from the physical barred H1 dipole.
   The identity holds against an arbitrary H3 matrix by trace cyclicity;
   no integrated EDM constant or archived value is used. *)

(* Calculation *)

w13Sigma = I / 2 (GA[mu] . GS[h] - GS[h] . GA[mu]);

w13H1Mass = M BB / 2 (GS[h] . GA[mu] - GA[mu] . GS[h]);

w13ContactMass = DiracSimplify[(I GA[5]) . w13H1Mass + w13H1Mass . (I GA[5])];

w13ContactIdentity = DiracSimplify[DiracOrder[DiracSimplify[w13ContactMass + 2 M BB w13Sigma
     . GA[5]]]];

w13SourceDipole = -eOS CSP M BB / (8 Pi^2);

w13SourceKernel = I eOS CSP w13ContactMass / (16 Pi^2);

w13SourceKernelIdentity = DiracSimplify[DiracOrder[DiracSimplify[w13SourceKernel - I w13SourceDipole
     w13Sigma . GA[5]]]];

(* One closed tau loop: dipole vertex, six QED vertices, six fermion
   propagators, three photon propagators, closed-fermion minus sign. *)

w13LocalBeforeTauLoop = (I dLocal) (I eOS) ^ 6 I^6 (-I) ^ 3 (-1);

w13LocalAfterTauLoop = Simplify[w13LocalBeforeTauLoop I / (16 Pi^2)];

w13UniformSourcePhase = Simplify[(w13LocalAfterTauLoop /. dLocal -> w13SourceDipole) / (2 M
     BB)];

w13UniformPhaseExpected = -I eOS^7 CSP / (16 Pi^2) ^ 2;

w13P4 = eOS me CSP / (8 Pi^2) (eOS^2 / (4 Pi^2)) ^ 3;

w13PhysicalElectronMatching = Simplify[-2 me w13UniformSourcePhase (I / (16 Pi^2)) ^ 2 I RR
    ];

w13NormalizedMatching = Simplify[w13PhysicalElectronMatching / w13P4];

w13PhaseChecks = <|"PhysicalH1MatrixIdentity" -> TrueQ[w13ContactIdentity === 0], "PhysicalOnePhotonSourceDipoleKernel"
     -> TrueQ[w13SourceKernelIdentity === 0], "ClosedLocalDipoleDiagramPhase" -> TrueQ[Simplify[
    w13LocalAfterTauLoop - I eOS^6 dLocal / (16 Pi^2)] === 0], "UniformQuarticWickFunctionalPhase"
     -> TrueQ[Simplify[w13UniformSourcePhase - w13UniformPhaseExpected] === 0], "LeadingSPNormalizedCoefficientOneOver64"
     -> TrueQ[w13NormalizedMatching === RR / 64]|>;

w13PhaseResult = <|"Scope" -> "Uniform four-tau Wick-functional sewing phase fixed by the independently calculated physical H1 source dipole",
     "PhysicalH1Contact" -> w13ContactMass, "ArbitraryH3ClosedTraceIdentity" -> HoldForm[-Tr[(P
     . H1Mass + H1Mass . P) . H3] == 2 M BB Tr[sigmaBar . gamma5 . H3]], "LocalSourceDipole" ->
     w13SourceDipole, "LocalDiagramPhaseBeforeHeavyLoopMeasure" -> w13LocalBeforeTauLoop, "LocalDiagramPhaseAfterHeavyLoopMeasure"
     -> w13LocalAfterTauLoop, "UniformWickFunctionalSourcePhaseBeforeOuterMeasures" -> w13UniformSourcePhase,
     "ProjectedKernelConvention" -> "R=(C_mass+2C_p)/i for the complete W=-Tr(P{H1,H3}); all tau photon orders included, electron orders averaged with 1/6",
     "PhysicalElectronMatching" -> w13PhysicalElectronMatching, "NormalizedSourceMatching" -> w13NormalizedMatching,
     "InternalPortMultiplicity" -> "Three source ports become3 only after full photon relabelling/integration; representative source port3 retained",
     "Checks" -> w13PhaseChecks, "AllPassed" -> And @@ Values[w13PhaseChecks]|>;

(* Exports: computed records *)

Put[w13PhaseResult, FileNameJoin[{w13Out, "evan13_phase.wl"}]];

Export[FileNameJoin[{w13Out, "evan13_phase_checks.json"}], <|"Scope" -> w13PhaseResult["Scope"
    ], "Checks" -> w13PhaseChecks, "AllPassed" -> And @@ Values[w13PhaseChecks],   "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion,  "CompleteFourLoopMatching" ->
     False|>, "RawJSON"];

Print["EVAN13_PHASE_CHECKS=", w13PhaseChecks];

If[!TrueQ[And @@ Values[w13PhaseChecks]],
    Exit[2]
];
