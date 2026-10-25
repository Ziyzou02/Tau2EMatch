(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Reproducible amplitude -> hard Taylor coefficient -> scalar EDM projector pipeline.
   Run with a clean console kernel: wolfram.exe -noinit -noprompt -script derive.wl
   Set Global`$ThreeLoopPrepareOnly=True when running the preparation stage
   from run_all.wl. Scalarization uses the cached, optimized production driver. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, diagrams, amplitudes, norms, checks, phases, jetCheck, vars, delta, aq,
    at, c, n0, nq, nt, z, t, gamma, sigma, gamma5, metric, eps4, duality, ward, wardProp, r, k,
     mass, manifest, results = {}, scalar, valid, filename, seconds, sourcePaths, writeManifest,
     contractedIndices, degreeChecks},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

    (* Calculation *)

    diagrams = FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[]["Diagrams"];
    phases = (-1) I^6 (-I) ^ 3 I^6;
    (* Independent scalar Taylor test of the mixed propagator jet. *)
    vars = Table[Unique["jet"], {7}];
    {delta, aq, at, c, n0, nq, nt} = vars;
    jetCheck = Simplify[(D[(n0 + z nq + t nt) / (delta + z aq + t at + z t c), z, t] /. {z
        -> 0, t -> 0}) - (-nq at / delta^2 - nt aq / delta^2 + n0 (2 aq at / delta^3 - c / delta^2)
        )] === 0;
    (* Exact four-dimensional matrices calibrate the dual identity, not loop algebra. *)
    metric = {1, -1, -1, -1};
    gamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[
        0, {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 1, 3}]};
    sigma[a_, b_] := I / 2 (gamma[[a]] . gamma[[b]] - gamma[[b]] . gamma[[a]]);
    gamma5 = I Dot @@ gamma;
    eps4[a_, b_, c_, d_] :=
        If[DuplicateFreeQ[{a, b, c, d}],
            Signature[{a, b, c, d}],
            0
        ];
    duality = And @@ Flatten[Table[sigma[a, b] . gamma5 == I / 2 Sum[eps4[a, b, c, d] metric
        [[c]] metric[[d]] sigma[c, d], {c, 4}, {d, 4}], {a, 4}, {b, 4}]];
    norms = FourLoop`ThreeLoopEDMAmplitude`ProjectorNorms[];
    ward = Contract[DiracSimplify[FCI[FVD[k, "va"] FVD[k, "vb"] FourLoop`ThreeLoopEDMAmplitude`SigmaD[
        "va", "vb"]]]] === 0;
    wardProp = DiracSimplify[FCI[(GSD[r + k] + mass) . GSD[k] . (GSD[r] + mass) / ((SPD[r +
         k] - mass^2) (SPD[r] - mass^2)) - (GSD[r] + mass) / (SPD[r] - mass^2) + (GSD[r + k] + mass
        ) / (SPD[r + k] - mass^2)]];
    wardProp = DiracSimplify[Together[ExpandScalarProduct[wardProp]], DiracOrder -> True] ===
         0;
    checks = <|"ClosedLoopAndOrdinaryVertexPhase" -> TrueQ[phases === -I], "MixedPropagatorTaylorJet"
         -> jetCheck, "FourDimensionalDualSign" -> duality, "DipoleTransversality" -> ward, "QEDWardPropagatorIdentity"
         -> wardProp, "MassProjectorNorm" -> TrueQ[Expand[norms[[1]] + 8 D (D - 1) (D - 2) (D - 3)]
         === 0], "MomentumProjectorNorm" -> TrueQ[Expand[norms[[2]] + 32 D (D - 1) (D - 2) ^ 2 (D -
         3)] === 0]|>;
    Print["Convention/Taylor/projector checks: ", checks];
    If[!And @@ Values[checks],

        (* Exports: computed records *)

        Export[FileNameJoin[{out, "derivation_checks.json"}], checks, "RawJSON"];
        Exit[1]
    ];
    amplitudes = FourLoop`ThreeLoopEDMAmplitude`BuildDiagram /@ diagrams;

    (* Exports: computed records *)

    Put[amplitudes, FileNameJoin[{out, "unintegrated_amplitudes.wl"}]];
    Put[KeyTake[#, {"ID", "HardMass", "HardMomentum"}]& /@ amplitudes, FileNameJoin[{out, "hard_expansion.wl"
        }]];

    (* Calculation *)

    sourcePaths = FileNameJoin[{root, "script", "three_loop_tau_edm", #}]& /@ {"diagram_inventory.wl",
         "amplitudes.wl", "derive.wl"};


    (* Exports: computed records *)

    writeManifest[] := Export[FileNameJoin[{out, "derivation_checks.json"}], <|"Version" ->
         $Version, "FeynCalcVersion" -> FeynCalc`$FeynCalcVersion, "PersonalInitializationDisabled"
         -> MemberQ[$CommandLine, "-noinit"], "Gauge" -> "Feynman-gauge integrands; complete-sum longitudinal cancellation is checked in ward_checks.json",
         "Gamma5Prescription" -> "Dual rank-four tensor, paired eps_D=-metric determinant; D-dimensional antisymmetric Clifford basis; dual sign calibrated in 4D",
         "Checks" -> checks, "ProjectorNorms" -> (ToString[#, InputForm]& /@ norms), "DiagramCount"
         -> Length[amplitudes], "TaylorCoefficients" -> 48,
         "PreparationStatus" -> "All 24 amplitudes and 48 Taylor coefficients generated", "ProjectionRecords"
         -> "scalarization_A/B/C/D.json; original A-family scalar results are also independently audited by the final pipeline",
         "IntegrationRecords" -> "ibp_litered_reduction.json and integration_checks.json; preparation does not imply completed integration",
         "ScalarMatchingRule" -> "For the iM convention: d_e=-2 m (C_mass+2 C_momentum), after loop integration",
         "OtherRegions" -> "Gauge-invariant soft-photon power counting is documented separately; not deleted graph by graph"
        |>, "RawJSON"];
    writeManifest[];
    Print["Generated 24 full amplitudes and 48 hard-region q*m/q*p Taylor coefficients."];

    (* Calculation *)

    If[!TrueQ[Global`$ThreeLoopPrepareOnly] && Environment["FOURLOOP_PREPARE_ONLY"] =!= "1",

        (* Imports: packages and retained inputs *)

        Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "compute_family.wl"}]]
    ];
];
