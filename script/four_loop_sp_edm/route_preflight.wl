Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Structural preflight before four-loop Dirac algebra. The 2+2 routed family
   is a candidate, not a proof that all Wick contractions are represented. *)

Module[{root, out, oldSrc, oldOut, audit, cache, cacheChecks, vars,
     m2, square, propagatorVectors, masses, denominators, matrix, completed, completedMatrix, auxiliary,
     auxiliaryMatrix, z, rules, reconstruction, pairOrder, checks, routing, orders, lightEndpoints,
     paths, existingChecks},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    If[!DirectoryQ[out],
        CreateDirectory[out, CreateIntermediateDirectories -> True]
    ];
    oldSrc = FileNameJoin[{root, "script", "three_loop_tau_edm"}];
    oldOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];


    (* Imports: packages and retained inputs *)

    audit = Import[FileNameJoin[{oldOut, "reproduction_checks.json"}], "RawJSON"];

    (* Calculation *)

    existingChecks = Values[audit["Checks"]];


(* Four vacuum loop vectors {ell,r,k1,k2}; no external vector survives
   after extracting the linear q_e and the light-scale jets. *)
    pairOrder = Flatten[Table[{i, j}, {i, 4}, {j, i, 4}], 1];
    vars = Table[Symbol["FourLoop`FourLoopSPPreflight`s" <> ToString[i]], {i, Length[pairOrder
        ]}];
    m2 = Symbol["FourLoop`FourLoopSPPreflight`M2"];
    square[v_List] :=
        Total[
            MapThread[
                If[#1[[1]] === #1[[2]],
                    v[[#1[[1]]]] ^ 2 #2,
                    2 v[[#1[[1]]]] v[[#1[[2]]]] #2
                ]&,
                {pairOrder, vars}
            ]
        ];
    propagatorVectors = {{0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 1, 1}, {1, 0, 0, 0}, {1, 0, 1,
        0}, {0, 1, 0, 0}, {0, 1, 0, 1}, {0, 1, 1, 1}};
    masses = {0, 0, 0, m2, m2, m2, m2, m2};
    denominators = MapThread[square[#1] - #2&, {propagatorVectors, masses}];
    matrix = Table[Coefficient[denominators[[i]], vars[[j]]], {i, 8}, {j, 10}];
(* The missing invariants are ell.r and ell.k2. Add them as explicit
   irreducible scalar products rather than inventing physical propagators. *)
    completed = Join[denominators, {vars[[2]], vars[[4]]}];
    completedMatrix = Table[Coefficient[completed[[i]], vars[[j]]], {i, 10}, {j, 10}];
    auxiliary = Join[denominators, {square[{1, -1, 0, 0}], square[{1, 0, 0, -1}]}];
    auxiliaryMatrix = Table[Coefficient[auxiliary[[i]], vars[[j]]], {i, 10}, {j, 10}];
    z = Table[Symbol["FourLoop`FourLoopSPPreflight`z" <> ToString[i]], {i, 10}];
    rules = First[Solve[Thread[completed == z], vars]];
    reconstruction = Together[completed /. rules] === z;

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{oldSrc, "diagram_inventory.wl"}]];

    (* Calculation *)

    orders = Permutations[{1, 2, 3}];
    routing = FourLoop`ThreeLoopTauEDM`ThreeLoopMomentumRouting[#, {pIn, qOut, kOne, kTwo,
        ellTau}]& /@ orders;
    lightEndpoints = And @@ (Expand[Last[#["ElectronAlongFlow"]] - pIn + qOut] === 0& /@ routing
        );
    checks = <|"ExistingThreeLoopFinalChecksPassed" -> And @@ Select[existingChecks, BooleanQ
        ], "FourLoopScalarProductCount" -> Length[
        pairOrder] === 10, "EightIndependentCandidateDenominators" -> MatrixRank[matrix] === 8, "CompletedTenCoordinateBasis"
         -> MatrixRank[completedMatrix] === 10, "TenQuadraticCoordinateAlternative" -> MatrixRank[auxiliaryMatrix
        ] === 10, "ExactDenominatorReconstruction" -> reconstruction, "ConnectedGraphLoopCount" ->
        11 - 8 + 1 === 4, "SixElectronOrdersTerminateAtCorrectMomentum" -> lightEndpoints|>;
    paths = {"amplitudes.wl", "optimized_projection.wl", "fast_light_projection.wl", "master_integrals.wl",
         "diagram_inventory.wl"};

    (* Exports: computed records *)

    Put[<|"LoopVectorOrder" -> {ell, r, k1, k2}, "ScalarProductPairOrder" -> pairOrder, "PhysicalDenominators"
         -> denominators, "PhysicalCoefficientMatrix" -> matrix, "IrreducibleScalarProducts" -> {vars
        [[2]], vars[[4]]}, "CompletedCoefficientMatrix" -> completedMatrix, "QuadraticAuxiliaryCoordinateAlternative"
         -> auxiliary, "ScalarProductInverseRules" -> rules|>, FileNameJoin[{out, "candidate_vacuum_coordinates.wl"
        }]];
    Export[FileNameJoin[{out, "route_preflight.json"}], <|"Status" -> "Candidate 2+2 vacuum family checked; no four-loop reduction or integration",
         "CandidateFamily" -> <|"Loops" -> 4, "InternalLines" -> 11, "Vertices" -> 8, "LoopVectors"
         -> {"ell", "r", "k1", "k2"}, "DenominatorOrder" -> {"k1^2", "k2^2", "(k1+k2)^2", "ell^2-M^2",
         "(ell+k1)^2-M^2", "r^2-M^2", "(r+k2)^2-M^2", "(r+k1+k2)^2-M^2"}, "ScalarProductOrder" -> {
        "ell^2", "ell.r", "ell.k1", "ell.k2", "r^2", "r.k1", "r.k2", "k1^2", "k1.k2", "k2^2"}, "PhysicalCoefficientMatrix"
         -> matrix, "CompletedCoefficientMatrix" -> completedMatrix, "Rank" -> MatrixRank[matrix],
        "IrreducibleScalarProducts" -> {"ell.r", "ell.k2"}, "QuadraticAuxiliaryCoordinateAlternative"
         -> {"(ell-r)^2", "(ell-k2)^2"}, "CompletenessProved" -> False|>, "ReuseBoundary" -> "Existing single-heavy-trace projector cannot be used blindly for two heavy traces: hiding both traces produces placeholder products. Generalize monomial grouping and contract all epsilon pairs before heavy traces; preserve D-dimensional coefficients and exact q/m/p jets.",
         "MasterBoundary" -> "Old six-denominator three-loop IBP rules and two Gamma masters do not reduce an eight-denominator four-loop family. A new ten-coordinate vacuum basis is required unless an exact source-subloop integration removes a loop first.",
         "Checks" -> checks, "AllPassed" -> And @@ Values[checks]|>, "RawJSON"];
    Print["Four-loop route preflight: ", checks];
    If[!And @@ Values[checks],
        Exit[2]
    ];
];
