(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact static-electron routing checks only. No amplitudes, traces or loop integrals. *)

Module[{root, inventory, vectors, p, qOut, k1, k2, ell, mass, routing, photons, electron, tau,
     incomingConvention, norm, zeroQ, checks, rows, allPassed, output, sourcePaths},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]];

    (* Calculation *)

    inventory = FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[];
    vectors = Array[Unique["component"]&, {5, 4}];
    {p, qOut, k1, k2, ell} = vectors;
    mass = Unique["mass"];
    zeroQ[expr_] := And @@ (TrueQ[# === 0]& /@ Flatten[{Expand[expr]}]);
    norm[v_] := v . DiagonalMatrix[{1, -1, -1, -1}] . v;
    rows =
        Map[
            Function[diagram,
                routing = FourLoop`ThreeLoopTauEDM`ThreeLoopMomentumRouting[diagram["ElectronPhotonOrder"
                    ], {p, qOut, k1, k2, ell}];
                photons = routing["PhotonMomenta"];
                electron = routing["ElectronAlongFlow"];
                tau = routing["TauAlongFlow"];
                incomingConvention = FoldList[Plus, p, -photons[[diagram["ElectronPhotonOrder"
                    ]]]];
                checks = <|"PhotonConservation" -> zeroQ[Total[photons] - qOut], "ElectronVertexConservation"
                     -> zeroQ[Differences[electron] + photons[[diagram["ElectronPhotonOrder"]]]], "ExternalEmissionConservation"
                     -> zeroQ[Last[electron] + qOut - p], "TauInternalVertexConservation" -> zeroQ[Differences[
                    tau] - photons], "TauExternalVertexConservation" -> zeroQ[Last[tau] - First[tau] - qOut], "IncomingPhotonConventionMomenta"
                     -> zeroQ[incomingConvention - electron], "IncomingPhotonConventionDenominators" -> zeroQ[(
                    norm[#] - mass^2& /@ incomingConvention[[2 ;; 3]]) - (norm[#] - mass^2& /@ electron[[2 ;; 3
                    ]])], "LoopCount" -> TrueQ[Total[Values[diagram["InternalLines"]]] - diagram["Vertices"] +
                    1 == 3]|>;
                <|"ID" -> diagram["ID"], "Checks" -> checks, "Passed" -> And @@ Values[checks
                    ]|>
            ],
            inventory["Diagrams"]
        ];
    allPassed = Length[rows] == 24 && Length[DeleteDuplicates[Lookup[rows, "ID"]]] == 24 &&
         And @@ Lookup[rows, "Passed"];
    output = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    sourcePaths = FileNameJoin[{root, "script", "three_loop_tau_edm", #}]& /@ {"diagram_inventory.wl",
         "kinematics_check.wl"};

    (* Exports: computed records *)

    Export[FileNameJoin[{output, "diagram_inventory.json"}], inventory, "RawJSON"];
    Export[FileNameJoin[{output, "kinematics_checks.json"}], <|"Version" -> $Version, "PersonalInitializationDisabled"
         -> MemberQ[$CommandLine, "-noinit"], "Channel" -> inventory["Channel"], "Metric" -> {1, -1,
         -1, -1}, "Method" -> "Exact polynomial identities with generic four-vector components; no numerical samples",
         "Scope" -> "Momentum conservation and incoming/outgoing photon convention conversion only; no vertex signs or Dirac algebra checked",
         "FeynmanPrescription" -> "+i0 retained in propagators; not evaluated by polynomial checks",
         "OnShell" -> "p^2=pPrime^2=m_e^2; extract the linear q_e term before q_e->0", "DiagramCount"
         -> Length[rows], "AllPassed" -> allPassed, "PhysicsAmplitudeCalculation"
         -> "Not started", "Checks" -> rows|>, "RawJSON"];
    Print["Static-electron routing checks: ", Count[Lookup[rows, "Passed"], True], "/", Length[
        rows]];
    If[!TrueQ[allPassed],
        Print[Select[rows, !TrueQ[#["Passed"]]&]];
        Exit[1]
    ];
];
