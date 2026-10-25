(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Leading-power region analysis for the gauge-invariant static vertex.
   k1+k2+k3=q_e, so two soft photons imply that all three are soft.
   Ward power counting is applied to the complete heavy-loop permutation sum,
   never to an isolated diagram. The local Ward identities are checked by derive.wl. *)

Module[{root, out, inventory, photonRegions, analysis, byDiagram, dim},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]];

    (* Calculation *)

    inventory = FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[];
    photonRegions = {<|"Name" -> "HHH", "SoftPorts" -> {}|>, <|"Name" -> "SHH", "SoftPorts"
         -> {1}|>, <|"Name" -> "HSH", "SoftPorts" -> {2}|>, <|"Name" -> "HHS", "SoftPorts" -> {3}|>,
         <|"Name" -> "SSS", "SoftPorts" -> {1, 2, 3}|>};
    byDiagram =
        Map[
            Function[diagram,
                <|
                    "ID" -> diagram["ID"],
                    "Regions" ->
                        Map[
                            Function[region,
                                Module[{soft = region["SoftPorts"], nSoftElectron, power},
                                    nSoftElectron = Count[diagram["ElectronPhotonOrder"][[{
                                        1, 3}]], i_ /;
                                        MemberQ[soft, i]];
                                    power =
                                        Switch[Length[soft],
                                            0,
                                                1,
                                            1,
                                                dim - 2 - nSoftElectron + 1,
                                            3,
                                                2 dim - 6 - 2 + 3
                                        ];
                                    <|
                                        "PhotonRegion" -> region["Name"],
                                        "SoftElectronPropagators" -> nSoftElectron,
                                        "SoftDegreeAfterExternalQ" -> ToString[power, InputForm
                                            ],
                                        "DegreeAtD4" -> (power /. dim -> 4),
                                        "LeadingOrderContribution" ->
                                            If[Length[soft] == 0,
                                                "Taylor-expanded in amplitudes.wl",
                                                "Power suppressed in the gauge-invariant sum"

                                            ]
                                    |>
                                ]
                            ],
                            photonRegions
                        ]
                |>
            ],
            inventory["Diagrams"]
        ];
    analysis = <|"Scope" -> "Static q_e-linear vertex; leading m/M after the complete photon-permutation sum",
         "Scaling" -> "m,p -> lambda*(m,p); external q_e already factored out; hard momenta are O(M)",
         "Method" -> "Subgraph/linear-combination region analysis in the Euclidean continuation; each expanded region integrates over full momentum space",
         "HardTauLoop" -> "Required: a soft tau-loop residual momentum enters only Taylor polynomials; its integration is scaleless in dimensional regularization",
         "HardPhotons" -> "All hard: explicit q*m and q*p Taylor coefficients saved for all 24 graphs",
         "SingleSoftPhoton" -> "Three cases include k1 soft, k2 soft, and k1+k2 soft (k3 soft), even when k1 and k2 separately are hard",
         "SoftWardFactors" -> "The complete massive tau-loop photon amplitude supplies one power of each soft photon momentum; the external photon also supplies q_e",
         "MixedCounting" -> "lambda^D measure * lambda^-2 photon * at worst lambda^-1 electron * lambda^1 Ward = lambda^(D-2); middle soft slot is lambda^(D-1)",
         "AllSoftCounting" -> "lambda^(2D) two measures * lambda^-6 three photons * lambda^-2 two electrons * lambda^3 Ward = lambda^(2D-5)",
         "ForbiddenAssignments" -> "Exactly one hard photon (two soft) is incompatible with k1+k2+k3=q_e; hard cancellations are the single-soft linear-combination regions above",
         "Overlap" -> "Expanded integrands use full-space dimensionally regularized integration; polynomial/scaleless overlaps vanish. UV and IR poles remain distinguished until summed",
         "Limits" -> "This is leading-power analysis, not a computation of subleading soft-region integrals or general gauge-parameter cancellation", "Diagrams" ->
         byDiagram|>;

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "regions.json"}], analysis, "RawJSON"];
    Print["Regions recorded for ", Length[byDiagram], " labelled diagrams; all-hard leading coefficients retained."
        ];
];
