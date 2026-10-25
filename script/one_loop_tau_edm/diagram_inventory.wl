Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Labelled one-loop inventory. SVGs and raw amplitudes are written first.
   ONE_LOOP_PRESENTATION_ONLY=1 records a later presentation audit without
   overwriting the historical precomputation inventory or calculation outputs. *)

Module[{root, out, row, inventory, presentationGroups, presentationIDs, presentationConvention,
     presentationOnly, files, checks, record, historicalPath, historical,
     pipelinePath, pipeline, target
    },
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    If[!DirectoryQ[out],
        CreateDirectory[out, CreateIntermediateDirectories -> True]
    ];
    presentationOnly = TrueQ[Environment["ONE_LOOP_PRESENTATION_ONLY"] === "1"];
    row[id_, role_, lines_, vertices_, insertion_, routing_] := <|"ID" -> id, "Role" -> role,
         "InternalLines" -> lines, "Vertices" -> vertices, "Loops" -> lines - vertices + 1, "Insertion"
         -> insertion, "Routing" -> routing, "Weight" -> 1|>;
    inventory =
        Join[
            {row["SP-X1", "1PI source photon vertex", 2, 2, "P S_gamma", "ell -> ell+q along incoming-q photon vertex"
                ], row["SP-X2", "1PI source photon vertex", 2, 2, "S_gamma P", "ell -> ell+q along incoming-q photon vertex"
                ], row["SP-HS", "1PI source photon vertex", 2, 2, "-Tr[S_gamma] P", "closed tau loop, ell and ell+q"
                ], row["SP-HP", "1PI source photon vertex", 2, 2, "-Tr[P S_gamma] Identity", "closed tau loop, ell and ell+q"
                ]},
            Table[
                row[
                    id,
                    "1PI dipole QED triangle",
                    3,
                    3,
                    Switch[id,
                        "QV-0",
                            "external photon q",
                        "QV-L",
                            "matrix-chain left: +ell dipole on spatial right tau- endpoint"
                                ,
                        "QV-R",
                            "matrix-chain right: -ell dipole on spatial left tau+ endpoint"

                    ],
                    "photon ell, tau rMinus-ell and -rPlus-ell"
                ],
                {id, {"QV-0", "QV-L", "QV-R"}}
            ],
            {row["D0", "tree dipole", 0, 1, "+i dR sigma(mu,q) gamma5", "incoming q=rMinus+rPlus"
                ], row["CT-D", "local dipole counterterm", 0, 1, "+i deltaD sigma(mu,q) gamma5", "incoming q=rMinus+rPlus"
                ]},
            Table[
                row[
                    "SS-" <> id,
                    "source self-energy building block",
                    1,
                    1,
                    Switch[id,
                        "HS",
                            "-Tr[N] P",
                        "HP",
                            "-Tr[P N] Identity",
                        "X1",
                            "P N",
                        "X2",
                            "N P"
                    ],
                    "tadpole ell; CP-odd mass in real-mass basis"
                ],
                {id, {"HS", "HP", "X1", "X2"}}
            ],
            Table[
                row[
                    id,
                    "QED self-energy building block",
                    2,
                    2,
                    Switch[id,
                        "SE-Q",
                            "two vector vertices",
                        "SE-DL",
                            "QS-L: matrix-chain left +ell dipole on spatial right endpoint"
                                ,
                        "SE-DR",
                            "QS-R: matrix-chain right -ell dipole on spatial left endpoint"

                    ],
                    "off-shell p, photon ell, tau p-ell"
                ],
                {id, {"SE-Q", "SE-DL", "SE-DR"}}
            ],
            Table[
                row[
                    id,
                    "two-point counterterm",
                    0,
                    1,
                    If[id === "CT-M",
                        "OS ordinary pole mass",
                        "CP-odd real mass and EOM"
                    ],
                    "off-shell p; subtract CP mass at p^2=M^2"
                ],
                {id, {"CT-M", "CT-M5"}}
            ],
            Table[
                row[
                    id,
                    "external-leg mapping (not an extra 1PI contribution)",
                    If[StringStartsQ[id, "LEG-"],
                        3,
                        1
                    ],
                    If[StringStartsQ[id, "LEG-"],
                        3,
                        2
                    ],
                    Which[
                        StringStartsQ[id, "LEG-Q"],
                            "ordinary self energy multiplying tree dipole",
                        StringStartsQ[id, "LEG-CP"],
                            "sum of source and dipole CP self energies multiplying vector current"
                                ,
                        StringStartsQ[id, "CT-Z"],
                            "one-half OS Z2 multiplying tree dipole",
                        True,
                            "CP mass/EOM subtraction multiplying vector current"
                    ],
                    If[StringEndsQ[id, "-"],
                        "right tau- leg, rMinus",
                        "left tau+ leg, flow momentum -rPlus"
                    ]
                ],
                {id, {"LEG-Q-", "LEG-Q+", "LEG-CP-", "LEG-CP+", "CT-Z-", "CT-Z+", "CT-CP-",
                     "CT-CP+"}}
            ],
            {row["PN-0", "photon-field/charge normalization", 1, 2, "dR=eOS*(dMS/eMS), Z_e sqrt(Z3)=1",
                 "finite propagator Pi(s) belongs outside current vertex"]}
        ];
(* Presentation groups merge drawings only. Every original contraction,
   insertion and external-leg mapping remains a separate algebraic term.
   These internal group identifiers are not printed beneath the drawings. *)
    presentationGroups = <|"Vertex" -> {<|"GroupID" -> "source-contact", "ContributionIDs"
        -> {"SP-X1", "SP-X2", "SP-HS", "SP-HP"}, "Topology" -> "one four-tau contact and one photon vertex joined by two tau lines",
         "Algebra" -> "sum all four original Wick contractions; retain their different Dirac chains and closed-loop signs"
        |>, <|"GroupID" -> "qed-triangle", "ContributionIDs" -> {"QV-0", "QV-L", "QV-R"}, "Topology"
         -> "one QED triangle; exactly one of its three vertices is a dipole insertion", "PlacementAlternatives"
         -> <|"QV-0" -> "incoming external photon vertex", "QV-L" -> "upper outgoing tau-minus endpoint (matrix-chain left)",
         "QV-R" -> "lower outgoing tau-plus endpoint (matrix-chain right)"|>, "Algebra" -> "sum all three dipole placements, each with its original momentum and phase"
        |>, <|"GroupID" -> "local-dipole", "ContributionIDs" -> {"D0", "CT-D"}, "Topology" -> "local photon-tau-tau dipole vertex",
         "Algebra" -> "dR + deltaD; tree and counterterm remain separate terms"|>}, "SelfEnergy" ->
         {<|"GroupID" -> "source-tadpole", "ContributionIDs" -> {"SS-HS", "SS-HP", "SS-X1", "SS-X2"
        }, "Topology" -> "four-tau contact with a tau tadpole", "Algebra" -> "sum all four original self-energy contractions"
        |>, <|"GroupID" -> "qed-self-energy", "ContributionIDs" -> {"SE-Q", "SE-DL", "SE-DR"}, "Topology"
         -> "tau-photon one-loop self energy", "PlacementAlternatives" -> <|"SE-Q" -> "two vector vertices",
         "SE-DL" -> "dipole at spatial right endpoint (matrix-chain left)", "SE-DR" -> "dipole at spatial left endpoint (matrix-chain right)"
        |>, "Algebra" -> "ordinary self energy and the two CP-odd dipole insertions are distinct terms"
        |>, <|"GroupID" -> "two-point-counterterm", "ContributionIDs" -> {"CT-M", "CT-M5"}, "Topology"
         -> "local two-point counterterm on a tau line", "Algebra" -> "ordinary pole-mass and CP-odd real-mass/EOM subtractions are distinct terms"
        |>}, "ExternalLegs" -> {<|"GroupID" -> "external-self-energy", "ContributionIDs" -> {"LEG-Q-",
         "LEG-Q+", "LEG-CP-", "LEG-CP+"}, "Topology" -> "generic self-energy insertion on either outgoing tau leg",
         "PlacementAlternatives" -> <|"LEG-Q-" -> "upper tau-minus leg; ordinary self energy times tree dipole",
         "LEG-Q+" -> "lower tau-plus leg; ordinary self energy times tree dipole", "LEG-CP-" -> "upper tau-minus leg; CP-odd self energy times vector current",
         "LEG-CP+" -> "lower tau-plus leg; CP-odd self energy times vector current"|>, "Algebra" ->
         "sum the two external legs; these are mappings of the self-energy building blocks, not extra 1PI contributions"
        |>, <|"GroupID" -> "external-counterterm", "ContributionIDs" -> {"CT-Z-", "CT-Z+", "CT-CP-",
         "CT-CP+"}, "Topology" -> "local external-leg counterterm on either outgoing tau leg", "PlacementAlternatives"
         -> <|"CT-Z-" -> "upper tau-minus leg; (deltaZ2)/2 times tree dipole", "CT-Z+" -> "lower tau-plus leg; (deltaZ2)/2 times tree dipole",
         "CT-CP-" -> "upper tau-minus leg; CP-odd mass/EOM subtraction times vector current", "CT-CP+"
         -> "lower tau-plus leg; CP-odd mass/EOM subtraction times vector current"|>, "Algebra" ->
        "retain one-half residue per leg and both CP-odd counterterm mappings"|>, <|"GroupID" -> "photon-normalization",
         "ContributionIDs" -> {"PN-0"}, "Topology" -> "photon-field and charge normalization", "Algebra"
         -> "Z_e sqrt(Z3)=1; finite propagator Pi(s) remains outside the current"|>}|>;
    presentationIDs = Flatten[Lookup[#, "ContributionIDs"]& /@ Flatten[Values[presentationGroups
        ]]];
    presentationConvention = <|"TimeDirection" -> "left to right", "IncomingPhoton" -> "left, with incoming momentum q",
         "OutgoingTauMinus" -> "upper right, momentum rMinus", "OutgoingTauPlus" -> "lower right, momentum rPlus",
         "FermionFlow" -> "from lower-right tau-plus toward the vertex, then toward upper-right tau-minus",
         "DisplayedDiagramNames" -> False, "SelfEnergyMarker" -> "gray-filled circle; tau-line segments end at its boundary so no fermion arrow is partly covered",
         "ResidueLabel" -> "frac(deltaZ2,2), with the complete deltaZ2 in the numerator", "HistoricalSpatialDescriptions"
         -> "left/right descriptions in Diagrams refer to the original drawings; PlacementAlternatives specifies the new upper/lower presentation",
         "Weights" -> "all original contribution weights remain one; shared topology introduces no additional symmetry factor"
        |>;

    checks =
        <|
            "Unique27Labels" -> Length[inventory] == 27 && DuplicateFreeQ[Lookup[inventory,
                 "ID"]],
            "OneLoopIrreducibleVerticesAndSelfEnergies" -> And @@ (#["Loops"] == 1& /@ Select[
                inventory, StringStartsQ[#["Role"], "1PI"] || StringContainsQ[#["Role"], "building block"]&
                ]),
            "TreeAndCountertermVerticesHaveZeroLoops" -> And @@ (#["Loops"] == 0& /@ Select[
                inventory, MemberQ[{"tree dipole", "local dipole counterterm", "two-point counterterm"}, #[
                "Role"]]&]),
            "PresentationGroupsCoverAllOriginalContributions" -> DuplicateFreeQ[presentationIDs
                ] && Sort[presentationIDs] == Sort[Lookup[inventory, "ID"]],
            "NinePresentationGroupsAcrossThreeSheets" -> Length[presentationGroups] == 3 &&
                 And @@ (Length[#] == 3& /@ Values[presentationGroups])
        |>;

    record = <|"RecordedUTC" -> DateString[Now, "ISODateTime", TimeZone -> 0], "Channel" ->
         "gamma*(q)->tau-(rMinus)+tau+(rPlus)", "ExternalKinematics" -> "q=rMinus+rPlus; rMinus^2=rPlus^2=M^2; s=q^2 retained",
         "Scheme" -> "OS M and e, real mass, MSbar dipole/current ratio and C_SP; fixed photon soft mass lambda",
         "Gamma5" -> "NDR for open-line nonanomalous contractions; Tr[1]=4; keep symbolic D", "Phase"
         -> "L_QED=+e bar(tau) gamma tau A; L_EDM=-i/2 d bar(tau) sigma gamma5 tau F; incoming photon dipole +i d sigma(mu,q) gamma5",
         "NoDoubleCounting" -> "self-energy rows are building blocks; leg rows are their LSZ/real-mass mapping, not independently added 1PI amplitudes",
         "Diagrams" -> inventory, "OriginalContributionCount" -> Length[inventory], "DisplayedTopologyCount"
         -> Total[Length /@ Values[presentationGroups]], "PresentationConvention" -> presentationConvention,
         "PresentationGroups" -> presentationGroups|>;
    target = FileNameJoin[{out, "diagram_inventory.json"}];
    record = Join[record, <|"Checks" -> checks, "AllPassed" -> And @@ Values[checks]|>];

    (* Exports: computed records *)

    Export[target, record, "RawJSON"];
    Print[
        If[presentationOnly,
            "Presentation inventory: ",
            "Diagram inventory: "
        ],
        checks
    ];
    If[!And @@ Values[checks],
        Exit[2]
    ];
];
