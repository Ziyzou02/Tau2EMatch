(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Complete the scalar integration from already generated IBP outputs.
   The two masters are derived in master_integrals.wl. Known EDM coefficients
   are intentionally absent: comparison belongs after this output is saved. *)

integrationRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

integrationOut = FileNameJoin[{integrationRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{integrationRoot, "script", "three_loop_tau_edm", "master_integrals.wl"}]];

Get[FileNameJoin[{integrationRoot, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]
    ];

Clear[integrationEps, integrationLog, integrationMaster, integrationResult];

(* Calculation *)

integrationMaster[a_List, depth_Integer] :=
    Switch[a,
        {0, 0, 0, 1, 1, 1},
            I FourLoop`ThreeLoopEDMMasters`MasterSeries["TadpoleProduct", integrationEps, depth,
                 integrationLog],
        {0, 1, 1, 1, 1, 0},
            -I FourLoop`ThreeLoopEDMMasters`MasterSeries["Basketball", integrationEps, depth,
                 integrationLog],
        _,
            Failure["UnknownMaster", <|"Indices" -> a|>]
    ];

(* Unit mass and stripped couplings are deliberate. Each projected coefficient
   is proportional to e^6 d_tau/M. Restoring (4 Pi)^(-6) and matching
   -2 m(Cm+2 Cp) gives a_mass=-Cm_unit/32 and a_momentum=-Cp_unit/16.
   Put/Get files can have different symbol contexts, so identify these few
   declared physical symbols by name rather than relying on a session path. *)

integrationUnit[expr_] :=
    expr /. s_Symbol /;
    MemberQ[{"M", "ee", "dtau"}, SymbolName[Unevaluated[s]]] :> 1;

integrationPartner[id_String] :=
    Switch[StringTake[id, 1],
            "A",
                "A",
            "B",
                "D",
            "C",
                "C",
            "D",
                "B"
        ] <> "-" <> StringReplace[StringDrop[id, 2], {"1" -> "3", "3" -> "1"}];

integrationUnitReduced[expr_] :=
    integrationUnit[expr] /. s_Symbol /;
    SymbolName[s] === "D" :> Global`d;

integrationExact[expr_, sector_String] :=
    Module[{x},
        x = integrationUnitReduced[expr] /. Global`d -> 4 - 2 integrationEps;
        x =
            x /.
                h_[b_, a__Integer] /;
                SymbolName[h] === "j" :>
                    Switch[{a},
                        {0, 0, 0, 1, 1, 1},
                            I FourLoop`ThreeLoopEDMMasters`TadpoleProductExact[1, integrationEps
                                ],
                        {0, 1, 1, 1, 1, 0},
                            -I FourLoop`ThreeLoopEDMMasters`BasketballExact[1, integrationEps
                                ],
                        _,
                            Failure["UnknownMaster", <||>]
                    ];
        If[sector === "mass",
                -x / 32,
                -x / 16
            ] Exp[3 EulerGamma integrationEps - 3 integrationEps integrationLog]
    ];

integrationEvaluate[expr_, sector_String] :=
    Module[{x, calls, masters, variables, polynomial, coefficients, depth, series},
        x = integrationUnit[expr] /. s_Symbol /;
        MemberQ[{"d", "D"}, SymbolName[Unevaluated[
            s]]] :> 4 - 2 integrationEps;
        calls = DeleteDuplicates[Cases[x, h_[b_, a__Integer] /;
        SymbolName[h] === "j", Infinity
            ]];
        masters = (List @@ #)[[2 ;; ]]& /@ calls;
        If[!SubsetQ[{{0, 0, 0, 1, 1, 1}, {0, 1, 1, 1, 1, 0}}, masters],
            Return[$Failed]
        ];
        variables = Table[Unique["masterVariable"], {Length[calls]}];
        polynomial = x /. Thread[calls -> variables];
        coefficients = Together[Coefficient[polynomial, #]]& /@ variables;
        If[Together[polynomial - coefficients . variables] =!= 0,
            Return[$Failed]
        ];
        depth =
            Max[
                0,
                Sequence @@
                    (
                        If[# === 0,
                                0,
                                Exponent[Denominator[#], integrationEps, Min] - Exponent[Numerator[
                                    #], integrationEps, Min]
                            ]& /@ coefficients
                    )
            ];
        x = Total[MapThread[#1 integrationMaster[#2, depth]&, {coefficients, masters}]];
        If[!FreeQ[x, _Failure],
            Return[$Failed]
        ];
        series =
            Series[
                If[sector === "mass",
                    -x / 32,
                    -x / 16
                ],
                {integrationEps, 0, 0}
            ];
        FullSimplify[series]
    ];

(* Reduction manifest selects exactly the current reduced inputs; stale extras
   are not promoted merely because their filenames match a glob. *)
integrationReductionManifestPath = FileNameJoin[{integrationOut, "ibp_litered_reduction.json"}];
integrationReductionManifest = Import[integrationReductionManifestPath, "RawJSON"];

If[!ListQ[integrationReductionManifest] || integrationReductionManifest === {} ||
    !AllTrue[integrationReductionManifest, Function[entry, With[{path = FileNameJoin[{integrationOut, Lookup[entry, "Output", ""]}]},
        FileNameTake[Lookup[entry, "Output", ""]] === Lookup[entry, "Output", ""] && FileExistsQ[path] ]]],
    Print["Reduced inputs are absent; run ibp_reduce_existing.wl first"]; Exit[7]];
integrationFiles = FileNameJoin[{integrationOut, #["Output"]}]& /@ integrationReductionManifest;

integrationEntries =
    Table[
        integrationBase = FileBaseName[file];
        integrationSector =
            If[StringContainsQ[integrationBase, "_momentum_"],
                "momentum",
                "mass"
            ];
        integrationID = First[StringSplit[integrationBase, "_"]];

        (* Imports: packages and retained inputs *)

        integrationResult = integrationEvaluate[Get[file], integrationSector];

        (* Calculation *)

        If[integrationResult === $Failed,
            Print["Master evaluation failed: ", file];
            Exit[2]
        ];
        <|"ID" -> integrationID, "Sector" -> integrationSector, "Expression" -> integrationResult,

             (* Imports: packages and retained inputs *)

             "ExactGammaExpression" -> integrationExact[Get[file], integrationSector], "Method" -> "DirectIBP",
             "SourceID" -> integrationID, "Weight" -> 1, "Input" -> FileNameTake[
            file]|>,
        {file, integrationFiles}
    ];

integrationDirect = integrationEntries;

integrationProofPath = FileNameJoin[{integrationOut, "charge_conjugation_checks.json"}];

(* Imports: packages and retained inputs *)

integrationProofPassed = FileExistsQ[integrationProofPath] && TrueQ[Import[integrationProofPath,
     "RawJSON"]["AllPassed"]];

(* Calculation *)

integrationIDs = Lookup[FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[]["Diagrams"], "ID"
    ];

integrationReversalChecks = {};

Do[
    integrationTarget = SelectFirst[integrationDirect, #["ID"] === id && #["Sector"] === sector&,
         Missing["Absent"]];
    integrationSource = SelectFirst[integrationDirect, #["ID"] === integrationPartner[id] &&
         #["Sector"] === sector&, Missing["Absent"]];
    If[AssociationQ[integrationTarget] && AssociationQ[integrationSource],

        (* Imports: packages and retained inputs *)

        integrationEqual = Together[integrationUnitReduced[Get[FileNameJoin[{integrationOut,
             integrationTarget["Input"]}]]] - integrationUnitReduced[Get[FileNameJoin[{integrationOut,
            integrationSource["Input"]}]]]] === 0;
        AppendTo[integrationReversalChecks, <|"ID" -> id, "Partner" -> integrationPartner[id
            ], "Sector" -> sector, "ExactDIdentity" -> integrationEqual|>];
        If[!integrationEqual,
            Print["Charge reversal disagrees after IBP: ", id, " ", sector];
            Exit[4]
        ]
    ];
    If[MissingQ[integrationTarget] && AssociationQ[integrationSource] && integrationProofPassed,

        AppendTo[integrationEntries, Join[integrationSource, <|"ID" -> id, "Method" -> "ChargeConjugationIntegralIdentity",
             "SourceID" -> integrationSource["ID"], "Proof" -> "Full regulated unexpanded amplitude with q-dependent loop change before Taylor; both induced total derivatives integrate to zero"|>]]
    ],
    {id, integrationIDs},
    {sector, {"mass", "momentum"}}
];

(* Exports: computed records *)

Put[integrationEntries, FileNameJoin[{integrationOut, "integrated_diagrams.wl"}]];

(* Calculation *)

integrationGroups = GroupBy[integrationEntries, {StringTake[#["ID"], 1], #["Sector"]}&];

integrationSums = Map[FullSimplify[Total[Lookup[#, "Expression"]]]&, integrationGroups];

(* Exports: computed records *)

Put[integrationSums, FileNameJoin[{integrationOut, "integrated_family_sums.wl"}]];

(* Calculation *)

integrationTotal = FullSimplify[Total[Lookup[integrationEntries, "Expression"]]];

(* Exports: computed records *)

Put[integrationTotal, FileNameJoin[{integrationOut, "integrated_total.wl"}]];

Export[FileNameJoin[{integrationOut, "integration_checks.json"}], <|"CompletedProjections"
    -> Length[integrationEntries], "LabelledDiagrams" -> Length[DeleteDuplicates[Lookup[integrationEntries,
     "ID"]]], "All24DiagramsComplete" -> Length[integrationEntries] === 48, "DirectProjections"
     -> Length[integrationDirect], "MappedProjections" -> Length[integrationEntries] - Length[integrationDirect
    ], "ChargeConjugationProofPassed" -> integrationProofPassed, "ExactReversalAfterIBP" -> And
     @@ Lookup[integrationReversalChecks, "ExactDIdentity"], "ReversalCrossChecks" -> integrationReversalChecks,
     "FamilySums" -> Association[KeyValueMap[ToString[#1, InputForm] -> ToString[#2, InputForm]&,
     integrationSums]], "Total" -> ToString[integrationTotal, InputForm], "TotalPoleFree" -> And
     @@ Table[FullSimplify[SeriesCoefficient[integrationTotal, n]] === 0, {n, -6, -1}], "TotalScaleIndependent"
     -> FreeQ[Normal[integrationTotal], integrationLog], "Measure" -> "mu_R^(6 eps) prod d^D k/(2 Pi)^D; Wick phases i^3 (-1)^sum(indices)",
     "ScaleConvention" -> "L=log(M^2/Q^2); common MSbar factor removed before Laurent series; poles must cancel"|>, "RawJSON"];

Print["Integrated projections: ", Length[integrationEntries]];

Print["Family sums: ", integrationSums];

Print["Total: ", integrationTotal];
