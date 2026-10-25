(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Final completeness and finiteness audit. Direct IBP inputs and integral
   identities proved by closed-line charge conjugation are recorded separately.
   No literature coefficient enters this file. A mapped raw scalar projection
   is neither required nor claimed to exist. *)

(* Calculation *)

validationRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

validationOut = FileNameJoin[{validationRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{validationRoot, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]];

(* Calculation *)

validationIDs = Lookup[FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[]["Diagrams"], "ID"
    ];

(* Imports: packages and retained inputs *)

validationEntries = Get[FileNameJoin[{validationOut, "integrated_diagrams.wl"}]];

validationTotal = Get[FileNameJoin[{validationOut, "integrated_total.wl"}]];

validationVacuum = Import[FileNameJoin[{validationOut, "vacuum_family.json"}], "RawJSON"];

validationIBP = Import[FileNameJoin[{validationOut, "ibp_litered_reduction.json"}], "RawJSON"
    ];

validationIntegration = Import[FileNameJoin[{validationOut, "integration_checks.json"}], "RawJSON"
    ];

validationWard = Import[FileNameJoin[{validationOut, "ward_checks.json"}], "RawJSON"];

validationMaster = Import[FileNameJoin[{validationOut, "master_integrals_checks.json"}], "RawJSON"
    ];

validationProof = Import[FileNameJoin[{validationOut, "charge_conjugation_checks.json"}], "RawJSON"
    ];

(* Calculation *)

validationMasterRequiredChecks = {"GammaDerivationMatches", "TadpoleDerivationMatches", "PublishedPole3Matches", "PublishedPole2Matches", "PublishedPole1Matches", "PublishedBareFiniteMatches"};


validationPath[name_String] := FileNameJoin[{validationOut, name}];

validationKey[entry_Association] :=
    entry["ID"] <> ":" <> entry["Sector"];

validationExpectedPartner[id_String] :=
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

validationProofRecords = Lookup[validationProof, "Records", {}];

validationPartner = Association[(#["ID"] -> #["MappedID"])& /@ validationProofRecords];

validationProofCoverage = Length[validationProofRecords] === 24 && Sort[Lookup[validationProofRecords,
     "ID"]] === Sort[validationIDs] && Sort[Lookup[validationProofRecords, "MappedID"]] === Sort[
    validationIDs] && AllTrue[validationProofRecords, TrueQ[#["AllPassed"]] && #["MappedID"] ===
     validationExpectedPartner[#["ID"]]&];

validationProofPassed = TrueQ[validationProof["AllPassed"]] && validationProofCoverage && TrueQ[
    validationProof["InvolutionPassed"]] && TrueQ[validationProof["Coverage24Passed"]] ;

validationDirect = Select[validationEntries, Lookup[#, "Method", ""] === "DirectIBP"&];

validationMapped = Select[validationEntries, Lookup[#, "Method", ""] === "ChargeConjugationIntegralIdentity"&
    ];

validationDirectByKey = GroupBy[validationDirect, validationKey];

validationVacuumByInput = GroupBy[validationVacuum["Results"], #["Input"]&];

validationIBPByInput = GroupBy[validationIBP, #["Input"]&];

validationCoverage = And @@ Table[Sort[Lookup[Select[validationEntries, #["Sector"] === sector&
    ], "ID"]] === Sort[validationIDs], {sector, {"mass", "momentum"}}];

(* Audit only files actually used in a DirectIBP record. Extra successfully
   computed scalar files may exist without being used as representatives. *)

validationDirectAudits =
    Map[
        Function[entry,
            Module[{input, expected, scalarName, vacuumName, vacuumRecords, ibpRecords, reduced,
                 calls, masters, checks, scalarRecord},
                input = entry["Input"];
                expected = entry["ID"] <> "_" <> entry["Sector"] <> "_vacuum_reduced.wl";
                scalarName = StringReplace[input, "_vacuum_reduced.wl" -> ".wl"];
                vacuumName = StringReplace[input, "_vacuum_reduced.wl" -> "_vacuum.wl"];
                vacuumRecords = Lookup[validationVacuumByInput, scalarName, {}];
                ibpRecords = Lookup[validationIBPByInput, vacuumName, {}];
                reduced =
                    If[FileExistsQ[validationPath[input]],

                        (* Imports: packages and retained inputs *)

                        Get[validationPath[input]],
                        $Failed
                    ];
                calls = DeleteDuplicates[Cases[reduced, (head_[basis_, indices__Integer] /;
                     SymbolName[Unevaluated[head]] === "j"), Infinity]];
                masters = (List @@ #)[[2 ;; ]]& /@ calls;

                checks = <| "CorrectRepresentativeFile" -> input === expected && Lookup[entry,
                     "SourceID", ""] === entry["ID"], "ScalarAndVacuumFilesExist" ->
                     FileExistsQ[validationPath[scalarName]] && FileExistsQ[validationPath[vacuumName]], "OneVacuumAuditRecord"
                     -> Length[vacuumRecords] === 1, "OneIBPAuditRecord" -> Length[ibpRecords] === 1, "VacuumExactReconstruction"
                     -> (Length[vacuumRecords] === 1 && TrueQ[vacuumRecords[[1]]["ExactReconstructionPassed"]]),
                     "MassHomogeneity" -> (Length[vacuumRecords] === 1 && TrueQ[vacuumRecords[[1]]["HomogeneousMassDimension"
                    ]]), "IBPOnlyKnownMasters"
                     -> (Length[ibpRecords] === 1 && TrueQ[ibpRecords[[1]]["OnlyKnownMasters"]]), "IBPUnitMassApplied"
                     -> (Length[ibpRecords] === 1 && TrueQ[ibpRecords[[1]]["UnitMassApplied"]]), "IBPMassDimensionPassed"
                     -> (Length[ibpRecords] === 1 && TrueQ[ibpRecords[[1]]["MassDimensionPassed"]]), "ActualReducedMastersKnown" -> reduced =!=
                     $Failed && AllTrue[masters, MemberQ[{{0, 0, 0, 1, 1, 1}, {0, 1, 1, 1, 1, 0}}, #]&] && FreeQ[
                    reduced, (head_[args___] /;
                    SymbolName[Unevaluated[head]] === "Integral")]|>;
                <|"ID" -> entry["ID"], "Sector" -> entry["Sector"], "Checks" -> checks, "AllPassed"
                     -> And @@ Values[checks]|>
            ]
        ],
        validationDirect
    ];

validationMappedAudits =
    Map[
        Function[entry,
            Module[{partner, sourceRecords, source, checks},
                partner = Lookup[validationPartner, entry["ID"], Missing["UnknownPartner"]]
                    ;
                sourceRecords = Lookup[validationDirectByKey, Lookup[entry, "SourceID", ""]
                     <> ":" <> entry["Sector"], {}];
                source =
                    If[Length[sourceRecords] === 1,
                        First[sourceRecords],
                        <||>
                    ];
                checks = <|"ProofPassed" -> validationProofPassed, "LegalPartner" -> Lookup[
                    entry, "SourceID", ""] === partner && partner === validationExpectedPartner[entry["ID"]], "ExactlyOneDirectSource"
                     -> Length[sourceRecords] === 1, "RepresentativeFileIsRealDirectInput" -> (Length[sourceRecords
                    ] === 1 && entry["Input"] === source["Input"] ), "SourceAnalyticExpressionEqual" -> (Length[sourceRecords
                    ] === 1 && (entry["Expression"] === source["Expression"] || FullSimplify[Normal[entry["Expression"
                    ] - source["Expression"]]] === 0))|>;
                <|"ID" -> entry["ID"], "Sector" -> entry["Sector"], "SourceID" -> Lookup[entry,
                     "SourceID", ""], "Checks" -> checks, "AllPassed" -> And @@ Values[checks]|>
            ]
        ],
        validationMapped
    ];

(* Independently compare all already-direct partner pairs BEFORE epsilon
   expansion, using exact rational D-dimensional two-master coefficients. *)

Clear[validationD, validationM, validationEE, validationDT, validationJ];

validationCanonicalReduced[expr_] :=
    Module[{z = expr},
        z = z /. (head_[basis_, indices__Integer] /;
        SymbolName[Unevaluated[head]] === "j")
             :> validationJ[{indices}];
        z =
            z /.
                (s_Symbol /;
                MemberQ[{"d", "D", "M", "ee", "dtau"}, SymbolName[Unevaluated[
                    s]]]) :>
                    Switch[SymbolName[Unevaluated[s]],
                        "d" | "D",
                            validationD,
                        "M",
                            validationM,
                        "ee",
                            validationEE,
                        "dtau",
                            validationDT
                    ];
        Together[z]
    ];

validationReversalAudits =
    Flatten[
        Map[
            Function[entry,
                Module[{partner, other, key, eq},
                    partner = Lookup[validationPartner, entry["ID"], ""];
                    key = partner <> ":" <> entry["Sector"];
                    other = Lookup[validationDirectByKey, key, {}];
                    If[Length[other] =!= 1 || !OrderedQ[{entry["ID"], partner}],
                        {},
                        eq = Together[validationCanonicalReduced[Get[validationPath[entry["Input"

                            (* Imports: packages and retained inputs *)

                            ]]]] - validationCanonicalReduced[Get[validationPath[First[other]["Input"]]]]] === 0;
                        {<|"ID" -> entry["ID"], "Partner" -> partner, "Sector" -> entry["Sector"
                            ], "ExactRationalDMasterEquality" -> eq|>}
                    ]
                ]
            ],
            validationDirect
        ],
        1
    ];

validationEpsCases = Cases[validationTotal, s_SeriesData :> s[[1]], {0, Infinity}];

validationEps =
    If[validationEpsCases === {},
        integrationEps,
        First[validationEpsCases]
    ];

validationFinite = FullSimplify[Normal[validationTotal]];

validationInternal = Association @ Table[sector -> FullSimplify[Total[Lookup[Select[validationEntries,
     StringTake[#["ID"], 1] =!= "A" && #["Sector"] === sector&], "Expression"]]], {sector, {"mass",
     "momentum"}}];

validationRegulatorFree[expr_] :=
    FreeQ[Normal[expr], validationEps] && FreeQ[Normal[expr], s_Symbol /;
    MemberQ[{"integrationEps",
         "eps", "epsilon", "d", "D"}, SymbolName[Unevaluated[s]]]];

validationScaleFree[expr_] :=
    FreeQ[Normal[expr], s_Symbol /;
    MemberQ[{"integrationLog", "M", "m", "muR", "dtau", "ee"
        }, SymbolName[Unevaluated[s]]]];

validationChecks = <| "All24IDsExactlyOncePerSector" -> validationCoverage, "Exactly48IntegratedProjections"
     -> Length[validationEntries] === 48, "KnownMethodsOnly" -> Length[validationDirect] + Length[
    validationMapped] === Length[validationEntries], "EveryLabelledWeightIsOne" -> AllTrue[validationEntries,
     Lookup[#, "Weight", Missing[]] === 1&], "RecordInputsAreFileNames" -> AllTrue[validationEntries, StringQ[#["Input"]] && FileNameTake[
    #["Input"]] === #["Input"]&], "AllDirectScalarVacuumIBPAudits" -> Length[validationDirect]
    > 0 && AllTrue[validationDirectAudits, TrueQ[#["AllPassed"]]&], "ChargeConjugationProofPassed"
     -> validationProofPassed, "AllMappedIntegralIdentitiesAudited" -> AllTrue[validationMappedAudits,
     TrueQ[#["AllPassed"]]&], "IndependentExactReversalAfterIBP" -> Length[validationReversalAudits
    ] > 0 && AllTrue[validationReversalAudits, TrueQ[#["ExactRationalDMasterEquality"]]&], "IntegrationProofFlagMatches"
     -> TrueQ[validationIntegration["ChargeConjugationProofPassed"]], "IntegrationExactReversalFlagMatches"
     -> TrueQ[validationIntegration["ExactReversalAfterIBP"]], "IntegrationDirectAndMappedCountsMatch"
     -> validationIntegration["DirectProjections"] === Length[validationDirect] && validationIntegration[

    (* Imports: packages and retained inputs *)

    "MappedProjections"] === Length[validationMapped], "IndependentIBPIdentities" -> TrueQ[Import[
    FileNameJoin[{validationOut, "ibp_identity_checks.json"}], "RawJSON"]["AllPassed"]], "IndependentMasterEvaluation"
     -> AllTrue[Lookup[validationMaster["Checks"], validationMasterRequiredChecks, False], TrueQ], "CompleteSumLongitudinalWard"
     -> TrueQ[validationWard["AllPassed"]], "TotalRegulatorFree" -> validationRegulatorFree[validationFinite
    ], "TotalScaleFree" -> validationScaleFree[validationFinite], "InternalSectorsRegulatorFree"
     -> And @@ (validationRegulatorFree /@ Values[validationInternal]), "InternalSectorsScaleFree"
     -> And @@ (validationScaleFree /@ Values[validationInternal]), "TotalReal" -> FullSimplify[

    (* Calculation *)

    Im[validationFinite]] === 0, "SectorSumEqualsTotal" -> FullSimplify[Normal[Total[Lookup[validationEntries,
     "Expression"]] - validationTotal]] === 0|>;

Print["Final validation: ", validationChecks];

validationAuditSummary = <|"Checks" -> validationChecks, "DirectProjections" -> Length[validationDirect
    ], "MappedProjections" -> Length[validationMapped], "DirectInputAudits" -> validationDirectAudits,
     "MappedIntegralAudits" -> validationMappedAudits, "DirectReversalAudits" -> validationReversalAudits
    |>;

If[!AllTrue[Values[validationChecks], TrueQ],

    (* Exports: computed records *)

    Export[FileNameJoin[{validationOut, "reproduction_checks.json"}], Join[<|"Status" -> "Incomplete or validation failed"
        |>, validationAuditSummary], "RawJSON"];
    Exit[5]
];

validationConstant = FullSimplify[validationFinite /. Zeta[3] -> 0];

validationZeta = FullSimplify[Coefficient[validationFinite, Zeta[3]]];

If[!MatchQ[validationConstant, _Rational | _Integer] || !MatchQ[validationZeta, _Rational |
     _Integer] || FullSimplify[validationFinite - validationConstant - validationZeta Zeta[3]]
    =!= 0,
    Exit[6]
];

validationParts = {Numerator[validationConstant], Denominator[validationConstant], Numerator[
    validationZeta], Denominator[validationZeta]};

(* Exports: computed records *)

Export[FileNameJoin[{validationOut, "finite_coefficient_input.tsv"}], {validationParts}, "TSV"
    ];

Put[<|"a" -> validationFinite, "InternalMass" -> validationInternal["mass"], "InternalMomentum"
     -> validationInternal["momentum"]|>, FileNameJoin[{validationOut, "analytic_result.wl"}]];

(* Calculation *)

validationSources = FileNames["*.wl", FileNameJoin[{validationRoot, "script", "three_loop_tau_edm"
    }]];

(* Exports: computed records *)

Export[FileNameJoin[{validationOut, "reproduction_checks.json"}], Join[<|"Status" -> "All 24 leading three-loop diagram integrals accounted for analytically by direct IBP and proved charge-conjugation integral identities",
     "AnalyticCoefficient" -> ToString[validationFinite, InputForm], "InternalMass" -> ToString[
    validationInternal["mass"], InputForm], "InternalMomentum" -> ToString[validationInternal["momentum"
    ], InputForm], "Normalization" -> "d_e = a (m_e/m_tau) (alpha/pi)^3 d_tau, leading m_e/m_tau, static electron vertex",
     "MappedDiagramCaveat" -> "Mapped records use a real direct representative's reduced input; no missing raw scalar projection is fabricated or claimed computed",
     "FiniteRationalParts" -> validationParts, "WolframVersion" -> $Version, "LiteratureAnswerUsedAsInput"
     -> False|>, validationAuditSummary], "RawJSON"];

Print["Computed finite coefficient: ", validationFinite];
