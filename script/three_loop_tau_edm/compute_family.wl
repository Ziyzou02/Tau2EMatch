(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Production scalarization of independent labelled diagrams. Set the environment
   variable FOURLOOP_FAMILY to A/B/C/D to split independent Windows kernels.
   The default uses the proved 12 representatives and the collective light
   contraction. Scalar projections are computed by the selected algorithm. *)

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

productionRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

productionOut = FileNameJoin[{productionRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{productionRoot, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

Get[FileNameJoin[{productionRoot, "script", "three_loop_tau_edm", "optimized_projection.wl"
    }]];

Get[FileNameJoin[{productionRoot, "script", "three_loop_tau_edm", "fast_light_projection.wl"
    }]];

(* Calculation *)


productionUseFast = Environment["FOURLOOP_PROJECTION"] =!= "reference";


productionInputPath = FileNameJoin[{productionOut, "unintegrated_amplitudes.wl"}];


(* Imports: packages and retained inputs *)

productionAmplitudes = Get[productionInputPath];

(* Calculation *)

productionRequestedFamily = Environment["FOURLOOP_FAMILY"];

productionFamilies =
    If[MemberQ[{"A", "B", "C", "D"}, productionRequestedFamily],
        {productionRequestedFamily},
        {"A", "B", "C", "D"}
    ];

productionAmplitudes = Select[productionAmplitudes, MemberQ[productionFamilies, StringTake[
    #["ID"], 1]]&];

productionProofPath = FileNameJoin[{productionOut, "charge_conjugation_checks.json"}];

productionIndependent = Length[productionFamilies] === 4 && FileExistsQ[productionProofPath

    (* Imports: packages and retained inputs *)

    ] && TrueQ[Import[productionProofPath, "RawJSON"]["AllPassed"]] ;

productionPartner[id_String] :=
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

If[productionIndependent,

    (* Calculation *)

    productionAmplitudes = Select[productionAmplitudes, OrderedQ[{#["ID"], productionPartner[
        #["ID"]]}]&]
];

productionTag =
    If[productionIndependent,
        "representatives",
        StringJoin[productionFamilies]
    ];

productionRecord = FileNameJoin[{productionOut, "scalarization_" <> productionTag <> ".json"
    }];

productionEntries = {};

productionWrite[] :=

    (* Exports: computed records *)

    Export[productionRecord, <|"WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion,
         "Family" -> productionTag, "RequestedProjections" -> 2 Length[productionAmplitudes], "CompletedProjections"
         -> Length[productionEntries], "Results" -> productionEntries|>, "RawJSON"];

productionScalarQ[x_] :=
    !MemberQ[{Null, $Failed, $Aborted}, x] && FreeQ[x, _FeynCalc`DiracTrace | _FeynCalc`DiracGamma
         | _FeynCalc`LorentzIndex | _FourLoop`ThreeLoopEDMAmplitude`EpsD] && FreeQ[x, FourLoop`ThreeLoopEDMAmplitude`p
         | FourLoop`ThreeLoopEDMAmplitude`q | FourLoop`ThreeLoopEDMAmplitude`m];

Do[

    (* Calculation *)

    productionID = amp["ID"];
    productionKey = productionID <> "_" <> ToLowerCase[sector];
    productionTarget = FileNameJoin[{productionOut, productionKey <> ".wl"}];
    productionOldScalar = Missing["NoPreviousCalculation"];
    Print["Computing ", productionKey];
    productionSeconds = AbsoluteTiming[

            (* Calculation *)

            productionResult =
                If[productionUseFast,
                    FourLoop`FastLightProjection`FastLightProjectEDM[
                        amp[
                            If[sector === "Mass",
                                "HardMass",
                                "HardMomentum"
                            ]
                        ],
                        sector
                    ],
                    FourLoop`OptimizedProjection`OptimizedProjectEDM[
                        amp[
                            If[sector === "Mass",
                                "HardMass",
                                "HardMomentum"
                            ]
                        ],
                        sector
                    ]
                ]
        ][[1]];
    If[!productionScalarQ[productionResult],
        Print["Scalarization failed: ", productionKey];
        Exit[2]
    ];
    productionOldEquality =
        If[productionScalarQ[productionOldScalar] && !MissingQ[productionOldScalar],
            Together[ExpandScalarProduct[productionResult - productionOldScalar]] === 0,
            Null
        ];
    If[productionOldEquality === False,
        Print["Previous algorithm disagreement: ", productionKey];
        Exit[3]
    ];

    (* Exports: computed records *)

    Put[productionResult, productionTarget];

    (* Calculation *)

    productionEntry =
        <|
            "Key" -> productionKey,
            "ID" -> productionID,
            "Sector" -> sector,
            "Seconds" -> productionSeconds,
            "LeafCount" -> LeafCount[productionResult],
            "ScalarCheckPassed" -> True,
            "ExactPreviousAlgorithmEquality" -> productionOldEquality|>;
    productionEntries = Append[Select[productionEntries, #["Key"] =!= productionKey&], productionEntry
        ];
    productionWrite[];
    Print["Completed ", productionKey, " in ", productionSeconds, " seconds"],
    {amp, productionAmplitudes},
    {sector, {"Mass", "Momentum"}}
];

Print["Finished families ", productionTag];
