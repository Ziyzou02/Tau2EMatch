(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Export exact projector trace expressions for every generated q*m/q*p coefficient.
   These are unintegrated symbolic expressions, not numerical constants. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, amplitudes, forms, makeForm, records, sourcePaths},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    amplitudes = Get[FileNameJoin[{out, "unintegrated_amplitudes.wl"}]];

    (* Calculation *)

    makeForm[coefficient_, sector_] :=
        Module[{x, al = "projq", rr = "projp", a = "projc", b = "projd", basis, norm},
            x = FCI[DiracGammaExpand[ExpandScalarProduct[coefficient]]] /. Momentum[FourLoop`ThreeLoopEDMAmplitude`q,
                 D] -> LorentzIndex[al, D];
            If[sector == "Mass",
                x = Expand[DotSimplify[x, Expanding -> True] / FourLoop`ThreeLoopEDMAmplitude`m
                    ];
                basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[a, b];
                norm = 8 D (D - 1) (D - 2) (D - 3),
                x = x /. Momentum[FourLoop`ThreeLoopEDMAmplitude`p, D] -> LorentzIndex[rr,
                    D];
                basis = FourLoop`ThreeLoopEDMAmplitude`SigmaD[a, b] . GAD[rr] + GAD[rr] . FourLoop`ThreeLoopEDMAmplitude`SigmaD[
                    a, b];
                norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
            ];
(* Keep the outer trace inactive: expansion is linear but can grow dramatically.
   Activate it in a later, controlled scalarization step. *)
            -FourLoop`ThreeLoopEDMAmplitude`EpsD[al, FourLoop`ThreeLoopEDMAmplitude`mu, a,
                b] Inactive[DiracTrace][x . basis] / norm
        ];
    forms =
        Map[
            Function[amp,
                <|"ID" -> amp["ID"], "MassProjectorTrace" -> makeForm[amp["HardMass"], "Mass"
                    ], "MomentumProjectorTrace" -> makeForm[amp["HardMomentum"], "Momentum"]|>
            ],
            amplitudes
        ];

    (* Exports: computed records *)

    Put[forms, FileNameJoin[{out, "projector_traces.wl"}]];

    (* Calculation *)

    records =
        Map[
            Function[row,
                <|"ID" -> row["ID"], "MassHasNoExternalMomentum" -> FreeQ[row["MassProjectorTrace"
                    ], FourLoop`ThreeLoopEDMAmplitude`q | FourLoop`ThreeLoopEDMAmplitude`p | FourLoop`ThreeLoopEDMAmplitude`m
                    ], "MomentumHasNoExternalMomentum" -> FreeQ[row["MomentumProjectorTrace"], FourLoop`ThreeLoopEDMAmplitude`q
                     | FourLoop`ThreeLoopEDMAmplitude`p | FourLoop`ThreeLoopEDMAmplitude`m], "MassLeafCount" ->
                     LeafCount[row["MassProjectorTrace"]], "MomentumLeafCount" -> LeafCount[row["MomentumProjectorTrace"
                    ]]|>
            ],
            forms
        ];
    sourcePaths = FileNameJoin[{root, "script", "three_loop_tau_edm", #}]& /@ {"amplitudes.wl",
         "projector_forms.wl"};


    (* Exports: computed records *)

    Export[FileNameJoin[{out, "projector_traces.json"}], <|"DiagramCount" -> Length[forms],
         "ProjectorCount" -> 2 Length[forms], "Version" -> $Version, "FeynCalcVersion" -> FeynCalc`$FeynCalcVersion,
         "PersonalInitializationDisabled" -> MemberQ[$CommandLine, "-noinit"], "Status" -> "All exact projector trace expressions generated; remaining Dirac traces and loop integrals are unevaluated",
         "AllExternalMomentumRemovalPassed" -> And @@ Flatten[Lookup[records, {"MassHasNoExternalMomentum",
         "MomentumHasNoExternalMomentum"}]], "Diagrams"
        -> records|>, "RawJSON"];
    If[!And @@ Flatten[Lookup[records, {"MassHasNoExternalMomentum", "MomentumHasNoExternalMomentum"
        }]],
        Print["External-momentum normalization check failed."];
        Exit[1]
    ];
    Print["Exported ", 2 Length[forms], " explicit EDM projector traces for ", Length[forms
        ], " diagrams."];
];
