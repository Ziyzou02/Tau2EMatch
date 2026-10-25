(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Complete the mixed bar/D Lorentz contractions of the actual soft tensor.
   The fast three-loop helper can leave split-dimensional dummy chains; a
   full FeynCalc Contract is required and separately audited here. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

Module[{root, out, id, sector, region, key, path, raw, x, rr, result, checks, data, json
    },
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    id = Environment["DIPOLE13_ID"];
    If[!StringQ[id] || id === "",
        id = "B-213"
    ];
    sector = Environment["DIPOLE13_SECTOR"];
    If[!MemberQ[{"Mass", "Momentum"}, sector],
        sector = "Mass"
    ];
    region = Environment["DIPOLE13_SOFT"];
    If[!MemberQ[{"k2", "k3"}, region],
        region = "k2"
    ];
    key = "dipole13_soft_" <> id <> "_" <> ToLowerCase[sector] <> "_" <> region;
    path = FileNameJoin[{out, key <> ".wl"}];

    (* Imports: packages and retained inputs *)

    raw = Get[path];

    (* Calculation *)

    x = raw["RawPhysicalProjectedSoftResidue"];
    
    Print["Complete soft contraction input leaves ", LeafCount[x]];
    rr = Together[x];
    result = Together[ExpandScalarProduct[Contract[Expand[Numerator[rr]], FCI -> True, Factoring
         -> False] / Denominator[rr]]];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualBarOnlySourceAudit"
         -> TrueQ[raw["Checks"]["SourceGammaIndicesBarred"]], "SoftEtaExpansionOutsideHeavyTraces"
        -> TrueQ[raw["Checks"]["SoftExpansionOutsideHeavyTraces"]], "AllMixedDimensionDummyIndicesContracted"
         -> FreeQ[result, _LorentzIndex], "NoUncomputedTracesOrGammas" -> FreeQ[result, _DiracTrace
         | _DiracGamma], "NoFormalEpsilonLeft" -> FreeQ[result, _FourLoop`ThreeLoopEDMAmplitude`EpsD
        ]|>;
    data = <|"Scope" -> "Actual BARONLY ordinary-soft representative scalar after complete mixed-dimensional Lorentz contraction",
         "ID" -> id, "Sector" -> sector, "Region" -> region, "PhysicalProjectedSoftResidue" -> result,
         "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "AngularAverageComputed" -> False,
         "TauSoftResidueIntegrated" -> False, "FullOrdinarySoftFiniteConversionComputed" -> False,
          "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, key <> "_scalar.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{kk, vv},
                    kk ->
                        If[MemberQ[{"Checks" }, kk] || StringQ[vv] || BooleanQ[
                            vv] || IntegerQ[vv],
                            vv,
                            ToString[vv, InputForm]
                        ]
                ],
                KeyDrop[data, "PhysicalProjectedSoftResidue"]
            ];

    Export[FileNameJoin[{out, key <> "_scalar_checks.json"}], json, "RawJSON"];
    Print["Complete soft contraction output leaves ", LeafCount[result], "; checks ", checks
        ];
    If[!data["AllPassed"],
        Exit[2]
    ];
];
