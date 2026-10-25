(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Combine the regulated scalar kernels with their actual EDM matching weights.
   All coefficients are current audited inputs; no historical finite source coefficient occurs. *)

ClearAll["Global`*"];

(* Calculation *)

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "finite13"}];


sourcePath = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "vacuum_13_family.wl"}];

auditPath = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "vacuum_13_checks.json"}];

(* Imports: packages and retained inputs *)

data = Get[sourcePath];
audit = Import[auditPath, "RawJSON"];

If[!TrueQ[data["AllPassed"]] || !TrueQ[audit["AllPassed"]] ,
    Print["Vacuum source calculation checks failed."];
    Exit[2]
];

(* Calculation *)

z = Array[zz, 6];

unit[expr_] :=
    expr /. s_Symbol /;
    MemberQ[{"M", "eOS", "cSP"}, SymbolName[s]] :> 1;

records = data["InternalRecords"];

convert[entry_] :=
    Module[{raw},
        raw = unit[entry["FourLoopIntegralSum"]] / (-2);
        raw /. FourLoop`FourLoopSPVacuum`Integral[ind_List] :> (-1) ^ Total[Take[ind, 6]] Times
             @@ MapThread[Power, {z, -Take[ind, 6]}]
    ];

expr =
    Total[
        Table[
            If[entry["Sector"] === "mass",
                    -1/32,
                    -1/16
                ] entry["IntegralMultiplicity"] convert[entry],
            {entry, records}
        ]
    ];

(* An independent marker sum verifies that the final expression actually contains
   the two different matching weights. A previous exploratory omission is recorded separately. *)

marked =
    Total[
        Table[
            If[entry["Sector"] === "mass",
                    cm,
                    cp
                ] convert[entry],
            {entry, records}
        ]
    ];

independent = marked /. {cm -> -1/16, cp -> -1/8};

exact = Together[expr];
native = Cancel[exact /. D -> 4];

(* Imports: packages and retained inputs *)

oldEntries = Get[FileNameJoin[{root, "numer_out", "three_loop_tau_edm", "integrated_diagrams.wl"
    }]];

(* Calculation *)

internalOld = Select[oldEntries, !StringStartsQ[#["ID"], "A-"]&];
externalOld = Select[oldEntries,
     StringStartsQ[#["ID"], "A-"]&];

oldTotal = FullSimplify[Total[Normal /@ Lookup[oldEntries, "Expression"]]];

oldInternal = FullSimplify[Total[Normal /@ Lookup[internalOld, "Expression"]]];

oldExternal = FullSimplify[Total[Normal /@ Lookup[externalOld, "Expression"]]];

checks = <| "Actual18InternalRepresentativeRecords"
     -> Length[records] === 18, "EveryIntegralMultiplicityTwo" -> And @@ (# == 2& /@ Lookup[records,
     "IntegralMultiplicity"]), "MatchingWeightActuallyApplied" -> Together[exact - independent]
     === 0, "Original36PhysicalInternalMassMomentumEntries" -> Length[internalOld] === 36, "OriginalConstantWeightInternalPlusExternalEqualsFullLocalTransfer"
     -> FullSimplify[oldInternal + oldExternal - oldTotal] === 0, "NoChargeMassOrSourceParametersInUnitKernel"
     -> FreeQ[exact, FourLoop`FourLoopSPWeighted`eOS | FourLoop`FourLoopSPWeighted`cSP | FourLoop`ThreeLoopEDMAmplitude`M
    ], "ExactDStillPresent" -> !FreeQ[exact, D]|>;

result = <|"ExactD" -> exact, "NativeD4" -> native, "Variables" -> z, "ConstantWeightIntegratedLocalInternalCoefficient"
     -> oldInternal, "ConstantWeightIntegratedLocalExternalCoefficient" -> oldExternal, "ConstantWeightIntegratedLocalCompleteCoefficient"
     -> oldTotal, "Scope" -> "Current exact-D weighted 1+3 scalar kernel; the constant-weight comparison uses current independently integrated local-dipole reductions, not an Archive source constant",
     "PhaseAndNormalization" -> "BareFour=2i eOS M CSP times oldlocalunitkernel. At unit parameters dividing by -2 removes original i. Three-loop Wick factor i^3 and propagator signs then give (-1)^sum(n); matching weights are -mass/32,-momentum/16; physical multiplicity2.",
     "Checks" -> checks, "AllPassed" -> And @@ Values[checks]|>;

(* Exports: computed records *)

Put[result, FileNameJoin[{out, "combined_scalar.wl"}]];

Export[FileNameJoin[{out, "combined_scalar_checks.json"}], KeyDrop[result, {"ExactD", "NativeD4",
     "Variables", "ConstantWeightIntegratedLocalInternalCoefficient", "ConstantWeightIntegratedLocalExternalCoefficient",
     "ConstantWeightIntegratedLocalCompleteCoefficient"}], "RawJSON"];

Print["Native denominator ", Factor[Denominator[native]]];
Print["Constant-weight internal coefficient ",
     oldInternal];
     Print["Combined scalar checks ", Count[Values[checks], True], "/", Length[checks
    ]];
    If[!result["AllPassed"],
    Exit[3]
];
