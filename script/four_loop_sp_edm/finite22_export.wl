(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Export exact finite-4D kernels and the scalar triangle parameter weights.
   No numerical quadrature or historical finite coefficient enters this stage. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

(* Acceptance requires strict Boolean checks and exact roundtrips of every kernel. *)
expAllChecksTrue[checks_Association] := And @@ (TrueQ /@ Values[checks]);
expWriteText[path_, content_] := Module[{written},
    If[!StringQ[content], Return[False]];
    written = Check[Export[path, content, "String"], $Failed];
    StringQ[written] && FileType[path] === File && TrueQ[Check[
        StringReplace[ReadString[path], "\r\n" -> "\n"] === StringReplace[content, "\r\n" -> "\n"], False]]
];
expWriteJSON[path_, data_] := Module[{written},
    written = Check[Export[path, data, "RawJSON"], $Failed];
    StringQ[written] && FileType[path] === File && TrueQ[Check[Import[path, "RawJSON"] === data, False]]
];
expWriteWL[path_, data_] := Module[{written},
    written = Check[Put[data, path], $Failed];
    written =!= $Failed && FileType[path] === File && TrueQ[Check[Get[path] === data, False]]
];

expRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

expOut = FileNameJoin[{expRoot, "numer_out", "four_loop_sp_edm", "finite22"}];

If[!DirectoryQ[expOut],
    CreateDirectory[expOut, CreateIntermediateDirectories -> True]
];

expBase = DirectoryName[expOut];

(* Imports: packages and retained inputs *)

expTri = Get[FileNameJoin[{expBase, "two_photon_triangles.wl"}]];

expTab = Get[FileNameJoin[{expBase, "sewn_22_finite4_kernel.wl"}]]["CoefficientTable"];

(* Calculation *)

expPairRules = {Pair[LorentzIndex[a, D], LorentzIndex[b, D]] -> gg, Pair[LorentzIndex[a, D],
     Momentum[ka, D]] -> a1, Pair[LorentzIndex[a, D], Momentum[kb, D]] -> a2, Pair[LorentzIndex[
    b, D], Momentum[ka, D]] -> b1, Pair[LorentzIndex[b, D], Momentum[kb, D]] -> b2};

expRA = Expand[expTri["ScalarParameterResidual"][[1]] /. expPairRules];

expRB = Expand[expTri["ScalarParameterResidual"][[2]] /. expPairRules];

expWeights = {Coefficient[Coefficient[expRA, a2], b1], Coefficient[Coefficient[expRB, a2],
    b1], -Coefficient[Coefficient[expRA, a1], b2], -Coefficient[Coefficient[expRB, a1], b2]};

expWeights = FullSimplify[expWeights];

(* F1=4M int(w1A/DeltaA+w1B/DeltaB); F2=4M/kab int(w2A/DeltaA+w2B/DeltaB).
   The parameter exchange y<->z? Use the explicit two orderings unchanged. *)

expSym = <|"PseudoscalarPort1ToPort2" -> Together[(expTab["FP[1]*SS[1]"] /. {x -> y, y -> x
    }) - expTab["FP[2]*SS[2]"]] === 0, "Scalar1Port1ToPort2" -> Together[(expTab["F1[1]*PS[1]"]
     /. {x -> y, y -> x}) - expTab["F1[2]*PS[2]"]] === 0, "Scalar2Port1ToPort2" -> Together[(expTab[
    "F2[1]*PS[1]"] /. {x -> y, y -> x}) - expTab["F2[2]*PS[2]"]] === 0|>;

expCyclic =
    Association @
        Table[
            typ ->
                Together[
                        (
                                expTab[
                                        typ <> "[1]*" <>
                                            If[typ === "FP",
                                                "SS",
                                                "PS"
                                            ] <> "[1]"
                                    ] /. {x -> x + y + 2 z, y -> y, z -> -y - z}
                            ) -
                            expTab[
                                typ <> "[3]*" <>
                                    If[typ === "FP",
                                        "SS",
                                        "PS"
                                    ] <> "[3]"
                            ]
                    ] === 0,
            {typ, {"FP", "F1", "F2"}}
        ];

expTerms[pol_, vars_] :=
    ({First[#], ToString[Last[#], InputForm]}& /@ CoefficientRules[Expand[pol], vars]);

expData = <|"KernelKeys" -> Keys[expTab], "KernelRationalTerms" -> Association @ KeyValueMap[
    (#1 -> <|"Numerator" -> expTerms[Numerator[Together[#2]], {x, y, z}], "Denominator" -> expTerms[
    Denominator[Together[#2]], {x, y, z}]|>)&, expTab], "ScalarTriangleWeights" -> (expTerms[#,
     {y, z}]& /@ expWeights), "ScalarTriangleWeightsInputForm" -> (ToString[#, InputForm]& /@ expWeights
    ), "Symmetries" -> expSym, "CyclicKernelEqualities" -> expCyclic, "Normalization" -> "F22=(1/128) integral d4k1/pi2 d4k2/pi2 A_E; A=(Cm+2Cp)/I from compact kernel. Both heavy subloop i/(16pi2) factors already stripped."|>;

(* Exports: computed records *)

expWrittenChecks = <||>;
expWrittenChecks["JSONKernelWrittenAndReadBackExactly"] =
    expWriteJSON[FileNameJoin[{expOut, "kernel.json"}], expData];

expWrittenChecks["WolframKernelWrittenAndReadBackExactly"] =
    expWriteWL[FileNameJoin[{expOut, "kernel.wl"}],
        <|"Table" -> expTab, "Weights" -> expWeights, "Checks" -> Join[expSym, expCyclic]|>];

(* Calculation *)

expPort3 = Values @ KeyTake[expTab, {"FP[3]*SS[3]", "F1[3]*PS[3]", "F2[3]*PS[3]"}];

expRatio = Together[# /. {x -> -1, y -> -rr^2, z -> -rr * cc}]& /@ expPort3;

expJulia = "# Generated by finite22_export.wl from the current exact projected kernel.\n" <>
     "function coeff22(r,c)\n  rr=r; cc=c\n  return (" <> StringRiffle[ToString[#, InputForm]&
    /@ expRatio, ",\n    "] <> ")\nend\n";

(* Exports: computed records *)

expWrittenChecks["JuliaKernelWrittenAndReadBackExactly"] =
    expWriteText[FileNameJoin[{expOut, "kernel.jl"}], expJulia];

Print["Triangle weights: ", expWeights];

Print["Port symmetries: ", expSym, " cyclic: ", expCyclic];

expAcceptanceChecks = Join[expSym, expCyclic, <|
    "AllThreePortAndCyclicIdentitiesPresent" -> (Length[expSym] === 3 && Length[expCyclic] === 3),
    "ScalarTriangleWeightsContainNoUncontractedPair" -> FreeQ[expWeights, Pair]|>, expWrittenChecks];
expAcceptance = <|"AllPassed" -> expAllChecksTrue[expAcceptanceChecks], "Checks" -> expAcceptanceChecks, "WolframVersion" -> $Version|>;
expAcceptanceWritten = expWriteJSON[FileNameJoin[{expOut, "export_checks.json"}], expAcceptance];
If[!TrueQ[expAcceptance["AllPassed"]] || !TrueQ[expAcceptanceWritten], Exit[1]];
