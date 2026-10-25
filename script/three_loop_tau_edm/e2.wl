(* Fresh E2 three-loop reduction and exact-master evaluation.
   Run after e2.py generate. BMHV_OUTPUT_ROOT is the common numer_out root.
   The lower-photon input supplies the local counterterm inventory. *)
(* Imports *)
ClearAll["Global`*"];
e2Root = Nest[DirectoryName, $InputFileName, 3];
e2WorkRoot = Environment["BMHV_OUTPUT_ROOT"];
If[!StringQ[e2WorkRoot] || e2WorkRoot === "", e2WorkRoot = FileNameJoin[{e2Root, "numer_out"}]];
e2Out = FileNameJoin[{ExpandFileName[e2WorkRoot], "three_loop_tau_edm"}];
If[!DirectoryQ[e2Out], CreateDirectory[e2Out, CreateIntermediateDirectories -> True]];
Get[FileNameJoin[{e2Root, "script", "three_loop_tau_edm", "reduction.wl"}]];
e2Library = BMHVVacuumReduction`LoadLiteRed[];
If[!TrueQ[e2Library], Print[e2Library]; Exit[3]];

e2Paths = FileNameJoin[{e2Out, #}]& /@ {"E2_all.m", "E2_targets.wl", "e2_scalar_summary.json", "e2_lower_photon_inputs.json"};
If[!And @@ (FileExistsQ /@ e2Paths),
    Export[FileNameJoin[{e2Out, "e2_status.json"}], <|"Stage" -> "blocked",
        "Reason" -> "Run e2.py generate to complete all eighteen fresh diagrams first"|>, "RawJSON"];
    Exit[3]
];
e2Data = Get[e2Paths[[1]]];
e2Targets = Get[e2Paths[[2]]];
e2Summary = Import[e2Paths[[3]], "RawJSON"];
e2LowerPhoton = Import[e2Paths[[4]], "RawJSON"];
If[e2Summary["diagram_count"] =!= 18, Print["Incomplete diagram enumeration"]; Exit[3]];
e2SectorSeconds = Environment["BMHV_IBP_SECTOR_SECONDS"];
e2SectorSeconds = If[StringQ[e2SectorSeconds] && StringMatchQ[e2SectorSeconds, DigitCharacter..], ToExpression[e2SectorSeconds], 300];
e2Reduction = BMHVVacuumReduction`ReduceFamily[F3,
    {l^2-1, (l+k1)^2-1, (l+k1+k2)^2-1, k1^2, k2^2, (k1+k2)^2},
    {l, k1, k2}, e2Targets, FileNameJoin[{e2Out, "e2_reduction"}],
    <|"Dimension" -> d, "SectorSeconds" -> e2SectorSeconds|>];
If[FailureQ[e2Reduction],
    Export[FileNameJoin[{e2Out, "e2_status.json"}], <|"Stage" -> "blocked",
        "Reason" -> ToString[e2Reduction, InputForm], "HistoricalResultsUsed" -> False|>, "RawJSON"];
    Exit[4]
];
e2Rules = e2Reduction["Rules"];
(* Calculation *)
e2Amplitude[pj_] := Total[Cases[e2Data, {pj, F3, idx_, c_} :> c Apply[LiteRed`j, Prepend[idx, F3]]]];
e2Projection = Association[# -> Together[e2Amplitude[#] /. e2Rules]& /@
    {"a1", "a2", "t1", "t2", "t3", "t4"}];
e2A0 = -Gamma[-1+eps];
e2M2 = Gamma[eps] Gamma[1-eps]^2 Gamma[-2+3eps] Gamma[-1+2eps]^2 /
    (Gamma[2-eps] Gamma[-2+4eps]);
e2MasterValues = {
    LiteRed`j[F3, 1,1,1,0,0,0] -> e2A0^3,
    LiteRed`j[F3, 0,1,1,1,0,1] -> e2M2,
    LiteRed`j[F3, 1,0,1,1,1,0] -> e2M2,
    LiteRed`j[F3, 1,1,0,0,1,1] -> e2M2
};
e2Unresolved = DeleteDuplicates[Cases[Values[e2Projection] /. e2MasterValues, _LiteRed`j, Infinity]];
If[e2Unresolved =!= {},
    Export[FileNameJoin[{e2Out, "e2_status.json"}], <|"Stage" -> "blocked",
        "Reason" -> "Fresh reduction contains masters outside the exact F3 master definitions",
        "UnknownMasters" -> (ToString[#, InputForm]& /@ e2Unresolved)|>, "RawJSON"];
    Print["Unknown masters: ", e2Unresolved]; Exit[4]
];
e2B1 = -(5 e2Projection["t1"]-e2Projection["t2"]-e2Projection["t3"])/288;
e2B2 = -(-e2Projection["t1"]+5 e2Projection["t2"]-e2Projection["t3"])/288;
e2B3 = -(-e2Projection["t1"]-e2Projection["t2"]+5 e2Projection["t3"])/288;
e2B4 = -e2Projection["t4"]/96;
e2X = I/64 (e2Projection["a1"]-I e2B2);
e2Series[x_] := Collect[Simplify[Normal[Series[
    (x /. e2MasterValues /. d -> 4-2eps) Exp[3 EulerGamma eps], {eps, 0, 2}]] /.
    {PolyGamma[2,1] -> -2 Zeta[3], PolyGamma[2,2] -> 2-2 Zeta[3]}], eps, Simplify];
e2Computed = e2Series[e2X];
e2Unwanted = AssociationThread[{"a2", "b3", "b4", "b1_plus_b2"},
    e2Series /@ {e2Projection["a2"], e2B3, e2B4, e2B1+e2B2}];
e2Checks = <|"EighteenFreshDiagrams" -> e2Summary["diagram_count"] === 18,
    "NoUnknownOrUnreducedMasters" -> e2Unresolved === {},
    "ExactLowerPhotonChecks" -> TrueQ[e2LowerPhoton["all_passed"]],
    "FinitePhysicalProjectionZero" -> Coefficient[e2Computed, eps, 0] === 0,
    "UnwantedStructuresZeroThroughEpsilonSquared" -> And @@ (FullSimplify[#] === 0& /@ Values[e2Unwanted])|>;
e2Result = <|"ComputedSeries" -> e2Computed, "UnwantedStructures" -> e2Unwanted,
    "Normalization" -> "d_e/c_E2=(m/M)*(alpha/pi)^3*ComputedSeries",
    "Checks" -> e2Checks, "AllPassed" -> And @@ (TrueQ /@ Values[e2Checks]),
    "CountertermInventory" -> e2LowerPhoton["counterterm_inventory"],
    "FullOffshellMixingMatrixComputed" -> False,
    "HistoricalResultsUsed" -> False,
    "Scope" -> "Fresh hatted-dipole three-loop leading-static diagrams, IBP/exact masters, exact lower-photon cancellations and local UV counterterm inventory. The finite electron projection vanishes at this order. The counterterm inventory is an argument for this projection; the full off-shell mixing matrix and an all-orders c2 condition have not been computed."|>;
(* Exports *)
Put[e2Result, FileNameJoin[{e2Out, "e2_result.wl"}]];
Export[FileNameJoin[{e2Out, "e2_result.json"}], <|
    "ComputedSeries" -> ToString[e2Computed, InputForm],
    "UnwantedStructures" -> Map[ToString[#, InputForm]&, e2Unwanted],
    "Checks" -> e2Checks, "AllPassed" -> e2Result["AllPassed"],
    "CountertermInventory" -> e2Result["CountertermInventory"],
    "FullOffshellMixingMatrixComputed" -> False,
    "HistoricalResultsUsed" -> False, "Scope" -> e2Result["Scope"]|>, "RawJSON"];
Export[FileNameJoin[{e2Out, "e2_status.json"}], <|"Stage" -> "complete",
    "AllPassed" -> e2Result["AllPassed"], "HistoricalResultsUsed" -> False|>, "RawJSON"];
Print["BMHV_E2_RESULT ", e2Computed]; Print["BMHV_E2_CHECKS ", e2Checks];
Exit[If[TrueQ[e2Result["AllPassed"]], 0, 2]];
