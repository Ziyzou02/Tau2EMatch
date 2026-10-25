(* Optional structural comparison of the fifteen massless-reduction degree records. *)
ClearAll["Global`*"];
mcRoot = Nest[DirectoryName, $InputFileName, 4];
mcOut = FileNameJoin[{mcRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];
mcData = Get[FileNameJoin[{mcOut, "evan13_massless_reduction.wl"}]];
mcReferencePath = FileNameJoin[{mcOut, "retained_degree_reference.wl"}];
mcUVExpected = {"TauOnlyHard" -> {{1,0,0}}, "BackToBackPhotonsTauEllSoft" -> {{0,1,-1}}, "BackToBackPhotonsTauEllPlusK1Soft" -> {{-1,1,-1}}, "BackToBackPhotonsGenericTauRouting" -> {{route,1,-1}}, "TauAndBackToBackPhotonsIndependentHard" -> {{1,0,0},{0,1,-1}}};
mcLines = <|"k1"->{0,1,0}, "k2"->{0,0,1}, "h"->{0,1,1}, "ell"->{1,0,0}, "ell+k1"->{1,1,0}, "ell+h"->{1,1,1}|>;
mcCanonical[rows_] := DeleteCases[RowReduce[rows], {0,0,0}];
mcExpectedBases = Select[DeleteDuplicates[Join[{{{1,0,0},{0,1,0},{0,0,1}}}, mcCanonical[NullSpace[#]]& /@ Subsets[Values[mcLines],{1,2}]]], Length[#]>0 && !TrueQ[And @@ (Dot[{0,1,1},#]===0& /@ #)]&];
mcUV=mcData["UVRecords"];mcHH=mcData["HHardUVRecords"];
mcDegreesConsistent[row_] := And @@ Table[With[{v=row["ScalarDegrees"][sector]}, MatchQ[v,{_Integer,_Integer,_Integer}] && v[[1]]-v[[2]]===v[[3]] && row["HardIntegrationDimensions"]===4 Length[row["HardBasis"]] && row["SuperficialDegree"<>sector]===4 Length[row["HardBasis"]]+v[[3]]], {sector,{"Mass","Momentum"}}];
mcSoftFor[basis_] := Keys[Select[mcLines, Function[line, And @@ (Dot[line,#]===0& /@ basis)]]];
mcChecks = <|
 "ExactFiveHSoftRegionIDsAndBasesNoDuplicates"->Length[mcUV]===5 && Sort[(#["ID"]->#["HardBasis"])& /@ mcUV]===Sort[mcUVExpected],
 "ExactTenHHardBasesNoDuplicates"->Length[mcHH]===10 && Length[mcExpectedBases]===10 && Sort[Lookup[mcHH,"HardBasis"]]===Sort[mcExpectedBases],
 "AllFifteenRecordsRetainBothJetsAndExactDegreeArithmetic"->And @@ (mcDegreesConsistent /@ Join[mcUV,mcHH]),
 "AllTenHHardSoftDenominatorSetsAndDifferenceDegreesExact"->And @@ Table[row["SoftDenominatorMomenta"]===mcSoftFor[row["HardBasis"]] && And @@ Table[row["MassiveMinusMasslessDegree"<>sector]===row["SuperficialDegree"<>sector]-2,{sector,{"Mass","Momentum"}}],{row,mcHH}],
 "RawRecordDoesNotFalselyClaimMasslessProofOrFullMatching" -> mcData["CompleteMasslessReplacementProof"] === False && mcData["CompleteFourLoopMatching"] === False
|>;
If[FileExistsQ[mcReferencePath],
    mcReference = Get[mcReferencePath];
    AssociateTo[mcChecks, "AllFifteenDegreeRecordsMatchRetainedReference" ->
        (mcUV === mcReference["UVRecords"] && mcHH === mcReference["HHardUVRecords"])];
];
mcResult = <|"Scope" -> "Optional degree-structure diagnostic; no process receipts or execution logs required",
    "UVRecordCount" -> Length[mcUV], "HHardRecordCount" -> Length[mcHH],
    "Checks" -> mcChecks, "AllPassed" -> And @@ (TrueQ /@ Values[mcChecks])|>;
Put[mcResult, FileNameJoin[{mcOut, "evan13_massless_completion.wl"}]];
If[Check[Export[FileNameJoin[{mcOut, "evan13_massless_completion_checks.json"}], mcResult, "RawJSON"], $Failed] === $Failed, Exit[4]];
Print["Physical degree structure checks: ", mcChecks];
If[!TrueQ[mcResult["AllPassed"]], Exit[2]];
