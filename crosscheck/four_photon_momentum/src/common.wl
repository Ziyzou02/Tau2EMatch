(* Independent momentum-space check. No production calculation is imported. *)
mcFolder = Nest[DirectoryName, $InputFileName, 2];
mcOut = FileNameJoin[{mcFolder, "out"}];
If[!DirectoryQ[mcOut], CreateDirectory[mcOut, CreateIntermediateDirectories -> True]];

mcZero[x_] := TrueQ[Together[Expand[x]] === 0];
mcMatrixZero[x_] := And @@ (mcZero /@ Flatten[x]);
mcSimplifyMatrix[x_] := Map[Factor, x, {2}];
mcSeries[x_, order_Integer : 0] := FullSimplify[Normal[Series[x, {eps, 0, order}]]];
mcWrite[name_String, result_Association, checks_Association] := Module[{passed},
    passed = And @@ (TrueQ /@ Values[checks]);
    Put[Join[result, <|"Checks" -> checks, "AllPassed" -> passed|>],
        FileNameJoin[{mcOut, name <> "_results.wl"}]];
    Export[FileNameJoin[{mcOut, name <> "_checks.json"}],
        <|"WolframVersion" -> $Version, "Checks" -> checks, "AllPassed" -> passed|>, "RawJSON"];
    Print[name, ": ", checks];
    If[!passed, Exit[1]]
];
mcRead[name_String] := Module[{path, result},
    path = FileNameJoin[{mcOut, name <> "_results.wl"}];
    If[!FileExistsQ[path], Print["Missing prerequisite: ", path]; Exit[2]];
    result = Get[path];
    If[!AssociationQ[result] || !TrueQ[result["AllPassed"]],
        Print["Failed prerequisite: ", path]; Exit[2]];
    result
];

(* Physical Minkowski Clifford algebra, with formal hatted contractions
   implemented in momentum_integrals.wl, not replaced by four dimensions. *)
mcEta = {1, -1, -1, -1};
mcOne = IdentityMatrix[4];
mcZeroMatrix = ConstantArray[0, {4, 4}];
mcGamma = Join[{DiagonalMatrix[{1, 1, -1, -1}]}, Table[
    ArrayFlatten[{{ConstantArray[0, {2, 2}], PauliMatrix[j]},
        {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]];
mcGamma5 = I (Dot @@ mcGamma);
mcP = I mcGamma5;
mcSlash[v_] := Sum[mcEta[[j]] v[[j]] mcGamma[[j]], {j, 4}];
mcDot4[a_, b_] := Total[mcEta a b];
mcSigma[a_, b_] := I (mcGamma[[a]] . mcGamma[[b]] -
    mcGamma[[b]] . mcGamma[[a]]) / 2;
mcWord[{}] := mcOne;
mcWord[word_List] := Dot @@ word;

(* Incoming photons: A(x)=epsilon exp(-i q.x), F=-i(q wedge epsilon).
   QED vertex +i eOS slash(epsilon), and EDM vertex below. *)
mcPhotonField[q_, pol_] := -I (Outer[Times, mcEta q, mcEta pol] -
    Outer[Times, mcEta pol, mcEta q]);
mcEDMVertex[q_, pol_] := I dR Sum[mcSigma[a, b] mcEta[[a]] pol[[a]] *
    mcEta[[b]] q[[b]], {a, 4}, {b, 4}] . mcGamma5;
mcDual[field_] := Table[Sum[Signature[{a, b, c, d}] field[[c, d]] / 2,
    {c, 4}, {d, 4}], {a, 4}, {b, 4}];
mcLocalTensor[qs_List, pols_List] := Module[{fields, total, f2, fdual, tags},
    fields = MapThread[mcPhotonField, {qs, pols}];
    tags = Array[zt, 4];
    total = Sum[tags[[j]] fields[[j]], {j, 4}];
    f2 = Sum[mcEta[[a]] mcEta[[b]] total[[a, b]]^2, {a, 4}, {b, 4}];
    fdual = Total[Flatten[total mcDual[total]]];
    Fold[Coefficient[#1, #2, 1] &, Expand[f2 fdual], tags]
];
mcMatrixCoefficient[mat_, basis_] := Module[{positions, index},
    positions = Select[Range[16], !mcZero[Flatten[basis][[#]]] &];
    If[positions === {}, Print["Zero matrix projector."]; Exit[2]];
    index = First[positions];
    Factor[Flatten[mat][[index]] / Flatten[basis][[index]]]
];
