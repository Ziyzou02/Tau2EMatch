(* ::Package:: *)

(* Conventions, invariant projection and I/O for local CP-odd F^4 matching. *)

fpStop[code_Integer] := If[$FrontEnd === Null, Exit[code], Abort[]];
fpCode = If[StringQ[$InputFileName] && $InputFileName =!= "",
    DirectoryName[$InputFileName], NotebookDirectory[]];
fpRoot = DirectoryName[fpCode, 2];
fpOut = FileNameJoin[{fpRoot, "numer_out", "four_photon_matching"}];
If[!DirectoryQ[fpOut],
    CreateDirectory[fpOut, CreateIntermediateDirectories -> True]
];

fpLaurent[x_, order_Integer : 0] :=
    FullSimplify[Normal[Series[x, {eps, 0, order}]]];

fpRead[name_String] := Get[FileNameJoin[{fpOut, name <> "_results.wl"}]];
fpWrite[name_String, data_Association] :=
    Put[data, FileNameJoin[{fpOut, name <> "_results.wl"}]];

fpMetric = {1, -1, -1, -1};
fpIdentity = IdentityMatrix[4];
fpGamma = {DiagonalMatrix[{1, 1, -1, -1}],
    Sequence @@ Table[ArrayFlatten[{
        {ConstantArray[0, {2, 2}], PauliMatrix[j]},
        {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};
fpGamma5 = I (Dot @@ fpGamma);
fpP = I fpGamma5;
fpSigma[a_, b_] := I / 2 (fpGamma[[a]] . fpGamma[[b]] -
    fpGamma[[b]] . fpGamma[[a]]);

(* Indices 1,...,4 stand for 0,...,3; epsilon^{0123}=+1. *)
fpField = {{0, f01, f02, f03}, {-f01, 0, f12, f13},
    {-f02, -f12, 0, f23}, {-f03, -f13, -f23, 0}};
fpFieldMixed = DiagonalMatrix[fpMetric] . fpField;
fpDual[field_] := Table[Sum[Signature[{a, b, c, d}] field[[c, d]] / 2,
    {c, 4}, {d, 4}], {a, 4}, {b, 4}];
fpInvariantEven[field_] := Expand[Sum[fpMetric[[a]] fpMetric[[b]] *
    field[[a, b]]^2, {a, 4}, {b, 4}]];
fpInvariantOdd[field_] := Expand[Total[Flatten[field fpDual[field]]]];
fpF2 = fpInvariantEven[fpField];
fpFFDual = fpInvariantOdd[fpField];
fpOperator = Expand[fpF2 fpFFDual];
fpSpin = Sum[fpSigma[a, b] fpField[[a, b]] / 2, {a, 4}, {b, 4}];
fpProject[x_] := Factor[Cancel[Expand[x] / fpOperator]];

