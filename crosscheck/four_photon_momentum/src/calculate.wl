(* Independent direct Feynman integration; comparison is a separate stage. *)
ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "momentum_integrals.wl"}]];

mcCase[qs_List, pols_List] := Module[
    {labels = Range[4], subsets, blocks, h, direct, exchange, tensor, a, b,
     cDirect, cExchange, dDirect, dExchange, sourceMatrices, bases, sourceD,
     deltaD, betaD, c, d, bc, finite, checks},
    subsets = Select[Subsets[labels], 1 <= Length[#] <= 3 &];
    blocks = Association[Table[ToString[s, InputForm] -> mcBlock[qs[[s]], pols[[s]]], {s, subsets}]];
    h[s_] := blocks[ToString[s, InputForm]];
    direct[s_] := CSP Tr[h[s]] Tr[mcP . h[Complement[labels, s]]];
    exchange[s_] := -CSP Tr[h[s] . mcP . h[Complement[labels, s]]];
    tensor = mcLocalTensor[qs, pols];
    If[tensor === 0, Print["Degenerate photon configuration."]; Exit[2]];
    (* Closed-loop minus sign, explicit EDM photon vertex, and divide by i
       to convert the amplitude i M to the local effective Lagrangian. *)
    a = Factor[Sum[-Tr[mcEDMVertex[qs[[j]], pols[[j]]] .
        h[Complement[labels, {j}]]] / I, {j, 4}] / tensor];
    sourceMatrices = Table[With[{one = h[{j}]}, CSP (mcP . one + one . mcP -
        Tr[one] mcP - Tr[mcP . one] mcOne)], {j, 4}];
    bases = Table[mcEDMVertex[qs[[j]], pols[[j]]] / (I dR), {j, 4}];
    sourceD = MapThread[mcMatrixCoefficient, {sourceMatrices, bases}];
    deltaD = -FullSimplify[Limit[eps First[sourceD], eps -> 0]] / eps;
    betaD = FullSimplify[-Limit[eps deltaD - eps eOS D[deltaD, eOS] -
        2 eps CSP D[deltaD, CSP], eps -> 0]];
    b = Factor[a deltaD / dR];
    cDirect = Factor[Total[direct /@ Select[subsets, MemberQ[{1, 3}, Length[#]] &]] / tensor];
    cExchange = Factor[Total[exchange /@ Select[subsets, MemberQ[{1, 3}, Length[#]] &]] / tensor];
    dDirect = Factor[Total[direct /@ Select[subsets, Length[#] === 2 &]] / tensor];
    dExchange = Factor[Total[exchange /@ Select[subsets, Length[#] === 2 &]] / tensor];
    c = Factor[cDirect + cExchange];
    d = Factor[dDirect + dExchange];
    bc = mcSeries[b + c];
    finite = Factor[mcSeries[a] + bc + mcSeries[d]];
    checks = <|
        "IncomingMomentumConservation" -> (Total[qs] === {0, 0, 0, 0}),
        "NonzeroLocalTensor" -> (tensor =!= 0),
        "SourceIsPureEDMForEveryPhoton" -> And @@ MapThread[
            mcMatrixZero[#1 - #2 #3] &, {sourceMatrices, sourceD, bases}],
        "SameMixingForEveryPhoton" -> And @@ (mcZero[# - First[sourceD]] & /@ sourceD),
        "Direct13Vanishes" -> mcZero[cDirect],
        "UVPoleCancellation" -> TrueQ[FullSimplify[Limit[eps (b + c), eps -> 0]] === 0],
        "FiniteRenormalizedAnswer" -> FreeQ[finite, eps],
        "ScaleDerivativeZero" -> mcZero[2 D[finite, Lmu] + betaD D[finite, dR]]
    |>;
    <|"Momenta" -> qs, "Polarizations" -> pols, "LocalTensor" -> tensor,
      "SubloopMatrices" -> blocks, "PanelAAllEpsilon" -> a, "DeltaDMSbar" -> deltaD,
      "SourceDipoleAllEpsilon" -> First[sourceD], "SourceBetaDipole" -> betaD,
      "PanelBAllEpsilon" -> b, "Direct13AllEpsilon" -> cDirect,
      "Exchange13AllEpsilon" -> cExchange, "PanelCAllEpsilon" -> c,
      "Direct22AllEpsilon" -> dDirect, "Exchange22AllEpsilon" -> dExchange,
      "PanelDAllEpsilon" -> d, "PanelBCFinite" -> bc, "Cgamma4" -> finite,
      "Checks" -> checks, "AllPassed" -> And @@ (TrueQ /@ Values[checks])|>
];

mcConfigurations = {
    <|"Name" -> "TwoAxis", "q" -> {{1, 0, 0, 0}, {0, 1, 0, 0}, {2, 0, 0, 0}, {-3, -1, 0, 0}},
      "pol" -> {{0, 0, 0, 1}, {0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 0, 1}}|>,
    <|"Name" -> "GenericOffShell", "q" -> {{1, 2, 3, 5}, {2, -3, 1, 4}, {-4, 1, 2, -2}, {1, 0, -6, -7}},
      "pol" -> {{2, 1, -1, 3}, {-1, 4, 2, 1}, {3, -2, 1, 4}, {1, 3, -4, 2}}|>
};
mcResults = Association[Table[
    Print["Computing direct diagrams: ", config["Name"]];
    config["Name"] -> mcCase[config["q"], config["pol"]], {config, mcConfigurations}]];
mcFirst = mcResults["TwoAxis"];
mcSecond = mcResults["GenericOffShell"];
mcKeys = {"PanelAAllEpsilon", "DeltaDMSbar", "PanelBAllEpsilon", "PanelCAllEpsilon",
    "Direct22AllEpsilon", "Exchange22AllEpsilon", "PanelDAllEpsilon", "Cgamma4"};

(* Ward tests act on the integrated Feynman chains, before any matching
   to a gauge-invariant tensor. Use every port in a generic 3-photon chain. *)
mcQs = mcConfigurations[[2]]["q"][[1 ;; 3]];
mcPols = mcConfigurations[[2]]["pol"][[1 ;; 3]];
Print["Checking Ward identities on direct subloops."];
mcWard = Table[With[{qs = Take[mcQs, n], pols = Take[mcPols, n]},
    Table[mcMatrixZero[mcBlockCore[qs, ReplacePart[pols, j -> qs[[j]]], n]],
        {j, n}]], {n, 1, 3}];
mcLower = <|
    "H1Degree0" -> mcMatrixZero[mcBlockCore[Take[mcQs, 1], Take[mcPols, 1], 0]],
    "H2Degree0" -> mcMatrixZero[mcBlockCore[Take[mcQs, 2], Take[mcPols, 2], 0]],
    "H2Degree1" -> mcMatrixZero[mcBlockCore[Take[mcQs, 2], Take[mcPols, 2], 1]],
    "H3Degree0" -> mcMatrixZero[mcBlockCore[mcQs, mcPols, 0]],
    "H3Degree1" -> mcMatrixZero[mcBlockCore[mcQs, mcPols, 1]],
    "H3Degree2" -> mcMatrixZero[mcBlockCore[mcQs, mcPols, 2]]
|>;

mcChecks = <|
    "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
    "AllConfigurationChecks" -> And @@ Lookup[Values[mcResults], "AllPassed"],
    "CoefficientsAgreeAcrossConfigurations" -> And @@ (mcZero[mcFirst[#] - mcSecond[#]] & /@ mcKeys),
    "DirectSubloopWardIdentities" -> And @@ Flatten[mcWard],
    "LowerTaylorOrdersCancel" -> And @@ Values[mcLower],
    "AllMomentMassDimensions" -> And @@ Lookup[mcOrderedRecords, "MassDimensionCheck"],
    "SimplexVolume" -> And @@ Table[mcSimplex[1, Array[xx, n]] === 1 / Factorial[n], {n, 1, 3}],
    "RadialTensorRatio" -> mcZero[mcRadialReduced[4, 1] / (4 - 2 eps) - eps / 12]
|>;
mcWrite["momentum", <|"Method" -> "Direct Feynman parameters and D-dimensional vacuum tensor integrals",
    "ProductionInputsUsed" -> False, "Configurations" -> mcResults,
    "WardTests" -> mcWard, "LowerTaylorTests" -> mcLower,
    "OrderedDiagrams" -> mcOrderedRecords, "Cgamma4" -> mcFirst["Cgamma4"]|>, mcChecks];
Print["Independent Cgamma4 = ", InputForm[mcFirst["Cgamma4"]]];
