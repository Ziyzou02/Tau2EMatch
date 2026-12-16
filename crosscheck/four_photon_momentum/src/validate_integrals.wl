(* Check the integration machinery without a four-photon matching target. *)
ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "momentum_integrals.wl"}]];

mcRadialCases = {{2, 0}, {3, 0}, {4, 0}, {4, 1}, {5, 1}, {4, 2}, {5, 2}};
mcRadialChecks = Table[With[{den = pair[[1]], rank = pair[[2]]},
    TrueQ[FullSimplify[
        Integrate[u^(1 - eps + rank) / (1 + u)^den, {u, 0, Infinity},
            Assumptions -> 0 < eps < 1] / (Gamma[2 - eps] Gamma[eps]) ==
        mcRadialReduced[den, rank], Assumptions -> 0 < eps < 1]]], {pair, mcRadialCases}];

mcSimplexPolynomials = {
    1 + 2 xx[1] + 3 xx[1]^3,
    1 + xx[1] + 2 xx[2] + 3 xx[1] xx[2]^2,
    1 + xx[1]^2 + 2 xx[2] xx[3] + 3 xx[1] xx[2] xx[3]
};
mcSimplexIntegrals = {
    Integrate[mcSimplexPolynomials[[1]], {xx[1], 0, 1}],
    Integrate[mcSimplexPolynomials[[2]], {xx[1], 0, 1}, {xx[2], 0, 1 - xx[1]}],
    Integrate[mcSimplexPolynomials[[3]], {xx[1], 0, 1}, {xx[2], 0, 1 - xx[1]},
        {xx[3], 0, 1 - xx[1] - xx[2]}]
};
mcSimplexChecks = Table[mcZero[mcSimplexIntegrals[[n]] -
    mcSimplex[mcSimplexPolynomials[[n]], Array[xx, n]]], {n, 1, 3}];

(* Explicit eight-dimensional matrices provide one extra spacelike gamma.
   They check the hatted contraction on all 16 barred Clifford basis words.
   This is an algebra check, not a replacement of D-dimensional integration
   by an integer dimension or of tr(1)=4 by tr(1)=8. *)
mcExtendedBar = KroneckerProduct[#, PauliMatrix[1]] & /@ mcGamma;
mcExtendedHat = I KroneckerProduct[mcOne, PauliMatrix[2]];
mcExtendedFive = I (Dot @@ mcExtendedBar);
mcExtendedWord[s_List] := If[s === {}, IdentityMatrix[8], Dot @@ mcExtendedBar[[s]]];
mcHatChecks = Table[With[{word = mcExtendedWord[s]},
    mcMatrixZero[-mcExtendedHat . word . mcExtendedHat -
        mcExtendedFive . word . mcExtendedFive]], {s, Subsets[Range[4]]}];

(* Independent D=5 realization of the rank-four contraction with inserted
   barred matrices, plus its symbolic-D slash(k)^4 normalization. *)
mcEmbed[a_] := KroneckerProduct[(a + mcGamma5 . a . mcGamma5) / 2, IdentityMatrix[2]] +
    KroneckerProduct[(a - mcGamma5 . a . mcGamma5) / 2, PauliMatrix[1]];
mcFiveGammas = Append[mcExtendedBar, mcExtendedHat];
mcFiveMetric = Append[mcEta, -1];
mcRankFourWord = {mcLoop, mcGamma[[1]] + 2 mcGamma[[2]], mcLoop,
    mcGamma[[3]], mcLoop, mcGamma[[4]] - mcGamma[[1]], mcLoop};
mcRankFourExtended = mcRankFourWord /. a_List /; Dimensions[a] === {4, 4} :> mcEmbed[a];
mcRankFourExplicit = Sum[mcFiveMetric[[a]] mcFiveMetric[[b]] Total[
    (Dot @@ ReplacePart[mcRankFourExtended, Join[
        (# -> mcFiveGammas[[a]]) & /@ #[[1]],
        (# -> mcFiveGammas[[b]]) & /@ #[[2]]]]) & /@
        {{{1, 3}, {5, 7}}, {{1, 5}, {3, 7}}, {{1, 7}, {3, 5}}}], {a, 5}, {b, 5}];
mcRankFourChecks = {
    mcMatrixZero[mcFourNumerator[{mcLoop, mcLoop, mcLoop, mcLoop}] -
        (4 - 2 eps) (6 - 2 eps) mcOne],
    mcMatrixZero[mcEmbed[mcFourNumerator[mcRankFourWord] /. eps -> -1/2] - mcRankFourExplicit]
};

mcChecks = <|
    "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
    "MinkowskiCliffordAlgebra" -> And @@ Flatten[Table[mcMatrixZero[
        mcGamma[[a]] . mcGamma[[b]] + mcGamma[[b]] . mcGamma[[a]] -
        2 If[a == b, mcEta[[a]], 0] mcOne], {a, 4}, {b, 4}]],
    "RadialBetaIntegrals" -> And @@ mcRadialChecks,
    "SimplexDirectIntegrals" -> And @@ mcSimplexChecks,
    "BMHVHatContractionAllBasisWords" -> And @@ mcHatChecks,
    "FourthMomentSymbolicDAndExplicitD5" -> And @@ mcRankFourChecks,
    "PropagatorVertexWickRotationPhases" -> And @@ Table[
        I^(n + 1) I^n I (-1)^(n + 1) === 1, {n, 1, 3}],
    "FeynmanParameterFactorial" -> And @@ Table[
        Factorial[n] mcSimplex[1, Array[xx, n]] === 1, {n, 1, 3}]
|>;
mcWrite["integrals", <|"RadialCases" -> mcRadialCases, "RadialChecks" -> mcRadialChecks,
    "SimplexIntegrals" -> mcSimplexIntegrals, "SimplexChecks" -> mcSimplexChecks,
    "HatBasisChecks" -> mcHatChecks, "FourthMomentChecks" -> mcRankFourChecks|>, mcChecks];
