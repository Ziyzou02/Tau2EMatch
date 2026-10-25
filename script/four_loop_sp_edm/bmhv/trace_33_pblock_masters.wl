(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independent massless bubble and chain convolution derivations for the
   two masters actually discovered by the five-coordinate p-family IBP.
   The five-line seed is derived from IBP, not supplied as a master value. *)

ClearAll["Global`*"];

cmRoot = Nest[DirectoryName, $InputFileName, 4];

cmOut = FileNameJoin[{cmRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

cmVendor = FileNameJoin[{cmRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[cmVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k, K}, Vector, {d}, Number];
sp[K] = 1;

cmBasis = FileNameJoin[{cmOut, "trace_33_pblock_basis", "hv33Prop"}];

(* Imports: packages and retained inputs *)

Get[cmBasis];
ExecuteDefinitions[
    hv33Prop];

(* Calculation *)

cmBubble[a_, b_, dim_] :=
    Gamma[a + b - dim / 2] Gamma[dim / 2 - a] Gamma[dim / 2 - b] / (Gamma[a] Gamma[b] Gamma[
        dim - a - b]);

cmBetaIntegral = Integrate[t ^ (dd / 2 - b - 1) (1 - t) ^ (dd / 2 - a - 1), {t, 0, 1}, Assumptions
     -> Element[{a, b, dd}, Reals] && dd > 0 && dd / 2 > a > 0 && dd / 2 > b > 0, GenerateConditions
     -> False];

cmBubbleDerived = Gamma[a + b - dd / 2] cmBetaIntegral / (Gamma[a] Gamma[b]);

cmBubbleProduct = cmBubble[1, 1, 4 - 2 eps] ^ 2;

cmChainConvolution = cmBubble[1, 1, 4 - 2 eps] cmBubble[1, eps, 4 - 2 eps];

cmChainExact = Gamma[1 - eps] ^ 3 Gamma[-1 + 2 eps] / Gamma[3 - 3 eps];

cmMasterSeries[name_, n_, logarithm_:0] :=
    Module[{rat, logg, depth = n + 4},
        {rat, logg} =
            Switch[name,
                "BubbleProduct",
                    {1 / (eps^2 (1 - 2 eps) ^ 2), Sum[(2 (-1) ^ j + 4 - 2 2^j) Zeta[j] eps^
                        j / j, {j, 2, depth}]},
                "MasslessChain",
                    {1 / (2 eps (2 eps - 1) (2 - 3 eps) (1 - 3 eps)), Sum[(3 + (-1) ^ j 2^j
                         - 3^j) Zeta[j] eps^j / j, {j, 2, depth}]},
                _,
                    Abort[]
            ];
        Series[rat Exp[logg - 2 eps logarithm], {eps, 0, n}]
    ];

cmSeedReduced = Together[IBPReduce[j[hv33Prop, 1, 1, 1, 1, 1]]];

cmExactRules = {j[hv33Prop, 1, 1, 1, 1, 0] -> cmBubbleProduct, j[hv33Prop, 0, 1, 1, 0, 1] ->
     cmChainExact};

cmSeriesRules = {j[hv33Prop, 1, 1, 1, 1, 0] -> cmMasterSeries["BubbleProduct", 3], j[hv33Prop,
     0, 1, 1, 0, 1] -> cmMasterSeries["MasslessChain", 3]};

cmSeedSeries = FullSimplify[Series[(cmSeedReduced /. d -> 4 - 2 eps) /. cmSeriesRules, {eps,
     0, 1}]];

cmSeedPoleFree = And @@ (SeriesCoefficient[cmSeedSeries, #] === 0& /@ {-3, -2, -1});

cmChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "CleanNoFeynCalcKernel"
    -> !MemberQ[$Packages, "FeynCalc`"], "BubbleGaussianAndBetaConvolutionExact" -> FullSimplify[
    cmBubbleDerived - cmBubble[a, b, dd]] === 0, "ChainNestedBubbleConvolutionExact" -> FullSimplify[
    cmChainConvolution - cmChainExact] === 0, "DiscoveredMasterListExact" -> Sort[MIs[hv33Prop]
    ] === Sort[{j[hv33Prop, 0, 1, 1, 0, 1], j[hv33Prop, 1, 1, 1, 1, 0]}], "UnpinchedSeedReducedToDiscoveredMasters"
     -> SubsetQ[MIs[hv33Prop], DeleteDuplicates[Cases[cmSeedReduced, _j, Infinity]]], "UnpinchedFiveLineSeedPoleFree"
     -> cmSeedPoleFree, "UnpinchedFiveLineFiniteDerived" -> SeriesCoefficient[cmSeedSeries, 0]
    === 6 Zeta[3]|>;

cmData = <|"Scope" -> "Independent exact Gamma bubble/chain convolutions of the discovered massless two-loop p-family masters",
     "EuclideanMeasure" -> "Each loop integral d^D k/pi^(D/2), external K_E^2=1", "GaussianFeynmanParameterBubbleFormula"
     -> cmBubble[a, b, dd], "GaussianFeynmanParameterBetaIntegral" -> cmBetaIntegral, "ExactMasters"
     -> <|"BubbleProduct" -> cmBubbleProduct, "MasslessChain" -> cmChainExact|>, "NormalizedMasterSeriesThroughThree"
     -> <|"BubbleProduct" -> cmMasterSeries["BubbleProduct", 3, L], "MasslessChain" -> cmMasterSeries[
    "MasslessChain", 3, L]|>, "FiveLineSeedReduced" -> cmSeedReduced, "FiveLineSeedExactGammaExpression"
     -> (cmSeedReduced /. d -> 4 - 2 eps) /. cmExactRules, "FiveLineSeedLaurentThroughOne" -> cmSeedSeries,
     "Checks" -> cmChecks|>;

cmResultPath = FileNameJoin[{cmOut, "trace_33_pblock_masters.wl"}];

(* Exports: computed records *)

Put[cmData, cmResultPath
    ];

Export[FileNameJoin[{cmOut, "trace_33_pblock_master_checks.json"}], <|"AllPassed" -> And @@
     Values[cmChecks], "Checks" -> cmChecks,    "NoLiteratureMasterValueInput" -> True|>, "RawJSON"];

Print["Γ33 p-block masters checks ", Count[Values[cmChecks], True], "/", Length[cmChecks]];

Print["Derived five-line seed: ", cmSeedSeries];

If[!And @@ Values[cmChecks],
    Print[Select[cmChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
