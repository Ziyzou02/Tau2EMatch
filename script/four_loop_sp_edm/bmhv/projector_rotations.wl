(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Physical BMHV EDM projectors and global O(D) rotation averages.
   Only projector indices are barred; no internal momentum is made four dimensional.
   This stage evaluates no four-loop scalar integral. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

prRoot = Nest[DirectoryName, $InputFileName, 4];

prOut = FileNameJoin[{prRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

If[!DirectoryQ[prOut],
    CreateDirectory[prOut, CreateIntermediateDirectories -> True]
];

prSigma[c_, d_] :=
    I / 2 (GA[c] . GA[d] - GA[d] . GA[c]);

prAnti[c_, d_, r_] :=
    prSigma[c, d] . GA[r] + GA[r] . prSigma[c, d];

{pa, pb, pc, pd, pe, pf, pr} = "hv" <> #& /@ {"a", "b", "c", "d", "e", "f", "r"};

prPair = -Det[Outer[MT, {pa, pb, pc, pd}, {pa, pb, pe, pf}]];

prMass = Factor[Contract[FCI[Expand[prPair DiracTrace[prSigma[pc, pd] . prSigma[pe, pf], DiracTraceEvaluate
     -> True]]]]];

prMomentum = Factor[Contract[FCI[Expand[prPair DiracTrace[prAnti[pc, pd, pr] . prAnti[pe, pf,
     pr], DiracTraceEvaluate -> True]]]]];

prEpsNorm = Contract[LC[pa, pb, pc, pd] LC[pa, pb, pc, pd]];

(* A random rotation conjugates the fixed rank-n barred projector P.
   <P_ij P_kl> = a delta_ij delta_kl + b(delta_ik delta_jl+delta_il delta_jk).
   tr(P)^2=n^2 and tr(P^2)=n determine both coefficients independently. *)

prAB = First[Solve[{aa D^2 + 2 bb D == n^2, aa D + bb (D^2 + D) == n}, {aa, bb}]];

prA = Factor[aa /. prAB];
prB = Factor[bb /. prAB];

prGram1 = n / D s12;

prGram2 = prA s12 s34 + prB (s13 s24 + s14 s23);

prPhysical = {n -> 4, D -> 4 - 2 eps};

prGram1Series = Series[prGram1 /. prPhysical, {eps, 0, 1}];

prGram2Series = Series[prGram2 /. prPhysical, {eps, 0, 1}];

prHatGram1 = (1 - n / D) s12;

prBarHatGram2 = n / D s12 s34 - prGram2;

prHatHatGram2 = s12 s34 - 2 n / D s12 s34 + prGram2;

(* Third moments are needed when epsilon4 contractions leave cubic barred Gram
   monomials. Determine the three O(D)-invariant coefficients by tr(P)^3,
   tr(P^2)tr(P), and tr(P^3), without a four-dimensional replacement. *)

prMatchings[{}] = {{}};

prMatchings[list_List] :=
    Flatten[Table[Prepend[#, {First[list], list[[j]]}]& /@ prMatchings[Delete[Rest[list], j
         - 1]], {j, 2, Length[list]}], 1];

prPairings6 = prMatchings[Range[6]];

prInternal = {{1, 2}, {3, 4}, {5, 6}};

prClass[pairs_] :=
    Length[Intersection[Sort /@ pairs, prInternal]];

prTargets = {prInternal, {{1, 3}, {2, 4}, {5, 6}}, {{2, 3}, {4, 5}, {6, 1}}};

prLoops[pairs_, target_] :=
    Length[ConnectedComponents[Graph[Range[6], UndirectedEdge @@@ Join[pairs, target]]]];

prSystem3 = Table[Total[(D ^ prLoops[#, target]& /@ Select[prPairings6, prClass[#] === cl&]
    )], {target, prTargets}, {cl, {3, 1, 0}}];

prCoef3 = Factor /@ LinearSolve[prSystem3, {n^3, n^2, n}];

prMoment3[tags_List] :=
    Total[
        Map[
            Function[pairs,
                prCoef3[[First @ FirstPosition[{3, 1, 0}, prClass[pairs]]]] Times @@ (ss[tags
                    [[#[[1]]]], tags[[#[[2]]]]]& /@ pairs)
            ],
            prPairings6
        ]
    ];

prMoment2[tags_List] :=
    prA ss[tags[[1]], tags[[2]]] ss[tags[[3]], tags[[4]]] + prB (ss[tags[[1]], tags[[3]]] ss[
        tags[[2]], tags[[4]]] + ss[tags[[1]], tags[[4]]] ss[tags[[2]], tags[[3]]]);

prMoment[{}] = 1;

prMoment[tags_List] /;
Length[tags] === 2 :=
    n / D ss[tags[[1]], tags[[2]]];

prMoment[tags_List] /;
Length[tags] === 4 :=
    prMoment2[tags];

prMoment[tags_List] /;
Length[tags] === 6 :=
    prMoment3[tags];

prInvariantRules = {ss[1, 1] -> x, ss[2, 2] -> y, ss[1, 2] -> z, ss[2, 1] -> z};

prPowers = Select[Tuples[Range[0, 3], 3], Total[#] <= 3&];

prGramMoments =
    Map[
        Function[powers,
            With[{tags = Flatten[Join[ConstantArray[{1, 1}, powers[[1]]], ConstantArray[{1,
                 2}, powers[[2]]], ConstantArray[{2, 2}, powers[[3]]]]]},
                <|"BarredGramPowersXX_XY_YY" -> powers, "Average" -> Factor[(prMoment[tags]
                     /. prInvariantRules) /. n -> 4]|>
            ]
        ],
        prPowers
    ];

prMoment3Single = Together[(prMoment3[ConstantArray[1, 6]] /. ss[1, 1] -> 1) - n (n + 2) (n
     + 4) / (D (D + 2) (D + 4))];

(* Exact integer-D Euclidean projector sampling is a check of the tensor formula,
   not a substitute for dimensionally regularized angular integration. *)

prSigns = Tuples[{-1, 1}, 4];

prH = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}} / 2;

prP2 = DiagonalMatrix[{1, 1, 0, 0}];

prSamples =
    Flatten[
        Table[
            With[{rot = prH . DiagonalMatrix[sgn] . PermutationMatrix[perm]},
                Transpose[rot] . prP2 . rot
            ],
            {sgn, prSigns},
            {perm, Permutations[Range[4]]}
        ],
        1
    ];

(* The finite sign/permutation orbit checks traces and projector identities only;
   it is not Haar-uniform, so its fourth moments are not used to certify prAB. *)

prChecks =
    <|
        "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
        "BMHVSelected" -> FCGetDiracGammaScheme[] === "BMHV",
        "PhysicalMassProjectorRawGramNorm" -> prMass === -192,
        "PhysicalMomentumProjectorRawGramNorm" -> prMomentum === -1536,
        "FourDimensionalEpsilonNorm" -> prEpsNorm === -24,
        "FirstMomentTrace" -> Together[D (n / D) - n] === 0,
        "SecondMomentDoubleTrace" -> Together[prA D^2 + 2 prB D - n^2] === 0,
        "SecondMomentProjectorSquare" -> Together[prA D + prB (D^2 + D) - n] === 0,
        "AllBarD4Boundary" -> Together[(prGram2 /. {D -> 4, n -> 4}) - s12 s34] === 0,
        "SingleVectorFourthMoment" -> Together[(prA + 2 prB) - n (n + 2) / (D (D + 2))] ===
             0,
        "BarHatReconstruction" -> Together[prGram2 + 2 prBarHatGram2 + prHatHatGram2 - s12
            s34] === 0,
        "ThirdMomentTraceSystem" -> And @@ (Together[#] === 0& /@ (prSystem3 . prCoef3 - {n
            ^3, n^2, n})),
        "SingleVectorSixthMoment" -> prMoment3Single === 0,
        "AllTwentyGramMonomialsIncluded" -> Length[prGramMoments] === 20,
        "AllGramMonomialsD4Boundary" ->
            And @@
                Map[
                    Function[entry,
                        With[{pw = entry["BarredGramPowersXX_XY_YY"]},
                            Together[(entry["Average"] /. D -> 4) - x ^ pw[[1]] z ^ pw[[2]]
                                 y ^ pw[[3]]] === 0
                        ]
                    ],
                    prGramMoments
                ],
        "IntegerProjectorIdempotence" -> And @@ (TrueQ[Expand[# . # - #] === ConstantArray[
            0, {4, 4}]]& /@ prSamples)
    |>;

prResult = <|"Scheme" -> "BMHV: epsilon and physical EDM indices 4D, internal indices and momenta D",
     "RawEpsilonPairGramNorms" -> <|"Mass" -> prMass, "Momentum" -> prMomentum|>, "PositiveProjectionDenominators"
     -> <|"Mass" -> -prMass, "Momentum" -> -prMomentum|>, "ProjectionSign" -> "Minus epsilon4 times light trace divided by positive denominator",
     "ProjectedGramFirstMoment" -> prGram1, "ProjectedGramSecondMoment" -> prGram2, "RotationCoefficients"
     -> <|"a" -> prA, "b" -> prB|>, "FirstMomentEpsilonSeries" -> prGram1Series, "SecondMomentEpsilonSeries"
     -> prGram2Series, "HatFirstMoment" -> prHatGram1, "BarHatSecondMoment" -> prBarHatGram2, "HatHatSecondMoment"
     -> prHatHatGram2, "ThirdMomentCoefficients" -> prCoef3, "TwoMomentumGramMomentsThroughDegreeThree"
     -> prGramMoments, "OldFormalDProjectorCompatibleWithoutConversion" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> prChecks|>;

prResultPath = FileNameJoin[{prOut, "projector_rotations.wl"}];

(* Exports: computed records *)

Put[prResult, prResultPath];

Export[FileNameJoin[{prOut, "projector_rotation_checks.json"}], <|"Scope" -> "Exact physical projector normalization and first two global rotational moments; no four-loop integral",
     "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion,   "Checks" -> prChecks, "AllPassed"
    -> And @@ Values[prChecks]|>, "RawJSON"];

Print["BMHV projector norms: ", {prMass, prMomentum}];

Print["BMHV rotation checks: ", prChecks];

If[!And @@ Values[prChecks],
    Exit[2]
];
