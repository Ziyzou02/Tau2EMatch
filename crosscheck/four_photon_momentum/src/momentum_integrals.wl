(* Direct photon diagrams with n+1 propagators and n vector vertices.
   Q_j=sum_(i<=j) q_i, Q_0=0. For one ordering the matrix chain is
      N(k+Q_n) slash(eps_n) ... slash(eps_1) N(k).
   Combining denominators with x_0+...+x_n=1 and shifting k gives
      Delta=M^2-lambda^2 V, V=sum_j x_j Q_j^2-Qbar^2,
      v_j=Q_j-Qbar, Qbar=sum_j x_j Q_j.
   Numerators are slash(k)+M+lambda slash(v_j).
   Taylor terms in lambda are integrated as ordinary massive vacuum
   integrals; no heat kernel, constant-field propagator or known matching
   coefficient enters the calculation. The leading degree is n.

   Wick rotation and all propagator/vertex phases give +eOS^n for this
   open coincidence matrix: i^(n+1) i^n i (-1)^(n+1)=+1.
   The closed-fermion Wick signs are applied only at the contact/EDM end. *)

mcSimplex[poly_, variables_List] := Module[{rules, n = Length[variables]},
    rules = CoefficientRules[Expand[poly], variables];
    Total[(Last[#] Times @@ (Factorial /@ First[#]) /
        Factorial[n + Total[First[#]]]) & /@ rules]
];

(* Exact radial integral, divided by exp[(gamma_E+Lmu)eps] Gamma[eps]
   /(16 pi^2), with M=1. Powers of M are restored by dimensional counting.
   Integral (k_E^2)^r/(k_E^2+1)^N gives the expression below. *)
mcRadialReduced[den_Integer, rank_Integer] :=
    Pochhammer[2 - eps, rank] Pochhammer[eps, den - 2 - rank] / Gamma[den];

(* The two loop slashes have Euclidean covariance -g^{mu nu} k_E^2/D.
   For a barred matrix A, gammahat^mu A gammahat_mu=(D-4) gamma5 A gamma5.
   This retains BMHV contributions multiplying divergent radial integrals. *)
mcPairNumerator[word_List] := Module[{positions, left, middle, right},
    positions = Flatten[Position[word, mcLoop, {1}]];
    If[Length[positions] =!= 2, Print["Expected two loop slashes."]; Exit[2]];
    left = mcWord[Take[word, positions[[1]] - 1]];
    middle = mcWord[Take[word, {positions[[1]] + 1, positions[[2]] - 1}]];
    right = mcWord[Drop[word, positions[[2]]]];
    -left . (Sum[mcEta[[a]] mcGamma[[a]] . middle . mcGamma[[a]], {a, 4}] -
        2 eps mcGamma5 . middle . mcGamma5) . right
];

(* Fourth moments are needed only for checks of lower Taylor orders.
   Sum the three angular pairings. Each dummy index is either barred or
   hatted. For two hatted pairs, noncrossing words give h^2 while the
   crossing word gives h(2-h), h=D-4. Barred-word signs are reproduced by
   inserting gamma5 at the hatted slots. The two Wick-rotation minus signs
   cancel. The angular denominator D(D+2) is applied by the caller. *)
mcFourNumerator[word_List] := mcFourNumerator[word] = Module[
    {positions, pairings, result = mcZeroMatrix, assign, hatDimension = -2 eps,
     first, second, hatWeight},
    positions = Flatten[Position[word, mcLoop, {1}]];
    If[Length[positions] =!= 4, Print["Expected four loop slashes."]; Exit[2]];
    pairings = {{{1, 2}, {3, 4}}, {{1, 3}, {2, 4}}, {{1, 4}, {2, 3}}};
    Do[
        first = positions[[pairing[[1]]]];
        second = positions[[pairing[[2]]]];
        assign[a_, b_] := mcWord[ReplacePart[word, Join[
            (# -> a) & /@ first, (# -> b) & /@ second]]];
        result += Sum[mcEta[[a]] mcEta[[b]] assign[mcGamma[[a]], mcGamma[[b]]],
            {a, 4}, {b, 4}];
        result += hatDimension Sum[mcEta[[a]] (assign[mcGamma5, mcGamma[[a]]] +
            assign[mcGamma[[a]], mcGamma5]), {a, 4}];
        hatWeight = If[pairing === {{1, 3}, {2, 4}},
            hatDimension (2 - hatDimension), hatDimension^2];
        result += hatWeight assign[mcGamma5, mcGamma5],
        {pairing, pairings}];
    mcSimplifyMatrix[result]
];

mcChain[shifted_List, polarizations_List, externalSlots_List, loopSlots_List] :=
    Module[{n = Length[polarizations], word = {}, numerator},
        Do[
            numerator = Which[
                MemberQ[externalSlots, j], mcSlash[shifted[[j + 1]]],
                MemberQ[loopSlots, j], mcLoop,
                True, mcOne];
            AppendTo[word, numerator];
            If[j > 0, AppendTo[word, mcSlash[polarizations[[j]]]]],
            {j, n, 0, -1}];
        word
    ];

mcOrderedRecords = {};
mcOrderedCore[qs_List, pols_List, degree_Integer] :=
    mcOrderedCore[qs, pols, degree] = Module[
        {n = Length[qs], slots, shifts, parameters, mean, shifted, variance,
         total = mcZeroMatrix, externalDegree, den, binomial, available,
         word, radial, numerator, matrix, dimensionCheck = True},
        slots = Range[0, n];
        shifts = Prepend[Accumulate[qs], ConstantArray[0, 4]];
        parameters = Array[xx, n];
        mean = Sum[parameters[[j]] shifts[[j + 1]], {j, n}];
        shifted = (# - mean) & /@ shifts;
        variance = Expand[Sum[parameters[[j]] mcDot4[shifts[[j + 1]], shifts[[j + 1]]],
            {j, n}] - mcDot4[mean, mean]];
        Do[
            externalDegree = degree - 2 s;
            den = n + 1 + s;
            binomial = Factorial[n] Pochhammer[n + 1, s] / Factorial[s];
            Do[
                available = Complement[slots, externalSlots];
                If[Length[available] > 4,
                    Print["This Taylor order exceeds rank-four reduction."]; Exit[2]];
                Do[
                    word = mcChain[shifted, pols, externalSlots, loopSlots];
                    Switch[Length[loopSlots],
                        0,
                        numerator = mcWord[word];
                        radial = mcRadialReduced[den, 0],
                        2,
                        numerator = mcPairNumerator[word];
                        radial = Cancel[mcRadialReduced[den, 1] / (4 - 2 eps)],
                        4,
                        numerator = mcFourNumerator[word];
                        radial = Cancel[mcRadialReduced[den, 2] /
                            ((4 - 2 eps) (6 - 2 eps))]
                    ];
                    total += binomial variance^s radial numerator;
                    dimensionCheck = dimensionCheck &&
                        (Length[available] - Length[loopSlots] + 4 + Length[loopSlots] -
                            2 den === 3 - n - degree),
                    {loopSlots, Join[{{}}, Subsets[available, {2}], Subsets[available, {4}]]}],
                {externalSlots, Subsets[slots, {externalDegree}]}],
            {s, 0, Floor[degree / 2]}];
        matrix = mcSimplifyMatrix[Map[mcSimplex[#, parameters] &, total, {2}]];
        AppendTo[mcOrderedRecords, <|"Momenta" -> qs, "Polarizations" -> pols,
            "ExternalMomentumDegree" -> degree, "Variance" -> variance,
            "ReducedIntegratedMatrix" -> matrix, "MassDimensionCheck" -> dimensionCheck|>];
        matrix
    ];

mcBlockCore[qs_List, pols_List, degree_Integer] :=
    mcBlockCore[qs, pols, degree] = mcSimplifyMatrix[Total[
        (mcOrderedCore[qs[[#]], pols[[#]], degree] &) /@ Permutations[Range[Length[qs]]]]];
mcBlock[qs_List, pols_List] := With[{n = Length[qs]},
    eOS^n M^(3 - 2 n) Exp[(EulerGamma + Lmu) eps] Gamma[eps] /
        (16 Pi^2) mcBlockCore[qs, pols, n]
];
