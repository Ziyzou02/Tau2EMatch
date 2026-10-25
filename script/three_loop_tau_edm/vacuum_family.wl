(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact six-denominator conversion of all completed scalar projections.
   The inverse reconstruction is checked before exporting any integral sum. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, ll, k1, k2, mass, denVars, spRules, scalar, canonical, convert, inverse,
     files, results = {}, n, spMatrix, vectors, jacobian, ibp, unit, integral, z, monomials, denomRule,
     numRules, powers, constant, coeff, recordPath, scalarRecords, scalarCurrent, allFiles, outputFile},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "amplitudes.wl"}]];
    {ll, k1, k2, mass} = {FourLoop`ThreeLoopEDMAmplitude`ell, FourLoop`ThreeLoopEDMAmplitude`k1,
         FourLoop`ThreeLoopEDMAmplitude`k2, FourLoop`ThreeLoopEDMAmplitude`M};

    (* Calculation *)

    denVars = Table[Symbol["FourLoop`VacuumFamily`z" <> ToString[i]], {i, 6}];
    integral[indices_] := FourLoop`VacuumFamily`Integral[indices];
    spRules = {SPD[k1] -> denVars[[1]], SPD[k2] -> denVars[[2]], SPD[k1, k2] -> (denVars[[3
        ]] - denVars[[1]] - denVars[[2]]) / 2, SPD[ll] -> denVars[[4]] + mass^2, SPD[ll, k1] -> (denVars
        [[5]] - denVars[[4]] - denVars[[1]]) / 2, SPD[ll, k2] -> (denVars[[6]] - denVars[[5]] + denVars
        [[1]] - denVars[[3]]) / 2};
    spRules = (FCI[#[[1]]] -> #[[2]])& /@ spRules;
    convert[expr_] :=
        Module[{r, dr, nr},
            r = Together[ExpandScalarProduct[expr] /. spRules];
            If[!FreeQ[r, _Pair],
                Return[Failure["ScalarProductsRemain", <||>]]
            ];
            dr = CoefficientRules[Expand[Denominator[r]], denVars];
            If[Length[dr] =!= 1,
                Return[Failure["NonMonomialDenominator", <||>]]
            ];
            nr = CoefficientRules[Expand[Numerator[r]], denVars];
            Total[(Last[#] / Last[First[dr]]) integral[First[First[dr]] - First[#]]& /@ nr]

        ];
    inverse[expr_] := expr /. FourLoop`VacuumFamily`Integral[indices_List] :> Times @@ MapThread[
        Power, {denVars, -indices}];
    (* Current manifests select inputs; old globbed artifacts remain on disk. *)


    scalarRecords = Flatten[Lookup[Import[#, "RawJSON"], "Results", {}]& /@ FileNames["scalarization_*.json", out], 1];
    scalarCurrent = Select[scalarRecords, AssociationQ[#] &&
        StringMatchQ[Lookup[#, "Key", ""], RegularExpression["[ABCD]-[123]{3}_(mass|momentum)"]] &&
        With[{path = FileNameJoin[{out, #["Key"] <> ".wl"}]}, FileExistsQ[path] ] &];
    files = Sort[DeleteDuplicates[FileNameJoin[{out, #["Key"] <> ".wl"}]& /@ scalarCurrent]];
    If[files === {}, Print["No current-source scalarization inputs; regenerate compute_family.wl first"]; Exit[4]];
    allFiles = Select[FileNames["*-*_mass.wl", out] ~ Join ~ FileNames["*-*_momentum.wl", out],
        StringMatchQ[FileNameTake[#], RegularExpression["[ABCD]-[123]{3}_(mass|momentum)\\.wl"]]&];
    Do[

        (* Imports: packages and retained inputs *)

        scalar = Get[file];
        If[MemberQ[{Null, $Failed, $Aborted}, scalar],
            Print["Skipping uncomputed scalar: ", file];
            Continue[]
        ];
        If[!FreeQ[scalar, _DiracTrace | _DiracGamma | _LorentzIndex | _FourLoop`ThreeLoopEDMAmplitude`EpsD
            ],
            Print["Uncontracted tensor input: ", file];
            Exit[3]
        ];

        (* Calculation *)

        canonical = convert[scalar];
        If[FailureQ[canonical],
            Print[canonical];
            Exit[1]
        ];
        coeff = Together[inverse[canonical] - (ExpandScalarProduct[scalar] /. spRules)];
        If[coeff =!= 0,
            Print["Canonical conversion failed: ", file];
            Exit[2]
        ];

        (* Exports: computed records *)

        outputFile = FileNameJoin[{out, FileBaseName[file] <> "_vacuum.wl"}];
        Put[canonical, outputFile];
        AppendTo[results, <|"Input" -> FileNameTake[file], "Output" -> FileNameTake[outputFile], "ExactReconstructionPassed" -> True,
             "IntegralTerms" -> Length[DeleteDuplicates[Cases[canonical, _FourLoop`VacuumFamily`Integral,
             Infinity]]], "HomogeneousMassDimension" -> And @@ Cases[canonical, term : ((coef_.) FourLoop`VacuumFamily`Integral[
            idx_List]) :> Together[(coef /. mass -> scale mass) / coef] === scale ^ (2 Total[idx] - 13),
             {1}]|>],
        {file, files}
    ];
    (* Nine exact total-derivative identities for arbitrary propagator indices. *)
    n = Table[Symbol["FourLoop`VacuumFamily`n" <> ToString[i]], {i, 6}];
    vectors = {{0, 1, 0}, {0, 0, 1}, {0, 1, 1}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}};
    spMatrix = FCI[Outer[SPD, {ll, k1, k2}, {ll, k1, k2}]] /. spRules;
    unit[i_] := UnitVector[6, i];
    ibp =
        Flatten[
            Table[
                D KroneckerDelta[i, j] integral[n] -
                    Total[
                        Table[
                            jacobian = Expand[2 vectors[[t, i]] (spMatrix . vectors[[t]])[[
                                j]]];
                            n[[t]] ((jacobian /. Thread[denVars -> 0]) integral[n + unit[t]
                                ] + Sum[Coefficient[jacobian, denVars[[s]]] integral[n + unit[t] - unit[s]], {s, 6}]),
                            {t, 6}
                        ]
                    ],
                {i, 3},
                {j, 3}
            ]
        ];

    (* Exports: computed records *)

    Put[<|"DenominatorOrder" -> {"k1^2", "k2^2", "(k1+k2)^2", "ell^2-M^2", "(ell+k1)^2-M^2",
         "(ell+k1+k2)^2-M^2"}, "Indices" -> n, "IBPLeftHandSidesEqualZero" -> ibp|>, FileNameJoin[{
        out, "vacuum_ibp_identities.wl"}]];
    Export[FileNameJoin[{out, "vacuum_family.json"}], <|"CompletedScalarInputs" -> Length[results
        ], "Results" -> results, "IgnoredRetainedScalarFiles" -> (FileNameTake /@ Complement[allFiles, files]), "IBPIdentityCount" -> Length[ibp], "Status" -> "Canonical conversion and IBP identities only; reduction not performed"|>, "RawJSON"];

    Print["Converted ", Length[results], " scalar projections with exact reconstruction; generated 9 IBP identities."
        ];
];
