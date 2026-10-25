(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Convert the actual frozen internal-photon 1+3 scalar representatives into
   the genuine four-loop vacuum family. The local mixing subtraction stays a
   separate three-loop integral. No reduction or master value is supplied. *)

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

FourLoop`FourLoopSPVacuum`Integral::usage = "Integral[{n1,...,n10}] is the physical normalized Minkowski four-loop vacuum integral in the explicitly recorded denominator order.";

Module[{root, out, oldSrc, oldOut, inventory, weightedAudit, weighted, contraction, oldAudit,
     oldCanonicalAudit, frozen, ids, sectors, rawPath, vacuumPath, raw, canonical, kernel, weightedRecord,
     frozenEntry, canonicalAuditEntry, localDtau, localCharge, mass, kOne, kTwo, tauLoop, sourceK,
     sourceFactor, zz, oldSPRules, inverse, canonicalChecks = {}, internal = {}, external = {},
     key, perm, changed, bareFour, localCT, indexUnion, physicalVectors, masses,
     pairs, ss, square, denominators, coefficientMatrix, physicalMatrix, cTransform, cDenominators,
     cDenominatorCheck, cJacobian, mappedBubbleCheck, inverseRules, reconstruction, monomials,
    entryIndices, normalizedKernel, coefficients, coefficientChecks, completeIndices, scale, shapeCheck,
     rows, checks, data, json, elapsed, started, newIntegralHead, expectedIDs},

    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    oldSrc = FileNameJoin[{root, "script", "three_loop_tau_edm"}];
    oldOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];


    (* Imports: packages and retained inputs *)

    inventory = Import[FileNameJoin[{out, "diagram_inventory.json"}], "RawJSON"];
    weightedAudit = Import[FileNameJoin[{out, "weighted_13_checks.json"}], "RawJSON"];
    weighted = Get[FileNameJoin[{out, "weighted_13_integrands.wl"}]];
    contraction = Import[FileNameJoin[{out, "contractions_checks.json"}], "RawJSON"];
    oldAudit = Import[FileNameJoin[{oldOut, "reproduction_checks.json"}], "RawJSON"];
    oldCanonicalAudit = Import[FileNameJoin[{oldOut, "vacuum_family.json"}], "RawJSON"];
    If[!And[TrueQ[inventory["AllPassed"]], TrueQ[weightedAudit["AllPassed"]], TrueQ[weighted[
        "AllPassed"]], TrueQ[contraction["AllPassed"]], And @@ Values[oldAudit["Checks"]]],
        Print["Required source or old scalar audit is incomplete."];
        Exit[2]
    ];

    Get[FileNameJoin[{oldSrc, "amplitudes.wl"}]];
    {localDtau, localCharge, mass, tauLoop, kOne, kTwo} = {FourLoop`ThreeLoopEDMAmplitude`dtau,
         FourLoop`ThreeLoopEDMAmplitude`ee, FourLoop`ThreeLoopEDMAmplitude`M, FourLoop`ThreeLoopEDMAmplitude`ell,
         FourLoop`ThreeLoopEDMAmplitude`k1, FourLoop`ThreeLoopEDMAmplitude`k2};

    (* Calculation *)

    sourceK = FourLoop`FourLoopSPWeighted`eOS mass FourLoop`FourLoopSPWeighted`cSP / (8 Pi^
        2);
    sourceFactor = 2 I FourLoop`FourLoopSPWeighted`eOS mass FourLoop`FourLoopSPWeighted`cSP
        ;

    ids = DeleteDuplicates[Lookup[weighted["RepresentativeRecords"], "ID"]];
    sectors = {"mass", "momentum"};
    zz = Table[Symbol["FourLoop`FourLoopSPVacuum`z" <> ToString[i]], {i, 10}];
    oldSPRules = FCI /@ {SPD[kOne], SPD[kTwo], SPD[kOne, kTwo], SPD[tauLoop], SPD[tauLoop,
        kOne], SPD[tauLoop, kTwo]};
    oldSPRules = Thread[oldSPRules -> {zz[[1]], zz[[2]], (zz[[3]] - zz[[1]] - zz[[2]]) / 2,
         zz[[4]] + mass^2, (zz[[5]] - zz[[4]] - zz[[1]]) / 2, (zz[[6]] - zz[[5]] + zz[[1]] - zz[[3]]
        ) / 2}];
    inverse[expr_] := expr /. FourLoop`VacuumFamily`Integral[ind_List] :> Times @@ MapThread[
        Power, {Take[zz, 6], -ind}];
(* Independent routing proof, using ten independent scalar coordinates.
   Ordered loop vectors are {ell,r,k1,k2}. *)
    pairs = Flatten[Table[{i, j}, {i, 4}, {j, i, 4}], 1];
    ss = Table[Symbol["FourLoop`FourLoopSPVacuum`s" <> ToString[i]], {i, 10}];
    square[v_List] :=
        Total[
            MapThread[
                If[#1[[1]] === #1[[2]],
                    v[[#1[[1]]]] ^ 2 #2,
                    2 v[[#1[[1]]]] v[[#1[[2]]]] #2
                ]&,
                {pairs, ss}
            ]
        ];
    physicalVectors = {{0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 1, 1}, {1, 0, 0, 0}, {1, 0, 1, 0},
         {1, 0, 1, 1}, {0, 1, 0, 0}, {0, 1, 1, 0}, {1, -1, 0, 0}, {0, 1, 0, -1}};
    masses = {0, 0, 0, mass^2, mass^2, mass^2, mass^2, mass^2, 0, 0};
    denominators = MapThread[square[#1] - #2&, {physicalVectors, masses}];
    coefficientMatrix = Table[Coefficient[denominators[[i]], ss[[j]]], {i, 10}, {j, 10}];
    physicalMatrix = Take[coefficientMatrix, 8];
    cTransform = {{-1, 0, -1, -1}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}};
    cDenominators = MapThread[square[#1 . cTransform] - #2&, {Take[physicalVectors, 6], Take[
        masses, 6]}];
    perm = {2, 1, 3, 6, 5, 4};
    cDenominatorCheck = And @@ (TrueQ[# === 0]& /@ Expand[cDenominators - denominators[[perm
        ]]]);
    cJacobian = Det[cTransform];
    mappedBubbleCheck = Expand[square[{0, 1, 0, 1} . cTransform] - square[{0, 1, 1, 0}]] ===
         0;
    inverseRules = First[Solve[Thread[denominators == zz], ss]];
    reconstruction = Together[denominators /. inverseRules] === zz;
    started = AbsoluteTime[];
    Do[
        key = id <> "_" <> sector;
        rawPath = FileNameJoin[{oldOut, key <> ".wl"}];
        vacuumPath = FileNameJoin[{oldOut, key <> "_vacuum.wl"}];

        canonicalAuditEntry = SelectFirst[oldCanonicalAudit["Results"], #["Input"] === key
            <> ".wl"&, Missing["Absent"]];
        weightedRecord = SelectFirst[weighted["RepresentativeRecords"], #["ID"] === id && #[
            "Sector"] === sector&, Missing["Absent"]];
        If[!And[AssociationQ[canonicalAuditEntry], AssociationQ[
            weightedRecord]],
            Print["Required canonical input is missing: ", key];
            Exit[4]
        ];

        (* Imports: packages and retained inputs *)

        raw = Get[rawPath];
        canonical = Get[vacuumPath];

        (* Calculation *)

        kernel = Cancel[canonical / localDtau] /. localCharge -> FourLoop`FourLoopSPWeighted`eOS
            ;
        monomials = DeleteDuplicates[Cases[canonical, _FourLoop`VacuumFamily`Integral, Infinity
            ]];
        rows = <|"Key" -> key, "OriginalCanonicalAuditPassed"
             -> TrueQ[canonicalAuditEntry["ExactReconstructionPassed"]], "ExactCanonicalInverseMatchesActualRawScalar"
             -> Together[inverse[canonical] - (ExpandScalarProduct[raw] /. oldSPRules)] === 0, "ActualWeightedOuterKernelMatchesRawScalar"
             -> Together[weightedRecord["OuterScalarKernelWithoutDtau"] - (Cancel[raw / localDtau] /. localCharge
             -> FourLoop`FourLoopSPWeighted`eOS)] === 0, "CanonicalIntegralSumLinear" -> Together[canonical
             - Total[(Coefficient[canonical, #] #)& /@ monomials]] === 0, "CanonicalCoefficientsAreScalar"
             -> FreeQ[canonical, _FeynCalc`Pair | _FeynCalc`DiracTrace | _FeynCalc`LorentzIndex], "ExactDKept"
             -> !FreeQ[kernel, D]|>;
        AppendTo[canonicalChecks, rows];
        If[!And @@ Values[KeyDrop[rows, "Key"]],
            Print["Canonical reconstruction failed: ", key];
            Exit[6]
        ];

        localCT = sourceK / FourLoop`FourLoopSPWeighted`eps kernel;
        If[StringStartsQ[id, "A-"],
            AppendTo[external, <|"ID" -> id, "Sector" -> sector, "Role" -> "Factorized external photon bubble; evaluated in external_bubble_analytic.wl, not embedded in this four-loop family",
                 "OriginalCanonicalInput" -> FileNameTake[vacuumPath]|>];

            Continue[]
        ];
        changed =
            If[StringStartsQ[id, "C-"],
                kernel /. FourLoop`VacuumFamily`Integral[ind_List] :> FourLoop`FourLoopSPVacuum`Integral[
                    Join[ind[[perm]], {1, 1, 0, 0}]],
                kernel /. FourLoop`VacuumFamily`Integral[ind_List] :> FourLoop`FourLoopSPVacuum`Integral[
                    Join[ind, {1, 1, 0, 0}]]
            ];
        bareFour = sourceFactor changed;
        entryIndices = DeleteDuplicates[Cases[bareFour, FourLoop`FourLoopSPVacuum`Integral[
            ind_List] :> ind, Infinity]];
        coefficients = (Together[Coefficient[bareFour, FourLoop`FourLoopSPVacuum`Integral[#
            ]]]&) /@ entryIndices;
        coefficientChecks = <|"AllIndicesHaveTenEntries" -> And @@ (Length[#] === 10& /@ entryIndices
            ), "ActualBubblePowersOneAndAuxiliaryPowersZero" -> And @@ (Take[#, -4] === {1, 1, 0, 0}& /@
             entryIndices), "NoOldIntegralHeadRemainsInFourLoopSum" -> FreeQ[bareFour, _FourLoop`VacuumFamily`Integral
            ], "BareCoefficientsRealBeforeWickRotation" -> FreeQ[coefficients, _Complex], "MassHomogeneousKernelDimensionZero"
             -> And @@ MapThread[Together[(#1 /. mass -> scale mass) / #1] === scale ^ (2 Total[#2] - 16
            )&, {coefficients, entryIndices}]|>;
        If[!And @@ Values[coefficientChecks],
            Print["Four-loop family conversion failed: ", key, " ", coefficientChecks];
            Exit[7]
        ];
        AppendTo[
            internal,
            <|
                "ID" -> id,
                "Sector" -> sector,
                "OriginalIDsRepresented" -> weightedRecord["OriginalIDsRepresented"],
                "IntegralMultiplicity" -> 2,
                "FourLoopIntegralSum" -> bareFour,
                "LocalMixingCountertermThreeLoopSum" -> localCT,
                "MappedOuterIndices" ->
                    If[StringStartsQ[id, "C-"],
                        perm,
                        Range[6]
                    ],
                "VacuumVariableTransformation" ->
                    If[StringStartsQ[id, "C-"],
                        "old ell=-ell-k1-k2; old k1=k2; old k2=k1; source bubble r unchanged"
                            ,
                        "Identity"
                    ],
                "FourLoopIndexCount" -> Length[entryIndices],
                "FourLoopIndices" -> entryIndices,
                "RawScalarInput" -> FileNameTake[rawPath],
                "CanonicalInput" -> FileNameTake[vacuumPath],
                "Checks" -> coefficientChecks
            |>
        ],
        {id, ids},
        {sector, sectors}
    ];
    elapsed = AbsoluteTime[] - started;
    indexUnion = Sort[DeleteDuplicates[Flatten[Lookup[internal, "FourLoopIndices"], 1]]];
    expectedIDs = Join[("B-" <> StringJoin[ToString /@ #]& /@ Permutations[{1, 2, 3}]), {"C-123",
         "C-132", "C-213"}];
    checks = <|"DrawnInventoryPassed" -> TrueQ[inventory["AllPassed"]], "WeightedSourceAuditPassedAndCurrent"
         -> TrueQ[weightedAudit["AllPassed"]], "All24OriginalCanonicalReconstructionsExact" -> Length[
        canonicalChecks] === 24 && And @@ Flatten[Values[KeyDrop[#, "Key"]]& /@ canonicalChecks], "Actual18InternalSourceRecords"
         -> Length[internal] === 18, "EveryInternalIDPresentTwiceForLightSectors" -> Sort[Lookup[internal,
         "ID"]] === Sort[Join[expectedIDs, expectedIDs]], "SixExternalRepresentativeRecordsKeptSeparate"
         -> Length[external] === 6, "PhysicalFamilyRankEight" -> MatrixRank[physicalMatrix] === 8,
        "TenQuadraticCoordinatesIndependent" -> MatrixRank[coefficientMatrix] === 10, "TenCoordinateInverseReconstructionExact"
         -> reconstruction, "CSourceActualSixQuadraticDenominatorsMap" -> cDenominatorCheck, "CSourceActualBubbleAttachedToPhotonOne"
         -> mappedBubbleCheck, "CSourceVacuumChangeHasUnitJacobian" -> cJacobian === 1, "ExactSourceBubblePhysicalPrefactor"
         -> Together[sourceFactor I / (16 Pi^2) + sourceK] === 0, "EveryFourLoopConversionCheckPassed"
         -> And @@ Flatten[Values[#["Checks"]]& /@ internal], "FourLoopIndexUnionNonempty" -> Length[
        indexUnion] > 0|>;
    data = <|"Scope" -> "Actual four-loop bare 1+3 internal-source vacuum integral sums and separate local mixing counterterms; no reduction or integration result",
         "IntegralHead" -> "FourLoop`FourLoopSPVacuum`Integral", "LoopVectorOrder" -> {"ell", "r",
        "k1", "k2"}, "DenominatorOrder" -> {"k1^2", "k2^2", "(k1+k2)^2", "ell^2-M^2", "(ell+k1)^2-M^2",
         "(ell+k1+k2)^2-M^2", "r^2-M^2", "(r+k1)^2-M^2", "(ell-r)^2", "(r-k2)^2"}, "PropagatorVectors"
         -> physicalVectors, "ScalarProductPairOrder" -> pairs, "ScalarProductCoordinateMatrix" ->
        coefficientMatrix, "ScalarProductInverseRules" -> inverseRules, "NormalizedLoopMeasure" ->
        "Integral[n] = product over4loops [(e^gamma_E/(4 Pi))^eps muR^(2 eps) d^Dk/(2 Pi)^D] product_j(D_j+i0)^(-n_j), D=4-2 eps. Auxiliary coordinates have index0 in all assembled source inputs.",
         "SourceBubblePhysicalRelation" -> "B_D(t)=16 Pi^2/i times the normalized physical one-loop scalar integral of two equal-mass propagators. Thus dtau -> +2 i eOS M cSP times that scalar integral for the bare source; the local counterterm remains +eOS M cSP/(8 Pi^2 eps) in the three-loop family.",
         "BareSourcePrefactor" -> sourceFactor, "WickRotation" -> "The four-loop integral has factor i^4 (-1)^Total[n] relative to its Euclidean denominator integral. SourceFactor=+2i eOS M cSP multiplies the original iM scalar; its extra i is retained. Do not insert the old three-loop i^3 master phase into this family.",
         "ElectronMassMatching" -> "Outer projection already extracted qm and qp sectors; electron m_e and their original matching weights are reinstated by the later matching stage, exactly as in the audited three-loop calculation.",
         "CSourceTransformation" -> cTransform, "InternalRecords" -> internal, "ExternalFactorizedRecords"
         -> external, "DistinctFourLoopIndexUnion" -> indexUnion, "DistinctFourLoopIndexCount" -> Length[
        indexUnion], "DistinctPhysicalSectorPatterns" -> Sort[DeleteDuplicates[(Boole[# > 0]& /@ #)&
         /@ indexUnion]], "MaximumPropagatorPowers" -> (Max /@ Transpose[indexUnion]), "MinimumPropagatorPowers"
         -> (Min /@ Transpose[indexUnion]), "CanonicalInputChecks" -> canonicalChecks, "OriginalIDMap"
         -> weighted["OriginalIDMap"], "CountertermRole" -> "Three-loop local tau dipole mixing subtraction, kept separate to cancel the source subdivergence after regulated integral assembly. No local subtraction is silently inserted into a four-loop integral index.",
         "FullFiniteFourLoopMatchingComputed" -> False, "TwoPlusTwoSourceIncluded" -> False, "Checks" -> checks, "AllPassed" ->
         And @@ Values[checks], "AssemblyWallSeconds" -> elapsed, "WolframVersion" -> $Version|>;
    Block[{$ContextPath = {"System`"}, $Context = "Global`"},

        (* Exports: computed records *)

        Put[data, FileNameJoin[{out, "vacuum_13_family.wl"}]]
    ];
    json = KeyDrop[data, {"InternalRecords", "ScalarProductInverseRules", "BareSourcePrefactor"
        }];
    AssociateTo[json, {"BareSourcePrefactor" -> ToString[sourceFactor, InputForm]}];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "vacuum_13_checks.json"}], json, "RawJSON"];
    Print["Actual four-loop internal source records: ", Length[internal], "; distinct indices: ",
         Length[indexUnion]];
    Print["Vacuum family checks: ", Count[Values[checks], True], "/", Length[checks], "; seconds ",
         elapsed];
    If[!data["AllPassed"],
        Print[Select[checks, !TrueQ[#]&]];
        Exit[8]
    ];
];
