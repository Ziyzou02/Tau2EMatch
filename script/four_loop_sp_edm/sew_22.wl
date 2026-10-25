(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual electron sewing of the scalar/pseudoscalar 2+2 tau triangles.
   The reduced two-triangle form uses the finite-4D half-factor. Its complete
   D-dimensional four-loop scheme equivalence remains conditional until the
   outer pole and evanescent audit is complete. No closed matching constant
   is claimed by the scalar representation generated here. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCClearScalarProducts[];

(* Calculation *)

sewRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

sewOut = FileNameJoin[{sewRoot, "numer_out", "four_loop_sp_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{sewRoot, "script", "three_loop_tau_edm", "amplitudes.wl"}]];

sewTri = Get[FileNameJoin[{sewOut, "two_photon_triangles.wl"}]];

(* Calculation *)


sewP = FourLoop`ThreeLoopEDMAmplitude`p;

sewQ = FourLoop`ThreeLoopEDMAmplitude`q;

sewM = FourLoop`ThreeLoopEDMAmplitude`m;

sewK1 = FourLoop`ThreeLoopEDMAmplitude`k1;

sewK2 = FourLoop`ThreeLoopEDMAmplitude`k2;

sewMu = FourLoop`ThreeLoopEDMAmplitude`mu;

sewMom = {sewK1, sewK2, -sewK1 - sewK2};

sewNu = {"nu1", "nu2", "nu3"};

SPD[sewK1, sewK1] = x;
SPD[sewK2, sewK2] = y;
SPD[sewK1, sewK2] = z;

sewSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

sewSlash[0] = 0;
sewSlash[a_] :=
    GSD[a];

sewEps[a_, b_, v_, w_, tag_String] :=
    FourLoop`ThreeLoopEDMAmplitude`EpsD[a, b, tag <> "a", tag <> "b"] FVD[v, tag <> "a"] FVD[
        w, tag <> "b"];

sewT1[a_, b_, u_, v_] :=
    sewSp[u, v] MTD[a, b] - FVD[v, a] FVD[u, b];

sewT2[a_, b_, u_, v_] :=
    sewSp[u, u] sewSp[v, v] MTD[a, b] + sewSp[u, v] FVD[u, a] FVD[v, b] - sewSp[v, v] FVD[u,
         a] FVD[u, b] - sewSp[u, u] FVD[v, a] FVD[v, b];

sewTriangleHeavy[i_Integer] :=
    Module[{jk, j, k, ki, kj, kk, tag},
        jk = Complement[Range[3], {i}];
        {j, k} = jk;
        {ki, kj, kk} = sewMom[[{i, j, k}]];
        tag = "eps22_" <> ToString[i] <> "_";
(* SS, PS: soft scalar/pseudoscalar form factors. FP, F1, F2: full
   two-offshell-photon form factors. Both photon orders already included. *)
        -SS[i] FP[i] (sewSp[sewQ, ki] MTD[sewMu, sewNu[[i]]] - FVD[ki, sewMu] FVD[sewQ, sewNu
            [[i]]]) sewEps[sewNu[[j]], sewNu[[k]], kj, kk, tag] - PS[i] (F1[i] sewT1[sewNu[[j]], sewNu[[
            k]], kj, kk] + F2[i] sewT2[sewNu[[j]], sewNu[[k]], kj, kk]) sewEps[sewMu, sewNu[[i]], sewQ,
             ki, tag]
    ];

sewHeavy = Table[sewTriangleHeavy[i], {i, 3}];

sewElectronJets[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -sewMom[[order[[1]]]];
        h2 = -sewMom[[order[[1]]]] - sewMom[[order[[2]]]];
        {d1, d2} = sewSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ sewNu[[order]];
        w0 = g3 . sewSlash[h2] . g2 . sewSlash[h1] . g1;
        <|"Mass" -> sewM (g3 . g2 . sewSlash[h1] . g1 + g3 . sewSlash[h2] . g2 . g1) / (d1
            d2), "Momentum" -> (g3 . sewSlash[sewP] . g2 . sewSlash[h1] . g1 + g3 . sewSlash[h2] . g2 .
             sewSlash[sewP] . g1) / (d1 d2) - 2 w0 (sewSp[h1, sewP] / d1 + sewSp[h2, sewP] / d2) / (d1
            d2)|>
    ];

sewPhotonDen = Times @@ (sewSp[#, #]& /@ sewMom);

sewOrders = Permutations[Range[3]];

sewRecords = {};

sewStarted = AbsoluteTime[];

Do[
    sewJet = sewElectronJets[order];
    Do[
        sewCoefficients =
            Association @
                Table[
                    sewCoefficient = sewHeavy[[i]] sewJet[sector] / sewPhotonDen;
                    sewT0 = AbsoluteTime[];
                    sewProjected = Together[FourLoop`ThreeLoopEDMAmplitude`ProjectEDM[sewCoefficient,
                         sector]];
                    sewElapsed = AbsoluteTime[] - sewT0;
                    Print["22 partition ", i, " electron ", order, " ", sector, " projected in ",
                         sewElapsed, " s; leaves ", LeafCount[sewProjected]];
                    sector -> sewProjected,
                    {sector, {"Mass", "Momentum"}}
                ];
        AppendTo[sewRecords, <|"ID" -> "22-" <> ToString[i] <> "-" <> StringJoin[ToString /@
             order], "SoftPhotonPort" -> i, "FullPhotonPair" -> Complement[Range[3], {i}], "ElectronOrder"
             -> order, "ElectronOrderingCompensation" -> 1/6, "ProjectedMass" -> sewCoefficients["Mass"
            ], "ProjectedMomentum" -> sewCoefficients["Momentum"]|>],
        {i, 3}
    ],
    {order, sewOrders}
];

sewSumMass = Together[Total[Lookup[sewRecords, "ProjectedMass"]] / 6];

sewSumMomentum = Together[Total[Lookup[sewRecords, "ProjectedMomentum"]] / 6];

sewKernels = Flatten[Table[{SS[i] FP[i], PS[i] F1[i], PS[i] F2[i]}, {i, 3}]];

sewAllowedScalar[expr_] :=
    FreeQ[expr, _DiracGamma | _DiracTrace | _LorentzIndex | _Momentum | _FourLoop`ThreeLoopEDMAmplitude`EpsD
        ];

sewCoverage = Length[sewRecords] === 18 && Length[DeleteDuplicates[Lookup[sewRecords, "ID"]
    ]] === 18;

sewTerms = Association @ Table[ToString[kernel, InputForm] -> <|"Mass" -> Together[Coefficient[
    sewSumMass, kernel]], "Momentum" -> Together[Coefficient[sewSumMomentum, kernel]]|>, {kernel,
     sewKernels}];

sewReconstruction = Together[sewSumMass - Total[MapThread[#1 #2["Mass"]&, {sewKernels, Values[
    sewTerms]}]]] === 0 && Together[sewSumMomentum - Total[MapThread[#1 #2["Momentum"]&, {sewKernels,
     Values[sewTerms]}]]] === 0;

(* Physical phase before the two outer loop measures. Heavy one-loop
   i/(16pi^2) factors have already been stripped in the triangle functions. *)

sewPhase = -I ee^7 CSP / (2 (16 Pi^2) ^ 2);

sewDefinitions =
    Flatten[
        Table[
            With[{jk = Complement[Range[3], {i}]},
                With[{si = sewSp[sewMom[[i]], sewMom[[i]]], sj = sewSp[sewMom[[jk[[1]]]], sewMom
                    [[jk[[1]]]]], sk = sewSp[sewMom[[jk[[2]]]], sewMom[[jk[[2]]]]], tpair = sewSp[sewMom[[jk[[1
                    ]]]], sewMom[[jk[[2]]]]]},
                    {SS[i] -> (sewTri["SoftScalarPVExactD"] /. s -> si), PS[i] -> -8 M C0[0,
                         si, si, M^2, M^2, M^2], FP[i] -> -8 M C0[sj, sk, si, M^2, M^2, M^2], F1[i] -> (sewTri["ScalarFormFactorsPV"
                        ][[1]] /. {sa -> sj, sb -> sk, kab -> tpair}), F2[i] -> (sewTri["ScalarFormFactorsPV"][[2]]
                         /. {sa -> sj, sb -> sk, kab -> tpair})}
                ]
            ],
            {i, 3}
        ]
    ];

sewChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All18PartitionElectronLabels"
     -> sewCoverage, "ProjectedMassIsPureScalar" -> sewAllowedScalar[sewSumMass], "ProjectedMomentumIsPureScalar"
     -> sewAllowedScalar[sewSumMomentum], "ThreeKernelProductsPerPartition" -> sewReconstruction,
     "BothLightSectorsRetained" -> sewSumMass =!= 0 && sewSumMomentum =!= 0|>;

(* Exports: computed records *)

Put[<|"ConditionalScope" -> "Finite-4D two-triangle representation; complete D evanescent equivalence awaits outer pole audit",
     "Records" -> sewRecords, "KernelCoefficientTable" -> sewTerms, "TotalMass" -> sewSumMass,
    "TotalMomentum" -> sewSumMomentum, "SubloopDefinitions" -> sewDefinitions, "PhysicalPhase"
    -> sewPhase, "OuterMeasure" -> HoldForm[muR ^ (4 eps) d^D k1 d^D k2 / (2 Pi) ^ (2 D)], "Checks"
     -> sewChecks|>, FileNameJoin[{sewOut, "sewn_22_scalar.wl"}]];

Export[FileNameJoin[{sewOut, "sewn_22_checks.json"}], <|"WolframVersion" -> $Version, "FeynCalcVersion"
     -> $FeynCalcVersion, "TotalSeconds" -> AbsoluteTime[] - sewStarted, "Checks" -> sewChecks,
     "AllPassed" -> And @@ Values[sewChecks], "Scope" -> "Actual D-dimensional electron traces and dual-EDM projection of the conditional finite-4D two-triangle heavy representation. Remaining outer scalar integrals not evaluated.",
     "RepresentationStatus" -> "Conditional until full four-loop UV/IR and rank-four evanescent audit",
     "ParticleMomenta" -> "k1,k2,k3=-k1-k2 flow from electron to tau; soft triangle uses q_e,-k_i, full pair -k_j,-k_k. Explicit q_e coefficient retained before static limit.",
     "Compensation" -> "Both photon orders included inside each triangle. All 6 electron orders are summed with 1/3!, together with 3 unordered partitions.",
     "PhysicalPhase" -> ToString[sewPhase, InputForm]|>, "RawJSON"];

Print["22 sewing checks: ", sewChecks];

If[!And @@ Values[sewChecks],
    Exit[1]
];
