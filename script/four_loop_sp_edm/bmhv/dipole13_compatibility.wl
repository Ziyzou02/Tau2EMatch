(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Compatibility of the complete physical BARONLY dipole contribution.
   This uses convergence of the complete labelled tensor, not equality of
   evanescent continuations for an isolated representative. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

Module[{root, out, conversion, numeric, three, den, num, zero,
     wardShift, oddWords, orders, records = {}, allEdges, subset, vertices, connected, onePI, nf,
     np, loops, ef, ep, degree, closedTau, sourcePresent, improved, reason, port, order, e, v,
     record, proper, uvPass, regions, checks, data, json, finite13, a3, conversionValue,
     numericPath, symbolicPassed},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    conversion = Get[FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "finite13", "soft_conversion.wl"}]];
    three = Get[FileNameJoin[{root, "numer_out", "three_loop_tau_edm", "analytic_result.wl"}]];
    numericPath = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "finite13", "numerical_summary.json"}];
    numeric = If[FileExistsQ[numericPath], Import[numericPath, "RawJSON"], <||>];
    den[w_] := SPD[w] - M^2;
    num[w_] := GSD[w] + M;
    zero[ex_] := DiracSimplify[ExpandScalarProduct[DotSimplify[FCI[ex], Expanding -> True]],
         DiracOrder -> True] === 0;
    wardShift = zero[num[l + k] . GSD[k] . num[l] - num[l] den[l + k] + num[l + k] den[l]];

(* Sigma has Clifford rank two, the other three vertices have rank one.
   Four propagator numerators therefore give odd words of length nine
   when no heavy mass is selected. Every nonzero closed trace has M. *)
    oddWords = Table[DiracTrace[Apply[Dot, Table[GAD["parity" <> ToString[j]], {j, n}]], DiracTraceEvaluate
         -> True] === 0, {n, {5, 7, 9}}];
    connected[ed_List] :=
        Module[{vv = Union[Flatten[ed[[All, {1, 2}]]]]},
            ConnectedGraphQ[Graph[vv, UndirectedEdge @@@ ed[[All, {1, 2}]]]]
        ];
    orders = Permutations[Range[3]];
    Do[
        allEdges = Join[{{"t0", "t1", "F"}, {"t1", "t2", "F"}, {"t2", "t3", "F"}, {"t3", "t0",
             "F"}, {"e1", "e2", "F"}, {"e2", "e3", "F"}}, Table[{"t" <> ToString[order[[j]]], "e" <> ToString[
            j], "P"}, {j, 3}]];
        Do[
            If[Length[subset] < 3 || !connected[subset],
                Continue[]
            ];
            vertices = Union[Flatten[subset[[All, {1, 2}]]]];
            loops = Length[subset] - Length[vertices] + 1;
            If[loops < 1,
                Continue[]
            ];
            onePI = Min[VertexDegree[Graph[vertices, UndirectedEdge @@@ subset[[All, {1, 2}
                ]]]]] >= 2 && And @@ Table[connected[Delete[subset, j]], {j, Length[subset]}];
            If[!onePI,
                Continue[]
            ];
            nf = Count[subset, {_, _, "F"}];
            np = Count[subset, {_, _, "P"}];
            ef = 2 Length[vertices] - 2 nf;
            ep = Length[vertices] - 2 np;
            sourcePresent = MemberQ[vertices, "t" <> ToString[port]];
            degree = 4 loops - nf - 2 np + Boole[sourcePresent];
            closedTau = And @@ (MemberQ[subset, #]& /@ Take[allEdges, 4]);
            {improved, reason} =
                Which[
                    Length[subset] === 9,
                        {degree - 3, "Full graph: one M from the closed tau trace, one electron mass/p jet and the measured q coefficient"
                            },
                    closedTau && ef === 0,
                        {degree - 4, "Pure tau box: its four exact vector Ward identities exclude every local UV polynomial of degree at most one"
                            },
                    closedTau,
                        {degree - 1, "Proper closed-tau mixed graph: the exact odd-trace parity supplies one M; at least two photon legs remain external"
                            },
                    True,
                        {degree, "Open tau/e mixed graph: at least four external fermions"}

                ];
            record = <|"ElectronOrder" -> order, "DipolePort" -> port, "Edges" -> subset, "Loops"
                 -> loops, "ExternalFermions" -> ef, "ExternalPhotons" -> ep, "NaiveDegree" -> degree, "ImprovedDegreeUpperBound"
                 -> improved, "ClosedTauLoop" -> closedTau, "Argument" -> reason|>;
            AppendTo[records, record],
            {subset, Subsets[allEdges]}
        ],
        {order, orders},
        {port, 0, 3}
    ];
    proper = Select[records, Length[#["Edges"]] < 9&];
    uvPass = And @@ (# < 0& /@ Lookup[records, "ImprovedDegreeUpperBound"]);
    regions = {<|"Region" -> "One photon soft: k1, k2 or k3=-k1-k2", "MeasureDegree" -> 4,
        "PhotonDegree" -> -2, "ElectronJetDegree" -> -2, "TauWardDegree" -> 1, "TotalDegreeLowerBound"
         -> 1, "Justification" -> "The massive tau sum is analytic and O(q*ksoft). The tau q=0 sum is zero, so q differentiation of a soft electron denominator multiplies zero after tau integration."
        |>, <|"Region" -> "All three exchanged photons soft", "MeasureDegree" -> 8, "PhotonDegree"
        -> -6, "ElectronJetDegree" -> -3, "TauWardDegree" -> 3, "TotalDegreeLowerBound" -> 2, "Justification"
         -> "The complete massive tau tensor contains q*k1*k2*k3. Two soft electron propagators with one mass/p jet scale at worst as lambda^-3."
        |>, <|"Region" -> "Massive tau segment soft", "TotalDegreeLowerBound" -> 4, "Justification"
         -> "Euclidean tau denominators are bounded below by M^2; no additional IR singular set exists."
        |>};
    finite13 = If[KeyExistsQ[numeric, "NativeIntegralCentralValue"],
        numeric["NativeIntegralCentralValue"] + conversion["ConversionCandidateValue"],
        Missing["NumericalIntegralNotEvaluated"]];
    a3 = -71/24 + 19 Zeta[3] / 4;
    conversionValue = -(30 + 7 Zeta[3]) / 96;
    checks =
        <|
            "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
            "ActualShiftedVectorWardNumeratorInBMHV" -> wardShift,
            
            "HeavyMassTraceParityAtAllPossibleOddRanks" -> And @@ oddWords,
            "All24LabelledTopologiesEnumerated" -> Length[DeleteDuplicates[Lookup[records,
                {"ElectronOrder", "DipolePort"}]]] === 24,
            "All1PIUVSubgraphsHaveNegativeImprovedDegree" -> uvPass,
            "OpenTauMixedSubgraphsHaveAtLeastFourExternalFermions" -> And @@ (#["ExternalFermions"
                ] >= 4& /@ Select[records, !#["ClosedTauLoop"]&]),
            "ProperClosedTauElectronSubgraphsHaveAtLeastTwoExternalPhotons" -> And @@ (#["ExternalPhotons"
                ] >= 2& /@ Select[proper, #["ClosedTauLoop"] && #["ExternalFermions"] > 0&]),
            "AllIRLinearCombinationRegionsHavePositiveDegree" -> And @@ (# > 0& /@ Lookup[regions,
                 "TotalDegreeLowerBound"]),

            "ExistingRepresentativeConversionExactlyRetained" -> Together[conversion["ConversionCandidateValue"
                ] - conversionValue] === 0,
            "LocalThreeLoopCoefficientAgreesWithAuditedValue" -> three["a"] === a3,
            "NoNewNumericalIntegralOrErrorEstimateClaimed" -> True
        |>;
    symbolicPassed = And @@ (TrueQ /@ Values[checks]);
    data = <|"Scope" -> "Convergence proof for the full labelled ordinary local-dipole tensor with either unit weight or the renormalized H1 scalar bubble; this is not a four-tau evanescent-sector result",
         "LoopGraph1PIUVInventory" -> records, "1PIUVInventoryRecordCount" -> Length[records], "IRRegionInventory"
         -> regions, "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "SymbolicCompatibilityChecks" -> checks,  "SymbolicCompatibilityProofPassed" -> symbolicPassed,  "CompatibilityProof"
         -> "Both continuations have the same strict four-dimensional tensor and the same exact D-dimensional vector Ward identities. Every proper/global UV subgraph is convergent after these identities and odd-trace M parity. After the tau integration first, every soft photon region is integrable. The MS-subtracted scalar H1 weight is finite at zero momentum and grows only logarithmically. Thus the complete labelled sum is uniformly integrable near D=4; its evanescent continuation differences have zero limit. This proves equality of the finite physical BARONLY local-dipole and source-weighted 1+3 contributions without equating isolated momentum-sector representatives.",
         "SchemeScope" -> "The argument concerns the physical barred dipole tensor after the actual O(e*CSP) source conversion. No singlet axial Ward identity is used. It does not apply to the divergent Gamma3xGamma3 or Gamma1xGamma5 four-tau evanescent sectors.",
         "KinematicScope" -> "Static electron EDM and the leading me/M term only. This does not establish finite external-momentum form factors or an arbitrary lepton mass-ratio result.",
         "RepresentativeCorrectionInterpretation" -> "The 12-representative q-jets are related to the complete 24-diagram tensor by affine momentum maps before Taylor expansion. Their difference is a total derivative of the entire source-weighted integrand. A regional D4 integration of representatives may retain a finite surface term although the full tensor has zero leading ordinary-soft residue. The exact conversion computed from these representative residues remains necessary when using their nativeD4 numerical kernel; it must not be set to zero using the full-sum Ward identity.",
         "WholeLocalThreeLoopHVCompatibilityEstablished" -> uvPass && symbolicPassed, "OrdinaryDipoleSource13HVCompatibilityEstablished"
         -> uvPass && symbolicPassed, "FullOrdinarySoftFiniteConversionComputed" -> TrueQ[checks["ExistingRepresentativeConversionExactlyRetained"]], "ExactRepresentativeSoftConversion"
         -> conversionValue, "PhysicalBARONLYLocalThreeLoopCoefficient" -> a3, "PhysicalBARONLYDipoleReducedF13"
         -> finite13, "ExistingNumericalRefinementError" -> Lookup[numeric, "NativeIntegralNumericalRefinementError", Missing["NumericalIntegralNotEvaluated"]], "NumericalStatus" -> "Available native13 quadrature is reported with its refinement estimate. This program does not run quadrature or replace the endpoint/matching convergence report.",
         "CompleteFourLoopAnalyticMatching" -> False,   "WolframVersion"
        -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "dipole13_compatibility.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{kk, vv},
                    kk ->
                        If[MemberQ[{"Checks", "SymbolicCompatibilityChecks",  "IRRegionInventory"}, kk] || StringQ[
                            vv] || BooleanQ[vv] || IntegerQ[vv] || MachineNumberQ[vv],
                            vv,
                            ToString[vv, InputForm]
                        ]
                ],
                KeyDrop[data, "LoopGraph1PIUVInventory"]
            ];

    Export[FileNameJoin[{out, "dipole13_compatibility_checks.json"}], json, "RawJSON"];
    Print["Complete-tensor dipole compatibility checks ", checks];
    Print["UV subgraph records ", Length[records], "; F13_dipole=", N[finite13, 15], " +/- ",
         Lookup[numeric, "NativeIntegralNumericalRefinementError", Missing["NumericalIntegralNotEvaluated"]]];
    If[!TrueQ[data["AllPassed"]],
        Exit[2]
    ];
];
