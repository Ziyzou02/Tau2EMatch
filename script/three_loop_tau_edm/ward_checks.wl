(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Longitudinal Ward check for the COMPLETE labelled graph sum.
   It proves a cancellation of pinched loop words and translation-related loop
   integrals, not transversality of each individual diagram. No huge Dirac trace
   or literature EDM coefficient is used. *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

(* Calculation *)

wardRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

wardOut = FileNameJoin[{wardRoot, "numer_out", "three_loop_tau_edm"}];

(* Imports: packages and retained inputs *)

Get[FileNameJoin[{wardRoot, "script", "three_loop_tau_edm", "diagram_inventory.wl"}]];

(* Calculation *)

wardInventory = FourLoop`ThreeLoopTauEDM`ThreeLoopDiagramInventory[]["Diagrams"];

(* Off-shell reduced propagator identity, with no numerator i:
   S(r+k) slash(k) S(r) = S(r)-S(r+k). *)

wardS[v_] :=
    (GSD[v] + mm) / (SPD[v] - mm^2);

wardBasic = Together[DiracSimplify[wardS[rr + kk] . GSD[kk] . wardS[rr] - wardS[rr] + wardS[
    rr + kk], DiracSubstitute67 -> False] /. Pair[Momentum[rr + kk, D], Momentum[rr + kk, D]] ->
     ExpandScalarProduct[SPD[rr + kk]]];

wardBasic = Together[ExpandScalarProduct[wardBasic]];

wardBasic = Together[DiracSimplify[DiracOrder[wardBasic]]];

wardBasicPassed = wardBasic === 0;

Print["Reduced propagator Ward identity: ", wardBasicPassed];

(* Relabel dummy photon loop momenta to fix the open-electron sequence 1,2,3.
   A diagram with old electron order rho maps old photon label a to position
   rho^{-1}(a). Photon integrals are invariant because the affine two-loop
   change of variables has determinant +/-1; no extra graph weight is inserted. *)

wardNewMomenta = {K1, K2, qq - K1 - K2};

wardRelabel[diagram_] :=
    Module[{rho, inverse, oldToNew, oldMom, newMap, mat},
        rho = diagram["ElectronPhotonOrder"];
        inverse = First[FirstPosition[rho, #]]& /@ Range[3];
        oldToNew = AssociationThread[Range[3], inverse];
        oldMom = wardNewMomenta[[inverse]];
        mat = Outer[Coefficient, oldMom[[1 ;; 2]], {K1, K2}];
        <|
            "ID" -> diagram["ID"],
            "OldElectronOrder" -> rho,
            "OldToNewPhotonLabels" -> inverse,
            "Jacobian" -> Det[mat],
            "JacobianAbsOne" -> Abs[Det[mat]] === 1,
            "HeavyCycle" -> Prepend[inverse, 0],
            "EDMLabel" ->
                If[diagram["EDMTauPort"] === 0,
                    0,
                    oldToNew[diagram["EDMTauPort"]]
                ],
            "OldPhotonMomentaInNewVariables" -> (ToString[#, InputForm]& /@ oldMom),
            "CommonElectronMomenta" -> {"p", "p-K1", "p-K1-K2", "p-q_e"}
        |>
    ];

wardDiagrams = wardRelabel /@ wardInventory;

wardLabelBijective = Length[DeleteDuplicates[{#["HeavyCycle"], #["EDMLabel"]}& /@ wardDiagrams
    ]] === 24;

(* A loop word is represented by its cyclic vertex labels and the propagator
   momentum after every remaining vertex. Vertices at fixed labels are identical
   in a group, including the momentum-dependent EDM vertex; it has no loop-r
   dependence. This signature therefore establishes equality of full traces
   and denominators without expanding the traces. *)

wardK[1] = K1;
wardK[2] = K2;
wardK[3] = K3;

wardPinches[diagram_, i_] :=
    Module[{cycle, position, previous, prop, remaining, p, n, mom},
        cycle = diagram["HeavyCycle"];
        position = First[FirstPosition[cycle, i]];
        previous = cycle[[position - 1]];
        mom = FoldList[Plus, rr, wardK /@ Rest[cycle]];
        prop = AssociationThread[cycle, mom];
        remaining = DeleteCases[cycle, i];
        p = Lookup[prop, remaining];
        n = p;
        n[[First[FirstPosition[remaining, previous]]]] = prop[i];
        <|"ID" -> diagram["ID"], "Position" -> position - 1, "ReducedCycle" -> remaining, "PositivePropagators"
             -> Expand[p], "NegativePropagators" -> Expand[n]|>
    ];

wardConnectionChecks = {};

Do[
    transverse = Select[wardDiagrams, #["EDMLabel"] === i&];
    ordinary = Select[wardDiagrams, #["EDMLabel"] =!= i&];
    groups = GatherBy[ordinary, {#["EDMLabel"], DeleteCases[#["HeavyCycle"], i]}&];
    groupRecords =
        Table[
            pinches = SortBy[wardPinches[#, i]& /@ group, #["Position"]&];
            firstPair = pinches[[1, "PositivePropagators"]] === pinches[[2, "NegativePropagators"
                ]];
            secondPair = pinches[[2, "PositivePropagators"]] === pinches[[3, "NegativePropagators"
                ]];
            boundary = (pinches[[3, "PositivePropagators"]] /. rr -> rr + wardK[i]) // Expand
                ;
            boundaryPassed = boundary === pinches[[1, "NegativePropagators"]];
            <|"EDMPhotonLabel" -> group[[1, "EDMLabel"]], "ReducedTauCycle" -> pinches[[1,
                "ReducedCycle"]], "IDsByInsertionPosition" -> Lookup[pinches, "ID"], "ExactPinchCancellations"
                 -> {<|"PositiveID" -> pinches[[1, "ID"]], "NegativeID" -> pinches[[2, "ID"]], "Passed" ->
                firstPair|>, <|"PositiveID" -> pinches[[2, "ID"]], "NegativeID" -> pinches[[3, "ID"]], "Passed"
                 -> secondPair|>}, "BoundaryLoopShift" -> <|"PositiveID" -> pinches[[3, "ID"]], "NegativeID"
                 -> pinches[[1, "ID"]], "Shift" -> ("r -> r + K" <> ToString[i]), "Passed" -> boundaryPassed
                |>, "PinchedPropagatorMomenta" -> (Association["ID" -> #["ID"], "Positive" -> (ToString[#,
                InputForm]& /@ #["PositivePropagators"]), "Negative" -> (ToString[#, InputForm]& /@ #["NegativePropagators"
                ])]& /@ pinches), "AllPassed" -> (Length[pinches] === 3 && firstPair && secondPair && boundaryPassed
                )|>,
            {group, groups}
        ];
    covered = Join[Lookup[transverse, "ID"], Flatten[Lookup[groupRecords, "IDsByInsertionPosition"
        ]]];
    AppendTo[wardConnectionChecks, <|"PhotonSlot" -> i, "LongitudinalMomentum" -> ("K" <> ToString[
        i]), "EDMTransverseIDs" -> Lookup[transverse, "ID"], "EDMTransversalityReason" -> "K_nu K_rho epsilon^(nu rho a b)=0 by antisymmetry; incoming versus outgoing K sign does not alter zero",
         "OrdinaryVertexGroups" -> groupRecords, "CoveredIDs" -> Sort[covered], "CoveragePassed" ->
         (Sort[covered] === Sort[Lookup[wardInventory, "ID"]] && Length[DeleteDuplicates[covered]]
        === 24), "AllPassed" -> (Length[transverse] === 6 && Length[groups] === 6 && And @@ Lookup[
        groupRecords, "AllPassed"] && Sort[covered] === Sort[Lookup[wardInventory, "ID"]])|>],
    {i, 3}
];

wardPassed = wardBasicPassed && wardLabelBijective && And @@ Lookup[wardDiagrams, "JacobianAbsOne"
    ] && And @@ Lookup[wardConnectionChecks, "AllPassed"];

(* Exports: computed records *)

Export[FileNameJoin[{wardOut, "ward_checks.json"}], <|"Scope" -> "Exact complete-sum longitudinal Ward identities for three connecting photon slots before the hard Taylor expansion",
     "WolframVersion" -> $Version, "ReducedPropagatorIdentityPassed" -> wardBasicPassed, "RelabelingBijective"
     -> wardLabelBijective, "RelabelingRecords" -> wardDiagrams, "Connections" -> wardConnectionChecks,
     "AllPassed" -> wardPassed, "Assumptions" -> {"Dimensionally regulated loop integration is translation invariant",
     "The declared D-dimensional prescription preserves vector Ward identities and cyclicity of the closed tau trace",
     "The common open-electron chain and three photon denominators are independent of tau loop momentum r",
     "All 24 labelled diagrams have the common QED and loop sign and no extra reversal factor"},
     "Conclusion" -> "At each fixed labelled electron slot, six EDM contractions vanish identically; the other eighteen graphs telescope in six groups. The remaining loop differences integrate to zero under r -> r+K_i. Thus every connecting-photon longitudinal propagator contribution vanishes in the full labelled sum, including simultaneous longitudinal factors. Individual ordinary-vertex diagrams are not claimed transverse."|>, "RawJSON"];

Print["Complete-sum connecting-photon Ward checks: ", wardPassed];

If[!wardPassed,
    Print["Ward checks FAILED"];
    Exit[1]
];
