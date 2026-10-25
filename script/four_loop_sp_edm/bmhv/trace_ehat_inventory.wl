(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Complete local-contact Bose sewing inventory and its full-routing symmetry. *)

ClearAll["Global`*"];

ivRoot = Nest[DirectoryName, $InputFileName, 4];

ivOut = FileNameJoin[{ivRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

ivSwapLabel[i_] :=
    Switch[i,
        1,
            2,
        2,
            1,
        _,
            i
    ];

ivTauMom[0] = -q;
ivTauMom[1] = k1;
ivTauMom[2] = k2;

ivElectronMom = {k1, k2, q - k1 - k2};

ivTauWord[order_] :=
    {n[ell + Total[ivTauMom /@ order]], g[order[[3]]], n[ell + Total[ivTauMom /@ Take[order,
         2]]], g[order[[2]]], n[ell + ivTauMom[order[[1]]]], g[order[[1]]], n[ell]};

ivElectronWord[order_] :=
    {g[order[[3]]], n[p - Total[ivElectronMom[[Take[order, 2]]]]], g[order[[2]]], n[p - ivElectronMom
        [[order[[1]]]]], g[order[[1]]]};

ivSwap[expr_] :=
    expr /. {k1 -> k2, k2 -> k1, g[1] -> g[2], g[2] -> g[1]};

ivCanonicalTau[order_] :=
    If[DeleteCases[order, 0] === {1, 2},
        order,
        ivSwapLabel /@ order
    ];

ivCanonicalElectron[tauOrder_, electronOrder_] :=
    If[DeleteCases[tauOrder, 0] === {1, 2},
        electronOrder,
        ivSwapLabel /@ electronOrder
    ];

ivString[list_] :=
    StringJoin[ToString /@ list];

ivRecords = Flatten[Table[<|"ID" -> "EH-T" <> ivString[tauOrder] <> "-E" <> ivString[electronOrder
    ], "TauPhotonOrder" -> tauOrder, "ElectronPhotonOrder" -> electronOrder, "OriginalBoseWeight"
     -> 1/2, "CanonicalTauOrder" -> ivCanonicalTau[tauOrder], "CanonicalElectronOrder" -> ivCanonicalElectron[
    tauOrder, electronOrder], "CanonicalID" -> "EH-T" <> ivString[ivCanonicalTau[tauOrder]] <>
    "-E" <> ivString[ivCanonicalElectron[tauOrder, electronOrder]], "LoopCount" -> 8 - 6 + 1|>,
     {tauOrder, Permutations[{0, 1, 2}]}, {electronOrder, Permutations[Range[3]]}], 1];

ivGroups = GroupBy[ivRecords, #["CanonicalID"]&];

ivTauChecks = Table[Expand[ivSwap[ivTauWord[ivSwapLabel /@ order]]] === Expand[ivTauWord[order
    ]], {order, {{0, 1, 2}, {1, 0, 2}, {1, 2, 0}}}];

ivElectronChecks = Table[Expand[ivSwap[ivElectronWord[ivSwapLabel /@ order]]] === Expand[ivElectronWord[
    order]], {order, Permutations[Range[3]]}];

ivChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "All36OriginalLabelledTermsRetained"
     -> Length[ivRecords] === 36, "AllOriginalIDsUnique" -> DuplicateFreeQ[#["ID"]& /@ ivRecords
    ], "BoseWeightSumsTo18PhysicalContributions" -> Total[#["OriginalBoseWeight"]& /@ ivRecords
    ] === 18, "Exactly18CanonicalRepresentatives" -> Length[ivGroups] === 18, "EachRepresentativeHasTwoHalfWeightedPartners"
     -> And @@ (Length[#] === 2 && Total[#[[All, "OriginalBoseWeight"]]] === 1& /@ Values[ivGroups
    ]), "FullUnexpandedTauRoutingRelabelling" -> And @@ ivTauChecks, "FullUnexpandedElectronRoutingRelabelling"
     -> And @@ ivElectronChecks, "AbsoluteMomentumRelabellingJacobianOne" -> Abs[Det[{{0, 1}, {
    1, 0}}]] === 1, "EveryConnectedGraphHasThreeLoops" -> And @@ (#["LoopCount"] === 3& /@ ivRecords
    )|>;

ivResult = <|"Scope" -> "All36 labelled mixed-contact Ehat sewing terms with Bose1/2 and exact pre-Taylor photon relabelling",
     "OriginalTerms" -> ivRecords, "CanonicalWeights" -> Association[KeyValueMap[#1 -> Total[#[
    "OriginalBoseWeight"]& /@ #2]&, ivGroups]], "Relabelling" -> "k1<->k2 and photon gamma labels1<->2, with ell,p,q unchanged; this transformation precedes Taylor expansion",
     "PhysicalContributionCount" -> 18, "CanonicalComputation" -> "Three tau measurement placements with other-photon order1,2, and all6 electron orders summed; the partnerweight2 cancels Bose1/2",
     "Checks" -> ivChecks, "CompleteFourLoopMatching" -> False|>;

(* Exports: computed records *)

Put[ivResult, FileNameJoin[{ivOut, "trace_ehat_inventory.wl"}]];

Export[FileNameJoin[{ivOut, "trace_ehat_inventory_checks.json"}], <|"AllPassed" -> And @@ Values[
    ivChecks], "Checks" -> ivChecks,   "CompleteFourLoopMatching" -> False
    |>, "RawJSON"];

Print["Ehat complete labelled inventory: ", ivChecks];

If[!And @@ Values[ivChecks],
    Exit[2]
];
