(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Preparation only: labelled graph inventory, not an amplitude calculation. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`ThreeLoopTauEDM`"];

(* Calculation *)

ThreeLoopDiagramInventory::usage = "ThreeLoopDiagramInventory[] gives the labelled 24-diagram inventory.";

ThreeLoopMomentumRouting::usage = "ThreeLoopMomentumRouting[order, {p, qOut, k1, k2, ell}] returns momenta along fermion flow for e-(p) -> e-(p-qOut) + gamma*(qOut). Arguments may be formal momenta or component vectors.";

Begin["`Private`"];

ClearAll[ThreeLoopDiagramInventory];

ThreeLoopMomentumRouting[order_List, {p_, qOut_, k1_, k2_, ell_}] :=
    Module[{photons = {k1, k2, qOut - k1 - k2}},
        If[Sort[order] =!= {1, 2, 3},
            Return[Failure["PhotonOrder", <|"Order" -> order|>]]
        ];
        <|"PhotonMomenta" -> photons, "ElectronAlongFlow" -> FoldList[Subtract, p, photons[[
            order]]], "TauAlongFlow" -> {ell, ell + k1, ell + k1 + k2, ell + qOut}, "IncomingElectron"
            -> p, "OutgoingElectron" -> p - qOut, "IndependentLoops" -> {ell, k1, k2}|>
    ];

ThreeLoopDiagramInventory[] :=
    Module[{families, orders, diagrams},
        families = AssociationThread[{"A", "B", "C", "D"}, Range[0, 3]];
        orders = Permutations[{1, 2, 3}];
        diagrams = Flatten[Table[<|"ID" -> family <> "-" <> StringJoin[ToString /@ order],
            "EDMTauPort" -> families[family], "ElectronPhotonOrder" -> order, "TauCycle" -> {0, 1, 2, 3,
             0}, "ExternalPhotonTauPort" -> 0, "InternalLines" -> <|"Tau" -> 4, "Electron" -> 2, "Photon"
             -> 3|>, "Vertices" -> 7, "TopologicalLoops" -> 3|>, {family, Keys[families]}, {order, orders
            }], 1];
        If[Length[diagrams] =!= 24 || Length[DeleteDuplicates[Lookup[diagrams, "ID"]]] =!=
            24,
            Return[Failure["InventoryCount", <||>]]
        ];
        <|"Scope" -> "Local tau EDM, three-loop electron vertex, before symmetry reduction",
             "Channel" -> "e-(p) -> e-(pPrime) + gamma*(q_e)", "ExternalMomentumConvention" -> "q_e = p - pPrime; p^2 = pPrime^2 = m_e^2; static q_e -> 0 after projection",
             "ReferenceConvention" -> "q_ref=-q_e; k_ref_i=-k_i; pPrime=p+q_ref", "TauSourceChannel" ->
             "gamma*(q_tau) -> tau-(rMinus) + tau+(rPlus), treated separately", "FermionFlow" -> "Left incoming electron to right outgoing electron; left-to-right slot order",
             "PhotonMomentumDirection" -> "k_i from the electron line to tau port i; k3 = q_e - k1 - k2",
             "ElectronRouting" -> "r0=p; r1=r0-k_a; r2=r1-k_b; r3=r2-k_c=pPrime", "TauRouting" -> "0->1:ell; 1->2:ell+k1; 2->3:ell+k1+k2; 3->0:ell+q_e",
             "Reference" -> "Ema:2022wxd, arXiv:2207.01679, Fig. 1 and Sec. 2", "Count" -> Length[diagrams
            ], "CountingConvention" -> "Four EDM ports times six electron photon orders; no extra reversal factor",
             "SymmetryReduction" -> "Not applied: amplitude-level relations must retain multiplicities",
             "AmplitudeCalculation" -> "Not started", "Diagrams" -> diagrams|>
    ];

End[];

EndPackage[];
