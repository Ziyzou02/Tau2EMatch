(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exports: function API only; no result files. *)
(* Full labelled Feynman-gauge integrands and first-order hard-region Taylor jets.
   i M = A_mu bar u(p') [integral Integrand^mu] u(p).
   Fourier convention A(x)=integral exp(-i k.x) A(k); k is incoming at a vertex.
   No literature coefficient or master-integral value enters this package. *)

(* Imports: packages and retained inputs *)

BeginPackage["FourLoop`ThreeLoopEDMAmplitude`", {"FeynCalc`"}];

(* Calculation *)

BuildDiagram::usage = "BuildDiagram[diagram] generates its exact unintegrated iM integrand and hard-region mass/momentum coefficients.";

ProjectEDM::usage = "ProjectEDM[coefficient, sector] projects the q*m or q*p Taylor coefficient onto the antisymmetric dual-field EDM basis in D dimensions.";

ProjectorNorms::usage = "ProjectorNorms[] computes the two D-dimensional trace norms independently.";

EpsD::usage = "EpsD[a,b,c,d] is the formal rank-four antisymmetric tensor. Paired tensors contract to minus the metric determinant in the chosen dimensional continuation.";

SigmaD::usage = "SigmaD[a,b] = i/2 [gamma^a,gamma^b] in D dimensions.";

p::usage = "Incoming electron momentum.";
q::usage = "Outgoing photon momentum q_e.";

k1::usage = "Photon 1, flowing from electron to tau.";
k2::usage = "Photon 2, flowing from electron to tau.";

ell::usage = "Tau momentum on segment 0->1.";
m::usage = "Electron pole mass.";
M::usage = "Tau pole mass.";

ee::usage = "Positive electromagnetic coupling.";
dtau::usage = "Local tau EDM coefficient.";

mu::usage = "External photon Lorentz index.";

Begin["`Private`"];

slash[0] = 0;
slash[v_] :=
    GSD[v];

sp[a_, b_] :=
    If[a === 0 || b === 0,
        0,
        ExpandScalarProduct[SPD[a, b]]
    ];

SigmaD[a_, b_] :=
    I / 2 (GAD[a] . GAD[b] - GAD[b] . GAD[a]);

anti[a_, b_, c_] :=
    SigmaD[a, b] . GAD[c] + GAD[c] . SigmaD[a, b];

(* Coefficient indices {q power, light-scale power}, truncated to 0 or 1. *)

jet[x_] :=
    {{x, 0}, {0, 0}};

mul[a_, b_, nc_:False] :=
    Table[
        Total[
            Flatten[
                Table[
                    If[a[[r + 1, s + 1]] === 0 || b[[i - r + 1, j - s + 1]] === 0,
                        0,
                        If[nc,
                            Dot[a[[r + 1, s + 1]], b[[i - r + 1, j - s + 1]]],
                            a[[r + 1, s + 1]] b[[i - r + 1, j - s + 1]]
                        ]
                    ],
                    {r, 0, i},
                    {s, 0, j}
                ]
            ]
        ],
        {i, 0, 1},
        {j, 0, 1}
    ];

ncProduct[list_] :=
    Fold[mul[#1, #2, True]&, First[list], Rest[list]];

scalarProduct[list_] :=
    Fold[mul, jet[1], list];

fermionJet[h_, u_, v_, mass0_, deltaMass_] :=
    Module[{den, aq, at, aqt, n0, nq, nt},
        den = sp[h, h] - mass0^2;
        aq = 2 sp[h, u];
        at = 2 sp[h, v] - 2 mass0 deltaMass;
        aqt = 2 sp[u, v];
        n0 = slash[h] + mass0;
        nq = slash[u];
        nt = slash[v] + deltaMass;
        {{n0 / den, nt / den - n0 at / den^2}, {nq / den - n0 aq / den^2, -nq at / den^2 -
            nt aq / den^2 + n0 (2 aq at / den^3 - aqt / den^2)}}
    ];

photonJet[h_, u_] :=
    {{1 / sp[h, h], 0}, {-2 sp[h, u] / sp[h, h] ^ 2, 0}};

split[v_] :=
    {v /. q -> 0, Expand[v - (v /. q -> 0)]};

epsilonPair[expr_] :=
    expr /. EpsD[a_, b_, c_, d_] EpsD[e_, f_, g_, h_] :> -Det[Outer[MTD, {a, b, c, d}, {e,
        f, g, h}]];

trace[x_] :=
    If[x === 0,
        0,
        DiracTrace[x]
    ];

BuildDiagram[diagram_Association] :=
    Module[{order, port, nu, h, photons, electron, kOut, edmIndices, vertices, heavyWord, heavyJets,
         heavyTraceJet, scalarJet, edmJet, lightJets, lightJet, fullHeavy, fullLight, full, sectors,
         sector, v, dm, allJet, prefactor},
        order = diagram["ElectronPhotonOrder"];
        port = diagram["EDMTauPort"];
        nu = {mu, "nu1", "nu2", "nu3"};
        edmIndices = {"edmr", "edma", "edmb"};
        photons = {k1, k2, q - k1 - k2};
        h = {ell, ell + k1, ell + k1 + k2, ell + q};
        electron = FoldList[Subtract, p, photons[[order]]];
        kOut = {q, -k1, -k2, -q + k1 + k2}[[port + 1]];
        vertices =
            Table[
                If[i == port,
                    SigmaD[edmIndices[[2]], edmIndices[[3]]],
                    GAD[nu[[i + 1]]]
                ],
                {i, 0, 3}
            ];
        fullHeavy = trace[vertices[[1]] . (slash[h[[4]]] + M) . vertices[[4]] . (slash[h[[3
            ]]] + M) . vertices[[3]] . (slash[h[[2]]] + M) . vertices[[2]] . (slash[h[[1]]] + M)] / Times
             @@ ((sp[#, #] - M^2)& /@ h);
        fullLight = GAD[nu[[order[[3]] + 1]]] . (slash[electron[[3]]] + m) . GAD[nu[[order[[
            2]] + 1]]] . (slash[electron[[2]]] + m) . GAD[nu[[order[[1]] + 1]]] / Times @@ ((sp[#, #] -
             m^2)& /@ electron[[2 ;; 3]]);
        prefactor = -I ee^6 dtau / 2 EpsD[nu[[port + 1]], Sequence @@ edmIndices];
        full = prefactor FVD[kOut, edmIndices[[1]]] fullHeavy fullLight / Times @@ (sp[#, #
            ]& /@ photons);
        heavyJets = fermionJet[Sequence @@ split[#], 0, M, 0]& /@ h;
        (* Matrix words run opposite to fermion flow; rightmost factor acts first. *)
        heavyWord = ncProduct[{jet[vertices[[1]]], heavyJets[[4]], jet[vertices[[4]]], heavyJets
            [[3]], jet[vertices[[3]]], heavyJets[[2]], jet[vertices[[2]]], heavyJets[[1]]}];
        heavyTraceJet = Map[trace, heavyWord, {2}];
        edmJet = {{FVD[kOut /. q -> 0, edmIndices[[1]]], 0}, {FVD[Expand[kOut - (kOut /. q
            -> 0)], edmIndices[[1]]], 0}};
        scalarJet = scalarProduct[photonJet @@ split[#]& /@ photons];
        scalarJet = mul[mul[scalarJet, edmJet], heavyTraceJet];
        sectors =
            Association @
                Table[
                    v =
                        If[sector == "Momentum",
                            p,
                            0
                        ];
                    dm =
                        If[sector == "Mass",
                            m,
                            0
                        ];
                    lightJets = Table[fermionJet[Sequence @@ split[electron[[i]] /. p -> 0],
                         v, 0, dm], {i, 2, 3}];
                    lightJet = ncProduct[{jet[GAD[nu[[order[[3]] + 1]]]], lightJets[[2]], jet[
                        GAD[nu[[order[[2]] + 1]]]], lightJets[[1]], jet[GAD[nu[[order[[1]] + 1]]]]}];
                    allJet = mul[scalarJet, lightJet];
                    sector -> prefactor allJet[[2, 2]],
                    {sector, {"Mass", "Momentum"}}
                ];
        <|"ID" -> diagram["ID"], "EDMTauPort" -> port, "Order" -> order, "Integrand" -> full,
             "HardMass" -> sectors["Mass"], "HardMomentum" -> sectors["Momentum"], "FeynmanPrescription"
             -> "Every denominator has +i0; Taylor jets keep the inherited prescription", "Measure" ->
            "mu_R^(6 eps) d^D ell d^D k1 d^D k2/(2 Pi)^(3D); D=4-2 eps", "Phase" -> "-i e^6 d_tau/2 times the outgoing-momentum dual EDM tensor; one closed-loop minus included"
            |>
    ];

ProjectorNorms[] :=
    Module[{a, b, c, d, e, f, r, n1, n2},
        {a, b, c, d, e, f, r} = {"na", "nb", "nc", "nd", "ne", "nf", "nr"};
        n1 = EpsD[a, b, c, d] EpsD[a, b, e, f] DiracTrace[SigmaD[c, d] . SigmaD[e, f], DiracTraceEvaluate
             -> True];
        n2 = EpsD[a, b, c, d] EpsD[a, b, e, f] DiracTrace[anti[c, d, r] . anti[e, f, r], DiracTraceEvaluate
             -> True];
        Factor[Contract[FCI[epsilonPair[#]]]]& /@ {n1, n2}
    ];

ProjectEDM[coefficient_, sector_String] :=
    Module[{x, alpha, rho, c, d, basis, norm},
        {alpha, rho, c, d} = {"projq", "projp", "projc", "projd"};
        x = FCI[DiracGammaExpand[ExpandScalarProduct[coefficient]]];
        x = x /. Momentum[q, D] -> LorentzIndex[alpha, D];
        If[sector == "Mass",
            x = x / m;
            basis = SigmaD[c, d];
            norm = 8 D (D - 1) (D - 2) (D - 3),
            x = x /. Momentum[p, D] -> LorentzIndex[rho, D];
            basis = anti[c, d, rho];
            norm = 32 D (D - 1) (D - 2) ^ 2 (D - 3)
        ];
        x = -EpsD[alpha, mu, c, d] DiracTrace[x . basis, DiracTraceEvaluate -> True] / norm
            ;
        (* Expand both traces before contracting the paired formal epsilon tensors. *)
        x = DiracSimplify[x, DiracTraceEvaluate -> True];
        x = Expand[x];
        x = epsilonPair[x];
        Contract[x]
    ];

End[];

EndPackage[];
