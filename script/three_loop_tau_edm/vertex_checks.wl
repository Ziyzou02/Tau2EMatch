(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Independent exact 4D calibration of the regulated dual-field insertion.
   Gamma5 is used here only to check the operator convention, not loop traces. *)

Module[{root, out, gamma, gamma5, sigma, metric, eps, k, fromAction, incoming, dualIncoming,
     outgoing, basis, zeroQ, checks},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    metric = {1, -1, -1, -1};
    gamma = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[
        0, {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};
    gamma5 = I Dot @@ gamma;
    sigma[a_, b_] := I / 2 (gamma[[a]] . gamma[[b]] - gamma[[b]] . gamma[[a]]);
    eps[a_, b_, c_, d_] := Signature[{a, b, c, d}];
    k = Array[Unique["kLower"]&, 4];
    zeroQ[x_] := And @@ (TrueQ[# === 0]& /@ Flatten[Expand[x]]);
    (* i * (-i d) * (-i k_mu) from i L, antisymmetry of F, and exp(-i k.x). *)
    fromAction = Table[-I Sum[k[[a]] sigma[a, b] . gamma5, {a, 4}], {b, 4}];
    incoming = Table[I Sum[k[[a]] sigma[b, a] . gamma5, {a, 4}], {b, 4}];
    dualIncoming = Table[-1/2 Sum[eps[b, r, a, c] k[[r]] metric[[a]] metric[[c]] sigma[a, c
        ], {r, 4}, {a, 4}, {c, 4}], {b, 4}];
    outgoing = -incoming;
    basis = Table[Sum[eps[a, b, c, d] metric[[c]] metric[[d]] sigma[c, d], {c, 4}, {d, 4}],
         {a, 4}, {b, 4}];
    checks = <|"IncomingVertexFromAction" -> zeroQ[fromAction - incoming], "DualIncomingSign"
         -> zeroQ[incoming - dualIncoming], "OutgoingTreeBasisSign" -> zeroQ[outgoing + 1/2 Table[Sum[
        k[[a]] basis[[a, b]], {a, 4}], {b, 4}]], "PhotonTransversality" -> zeroQ[Sum[k[[b]] incoming
        [[b]], {b, 4}]]|>;

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "vertex_checks.json"}], <|"Version" -> $Version, "FourierConvention"
         -> "A(x)=integral exp(-i k.x) A(k)", "IncomingVertex" -> "i d sigma^(nu rho) k_rho gamma5 = -d/2 eps^(nu rho ab) k_rho sigma_ab",
         "OutgoingVertex" -> "+d/2 eps^(nu rho ab) q_rho sigma_ab = -d/2 q_alpha B1^(alpha nu)", "Scope"
         -> "Exact 4D operator/vertex sign calibration only; loop traces remain D dimensional", "Checks"
         -> checks, "AllPassed" -> And @@ Values[checks]|>, "RawJSON"];
    Print["Fourier/EDM vertex signs checked: ", checks];
    If[!And @@ Values[checks],
        Exit[1]
    ];
];
