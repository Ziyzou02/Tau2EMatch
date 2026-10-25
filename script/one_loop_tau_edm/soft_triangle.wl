(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Independent leading-soft analytic triangle, at fixed photon IR mass.
   Physical normalized Minkowski scalar integral = i C0/(16 Pi^2).
   C0 = -Integral_0^1 du dv u/[lambda^2(1-u)+u^2(M^2-s v(1-v)-i0)].
   Derive in the spacelike region, then continue s -> s+i0. *)

Module[{root, out, aa, lam, uu, vv, ww, bb, mass, ss, disc, primitive, correction, hyperbolicPrimitive,
     endpoint, transformed, closed, static, checks, data, rr, bpPrimitive, bpExact},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    disc = Sqrt[4 aa lam^2 - lam^4];
    primitive = Log[aa uu^2 - lam^2 uu + lam^2] / (2 aa) + lam^2 / (aa disc) ArcTan[(2 aa uu
         - lam^2) / disc];
    correction = lam^2 / (aa disc) (ArcTan[(2 aa - lam^2) / disc] - ArcTan[-lam^2 / disc]);

    hyperbolicPrimitive = -ww^2 + 2 ww Log[2] - PolyLog[2, -Exp[-2 ww]];
    endpoint = Log[(bb + 1) / (bb - 1)] / 2;
    (* t=2v-1, z=t/b, w=ArcTanh[z]. A0=M^2 b^2/(b^2-1), s=-4M^2/(b^2-1). *)
    transformed = 2 / (ss bb) (endpoint Log[mass^2 bb^2 / ((bb^2 - 1) lam^2)] + (hyperbolicPrimitive
         /. ww -> endpoint) - (hyperbolicPrimitive /. ww -> 0));
    closed = (Log[(bb + 1) / (bb - 1)] Log[(4 mass^2 - ss) / lam^2] - Log[(bb + 1) / (bb -
        1)] ^ 2 / 2 - 2 PolyLog[2, -(bb - 1) / (bb + 1)] - Pi^2 / 6) / (ss bb);
    static = -Log[mass^2 / lam^2] / (2 mass^2);
    bpPrimitive = -vv + (1 - rr) Log[vv^2 - rr vv + rr] / 2 + rr (3 - rr) / Sqrt[4 rr - rr^
        2] ArcTan[(2 vv - rr) / Sqrt[4 rr - rr^2]];
    bpExact = (bpPrimitive /. vv -> 1) - (bpPrimitive /. vv -> 0);
    checks = <|"ExactInnerPrimitive" -> TrueQ[FullSimplify[D[primitive, uu] - uu / (aa uu^2
         - lam^2 uu + lam^2), Assumptions -> aa > 0 && lam > 0 && lam^2 < 4 aa] === 0], "SoftCorrectionVanishes"
         -> TrueQ[Limit[correction, lam -> 0, Direction -> "FromAbove", Assumptions -> aa > 0] ===
        0], "HyperbolicPrimitive" -> TrueQ[FullSimplify[D[hyperbolicPrimitive, ww] + 2 Log[Cosh[ww]
        ], Assumptions -> ww > 0] === 0], "LowerEndpoint" -> TrueQ[FullSimplify[hyperbolicPrimitive
         /. ww -> 0] === Pi^2 / 12], "SpacelikeClosedExpression" -> TrueQ[FullSimplify[(transformed
         - closed) /. ss -> -4 mass^2 / (bb^2 - 1), Assumptions -> bb > 1 && mass > 0 && lam > 0] ===
         0], "StaticInnerIntegral" -> TrueQ[FullSimplify[-Log[aa / lam^2] / (2 aa) /. aa -> mass^2]
         === static], "NoUVScale" -> FreeQ[closed, Global`mu], "OnShellBubbleDerivativePrimitive" ->
         TrueQ[FullSimplify[D[bpPrimitive, vv] - vv (1 - vv) / (vv^2 - rr vv + rr), Assumptions ->
        0 < rr < 4] === 0], "OnShellBubbleDerivativeSoftLimit" -> TrueQ[Limit[bpExact + 1 + Log[rr]
         / 2, rr -> 0, Direction -> "FromAbove"] === 0], "OnShellBubbleFiniteSoftConstant" -> TrueQ[
        Integrate[-Log[vv^2], {vv, 0, 1}] === 2]|>;
    data = <|"Definition" -> "C0=-int_0^1 du dv u/[lambda^2(1-u)+u^2(M^2-s v(1-v)-i0)]", "ExactInnerPrimitive"
         -> primitive, "SoftInnerIntegral" -> Log[aa / lam^2] / (2 aa), "SpacelikeVariables" -> "beta=sqrt(1-4M^2/s)>1; z=(beta-1)/(beta+1); s<0",
         "LeadingSoftClosed" -> (closed /. {bb -> Global`beta, ss -> Global`s, mass -> Global`M, lam
         -> Global`lambda}), "StaticLimit" -> (static /. {mass -> Global`M, lam -> Global`lambda}),
         "OnShellB0PrimeExact" -> ((bpExact / mass^2) /. {rr -> Global`lambda^2 / Global`M^2, mass
        -> Global`M}), "OnShellB0PrimeSoft" -> (-1 - Log[Global`lambda^2 / Global`M^2] / 2) / Global`M
        ^2, "OnShellBbarSoft" -> Log[Global`mu^2 / Global`M^2] + 2, "Continuation" -> "s -> s+i0, beta=sqrt(1-4M^2/(s+i0)); Logs and PolyLog follow continuously from spacelike s<0",
         "TimelikeBranches" -> "for s>4M^2, Log[(beta+1)/(beta-1)]=Log[(1+beta)/(1-beta)]-i Pi and Log[(4M^2-s)/lambda^2]=Log[(s-4M^2)/lambda^2]-i Pi",
         "Checks" -> checks, "AllPassed" -> And @@ Values[checks], "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "soft_triangle.wl"}]];
    Export[
        FileNameJoin[{out, "soft_triangle_checks.json"}],
        Map[
            If[AssociationQ[#],
                #,
                If[StringQ[#] || BooleanQ[#],
                    #,
                    ToString[#, InputForm]
                ]
            ]&,
            data
        ],
        "RawJSON"
    ];
    Print["Soft triangle derivation: ", checks];
    If[!And @@ Values[checks],
        Exit[2]
    ];
];
