Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Ordinary QED OS Z2 and both linear-d self-energy placements.
   All UV algebra is in D; lambda>0 regulates only the soft region.
   Sigma_QED=a[slash(p) A(p^2)+M B(p^2)], a=e_OS^2/(16 Pi^2).
   Sigma_EDM=i e_OS dR/(16 Pi^2) gamma5 C5(p^2).
   The inverse propagator is slash(p)-M-Sigma plus counterterms. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];

FCClearScalarProducts[];

(* Calculation *)

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];

If[!DirectoryQ[out],
    CreateDirectory[out, CreateIntermediateDirectories -> True]
];

diagramFiles = Tau2EMatch`PortableIO`PresentationFileNames["one_loop_tau*.svg", FileNameJoin[{root, "figs", "feynman_diagrams"
    }]];


SPD[p, p] = z;

sigma5[mu_, v_] :=
    I / 2 (GAD[mu] . GSD[v] - GSD[v] . GAD[mu]) . GA[5];

trace[mat_] :=
    Factor[ExpandScalarProduct[Contract[DiracSimplify[DiracTrace[DotSimplify[FCI[mat], Expanding
         -> True]], DiracTraceEvaluate -> True]]]];

n = GSD[p - ell] + M;

den = FAD[{ell, lambda}, {ell - p, M}];

ordinary = GAD[rho] . n . GAD[rho];

ordinaryProjected = <|"A" -> trace[GSD[p] . ordinary] / (4 z), "B" -> trace[ordinary] / (4
    M)|>;

ordinaryPV =
    Map[
        Function[f,
            Factor[TID[f den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        ordinaryProjected
    ];

(* Common-mass longitudinal regulator insertion:
   g_rho_sigma -> ell_rho ell_sigma/(ell^2-lambda^2).
   Scale p=eta p_OS so d/d eta=2 M^2 d/d p^2 at eta=1.
   Differentiate the full integrand, including the tau denominator. *)

ordinaryLong = GSD[ell] . n . GSD[ell];

longProjected = <|"A" -> trace[GSD[p] . ordinaryLong] / (4 z), "B" -> trace[ordinaryLong] /
     (4 M)|>;

longEta = longProjected /. {Pair[Momentum[ell, D], Momentum[ell, D]] -> ell2, Pair[Momentum[
    ell, D], Momentum[p, D]] -> eta pell, z -> eta^2 M^2};

longTauDen = eta^2 M^2 - 2 eta pell + ell2 - M^2;

z2LongIntegrand = FullSimplify[(longEta["A"] / longTauDen /. eta -> 1) + (D[(longEta["A"] +
     longEta["B"]) / longTauDen, eta] /. eta -> 1)];

z2LongIntegrandCheck = TrueQ[z2LongIntegrand == -1];

longPhotonBubble = TID[FAD[{ell, lambda, 2}], ell, ToPaVe -> True] / (I Pi^2);

z2LongPV = -B0[0, lambda^2, lambda^2];

dipolePlacements = <|"QS-L" -> sigma5[rho, ell] . n . GAD[rho], "QS-R" -> GAD[rho] . n . sigma5[
    rho, -ell]|>;

cpProjected = Map[trace[# . GA[5]] / (4 I)&, dipolePlacements];

cpVectorProjected = Map[trace[GSD[p] . # . GA[5]] / (4 I z)&, dipolePlacements];

cpPV =
    Map[
        Function[f,
            Factor[TID[f den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        cpProjected
    ];

cpVectorPV =
    Map[
        Function[f,
            Factor[TID[f den, ell, ToPaVe -> True] / (I Pi^2)]
        ],
        cpVectorProjected
    ];

cpTotal = FullSimplify[Total[Values[cpPV]]];

cpExpected = (D - 1) ((z - M^2 - lambda^2) B0[z, lambda^2, M^2] - A0[M^2] - A0[lambda^2]);

cpFormCheck = TrueQ[FullSimplify[cpTotal - cpExpected] == 0];

z2PV = FullSimplify[(ordinaryPV["A"] + 2 M^2 D[ordinaryPV["A"] + ordinaryPV["B"], z]) /. z
    -> M^2];

(* Differentiated B0 is retained as B0Prime. Its finite definition is
   Integral_0^1 dx x(1-x)/[x M^2+(1-x)lambda^2-x(1-x)M^2-i0]. *)

z2PV = z2PV /. DB0[args___] :> B0Prime[args];

z2UVExpression = z2PV /. {B0Prime[___] -> 0, A0[m2_] :> m2 / Epsilon, B0[___] :> 1 / Epsilon
    };

z2UV = FullSimplify[Limit[Epsilon (z2UVExpression /. D -> 4 - 2 Epsilon), Epsilon -> 0]];

z2Rational = FullSimplify[Limit[(z2UVExpression /. D -> 4 - 2 Epsilon) - z2UV / Epsilon, Epsilon
     -> 0]];

z2Finite = FullSimplify[(z2PV /. D -> 4) /. {A0[x_] :> Abar[x], B0[t_, x_, y_] :> Bbar[t, x,
     y]}] + z2Rational;

(* Exact lambda>0 Package-X functions, expanded around the pole before taking derivatives. *)

ordinaryPaxSeries =
    Map[
        Function[f,
            PaXEvaluate[f, PaXSeries -> {{z, M^2, 1}}, PaXAnalytic -> True, PaXSubstituteEpsilon
                 -> True, PaXImplicitPrefactor -> (2 Pi) ^ (2 Epsilon)]
        ],
        ordinaryPV
    ];

z2Pax = FullSimplify[(ordinaryPaxSeries["A"] + 2 M^2 D[ordinaryPaxSeries["A"] + ordinaryPaxSeries[
    "B"], z]) /. z -> M^2];

(* Imports: packages and retained inputs *)

softProof = Get[FileNameJoin[{out, "soft_triangle.wl"}]];

(* Calculation *)

softZ2Typed = -Log[mu^2 / M^2] - 4 - 2 Log[lambda^2 / M^2];

softZ2FromExact = FullSimplify[Normal[Series[z2Finite /. {Abar[t_] :> t (1 + Log[mu^2 / t]),
     Bbar[M^2, lambda^2, M^2] -> softProof["OnShellBbarSoft"], B0Prime[M^2, lambda^2, M^2] -> softProof[
    "OnShellB0PrimeSoft"]}, {lambda, 0, 0}]], Assumptions -> M > 0 && mu > 0 && lambda > 0];

softZ2Verified = TrueQ[FullSimplify[softZ2FromExact - softZ2Typed, Assumptions -> M > 0 &&
    mu > 0 && lambda > 0] == 0] && TrueQ[softProof["Checks"]["OnShellBubbleDerivativePrimitive"
    ]] && TrueQ[softProof["Checks"]["OnShellBubbleDerivativeSoftLimit"]] && TrueQ[softProof["Checks"
    ]["OnShellBubbleFiniteSoftConstant"]];

cpUV = FullSimplify[PaVeUVPart[cpTotal] /. D -> 4 - 2 Epsilon];

cpUVResidue = FullSimplify[Limit[Epsilon cpUV, Epsilon -> 0]];

cpRen = cpTotal - (cpTotal /. z -> M^2);

(* Direct LSZ identity; the real-mass subtraction makes C5(M^2)=0.
   The numerator equals -(p^2-M^2) gamma5, so the once-subtracted
   C5(p^2) yields a term regular at p^2=M^2 and has zero pole residue. *)

lszNumerator = DiracSimplify[(GSD[p] + M) . GA[5] . (GSD[p] + M)];

lszIdentity = DiracSimplify[lszNumerator - (M^2 - z) GA[5]];

cpSubtractedAtPole = FullSimplify[cpRen /. z -> M^2];

cpLSZResidue = FullSimplify[-cpSubtractedAtPole];

(* Longitudinal internal-photon term at a dipole endpoint vanishes exactly. *)

internalTransverse = DiracSimplify[Contract[FVD[ell, rho] sigma5[rho, ell]]];

results = <|"OrdinaryProjectedNumerators" -> ordinaryProjected, "OrdinaryPV" -> ordinaryPV,
     "OnShellZ2PV" -> z2PV, "OnShellZ2" -> z2Finite, "OnShellZ2PackageX" -> z2Pax, "Z2UVPoleCoefficient"
     -> z2UV, "Z2RationalFiniteTerm" -> z2Rational, "Z2MuDerivative" -> z2UV, "LongitudinalSelfEnergyProjected"
     -> longProjected, "LongitudinalZ2Integrand" -> z2LongIntegrand, "LongitudinalZ2PV" -> z2LongPV,
     "LongitudinalPhotonBubbleFromTID" -> longPhotonBubble, "CPselfByPlacement" -> cpPV, "CPselfVectorByPlacement"
     -> cpVectorPV, "CPselfOffShell" -> cpTotal, "CPselfUVPoleCoefficient" -> cpUVResidue, "CPselfRealMassSubtracted"
     -> cpRen, "RealMassSubtractedPoleResidue" -> cpLSZResidue, "LSZNumerator" -> lszNumerator,
     "SoftZ2Finite" -> softZ2FromExact, "SoftZ2Verified" -> softZ2Verified, "SoftZ2Meaning" -> "Leading lambda/M expansion; drops powers lambda/M times logs, while lambda is fixed during mu differentiation",
     "PVDefinitions" -> <|"B0Prime" -> "d B0(t,lambda^2,M^2)/dt = Integral_0^1 dx x(1-x)/[x M^2+(1-x)lambda^2-x(1-x)t-i0]",
     "Abar" -> "Abar(m^2)=m^2[1+ln(mu^2/m^2)]", "Bbar" -> "Bbar(t,m0^2,m1^2)=-Integral_0^1 dx ln([x m1^2+(1-x)m0^2-x(1-x)t-i0]/mu^2)"
    |>|>;

(* Exports: computed records *)

Put[results, FileNameJoin[{out, "qed_self_energy_results.wl"}]];

(* Calculation *)

checks = <|"CPselfOffShellForm" -> cpFormCheck, "CPselfVectorSumZero" -> TrueQ[FullSimplify[
    Total[Values[cpVectorPV]]] == 0], "LSZNumeratorIdentity" -> TrueQ[lszIdentity == 0], "RealMassSubtractedAtPoleZero"
     -> TrueQ[cpSubtractedAtPole == 0], "RealMassSubtractedPoleResidueZero" -> TrueQ[cpLSZResidue
     == 0], "InternalEDMTransverse" -> TrueQ[internalTransverse == 0], "SoftZ2FromExactVerified"
     -> softZ2Verified, "OnShellZ2UVPoleCoefficient" -> ToString[z2UV, InputForm], "CPselfUVPoleCoefficient"
     -> ToString[cpUVResidue, InputForm], "Kernel" -> $Version, "FeynCalc" -> $FeynCalcVersion,
     "FeynHelpers" -> $FeynHelpersVersion, "Gamma5" -> "NDR; no anomalous gamma5 trace", "RealMassConvention" -> "Subtract the complete C5(M^2), including its finite part; keep off-shell EOM contribution separate; no CP-odd LSZ residue remains"
    |>;

checks = Join[checks, <|"LongitudinalZ2IntegrandMinusOne" -> z2LongIntegrandCheck, "LongitudinalRegulator"
     -> "Additional ell_rho ell_sigma/(ell^2-lambda^2) insertion with the common-mass photon denominator; p-scaling derivative taken before loop integration"
    |>];

(* Exports: computed records *)

Export[FileNameJoin[{out, "qed_self_energy_checks.json"}], checks, "RawJSON"];

Print["QED Z2 UV residue: ", z2UV, "; CP-odd self-energy UV: ", cpUVResidue];

Print["Real-mass-subtracted CP LSZ residue: ", cpLSZResidue, "; all algebra checks: ", And
    @@ Lookup[checks, {"CPselfOffShellForm", "CPselfVectorSumZero", "LSZNumeratorIdentity", "RealMassSubtractedAtPoleZero",
     "RealMassSubtractedPoleResidueZero", "InternalEDMTransverse", "SoftZ2FromExactVerified"}]];

If[!And @@ Lookup[checks, {"CPselfOffShellForm", "CPselfVectorSumZero", "LSZNumeratorIdentity",
     "RealMassSubtractedAtPoleZero", "RealMassSubtractedPoleResidueZero", "InternalEDMTransverse",
     "SoftZ2FromExactVerified", "LongitudinalZ2IntegrandMinusOne"}],
    Exit[1]
];
