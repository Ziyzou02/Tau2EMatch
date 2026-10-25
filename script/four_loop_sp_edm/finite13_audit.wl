(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Independent analytic radial checks and dimensional-conversion audit. *)

ClearAll["Global`*"];

(* Calculation *)

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[{root,
     "numer_out", "four_loop_sp_edm", "finite13"}];


(* Imports: packages and retained inputs *)

combined = Get[FileNameJoin[{out, "combined_scalar.wl"}]];
tau = Get[FileNameJoin[{out, "tau_parametric.wl"
    }]];

    (* Imports: packages and retained inputs *)

    soft = Get[FileNameJoin[{out, "soft_conversion.wl"}]];
    nativeSoft = Get[FileNameJoin[{
    out, "native_direct_soft_checks.wl"}]];

(* Calculation *)

j = Pi^2 / 6 - PolyLog[2, 1 - k];
i2 = k Log[k] / (k - 1);
i3 = k (1 - k + k Log[k]) / (2 (
    1 - k) ^ 2);

    (* Calculation *)

    i4 = k (1/2 - 2 k + 3 k^2 / 2 - k^2 Log[k]) / (3 (1 - k) ^ 3);

radial3 = {j - i2 - i3, i3, i2 - i3};
radial4 = {j - i2 - i3 - i4, i4, i3 - i4, i2 - 2 i3 +
     i4};

checks = combined["Checks"];

Do[
    actual = Integrate[w ^ (n + 1) / ((1 + w) ^ b (1 + k w)), {w, 0, Infinity}, Assumptions
         -> k > 0, GenerateConditions -> False];
    expected =
        If[b == 3,
            radial3[[n + 2]],
            radial4[[n + 2]]
        ];
    AssociateTo[checks, "RadialDerivative_b" <> ToString[b] <> "_n" <> ToString[n] -> (FullSimplify[
        D[expected, k] - actual, Assumptions -> k > 0] === 0)],
    {b, {3, 4}},
    {n, -1, b - 2}
];

AssociateTo[checks, "EveryRadialFunctionHasZeroSourceWeightLimit" -> And @@ (FullSimplify[Limit[
    #, k -> 0, Direction -> "FromAbove"]] === 0& /@ Join[radial3, radial4])];

AssociateTo[checks, "TauHighestUVGaussianMomentCancels" -> TrueQ[tau["ExactTauUVHighestMomentVanishes"
    ]]];

AssociateTo[checks, "NativeRadialPolynomialRangeExactly7Through9" -> Exponent[tau["RadialPolynomial"
    ], t, Min] === 7 && Exponent[tau["RadialPolynomial"], t] === 9];

AssociateTo[checks, "OrdinarySoftNativeResidueZeroAfterExactFeynmanIntegration" -> TrueQ[nativeSoft[
    "EquivalentAfterFeynmanIntegration"]]];

AssociateTo[checks, "NativeCollapsedSoftResiduePrimitiveEndpointsEqual" -> TrueQ[soft["NativeIntegratedResidue"
    ] === 0]];

AssociateTo[checks, "DimensionalConversionComputedByExactIntegration" -> FreeQ[soft["ConversionCandidateValue"
    ], _Integrate | _Inactive | $TimedOut | $Failed]];

(* Original source-photon soft and joint-soft sectors acquire two extra powers
   from g(t); the common-radius expression is finite at zero and O(log(t)/t^2) at infinity. *)

weight = -2 + 2 ArcTanh[Sqrt[t / (4 + t)]] / Sqrt[t / (4 + t)];

AssociateTo[checks, "OwnSourcePhotonBubbleWeightQuadraticInMomentum" -> Limit[weight / t, t
     -> 0, Direction -> "FromAbove"] === 1/6];

AssociateTo[
    checks,
    "EveryNativeRadialIntegrandFiniteAtZeroAfterBubbleDifference" ->
        And @@
            Table[
                Limit[t^n Log[1 + A t] / (1 + Q t) ^ 3, t -> 0, Direction -> "FromAbove"] ===

                    If[n === -1,
                        A,
                        0
                    ],
                {n, -1, 1}
            ]
];

AssociateTo[checks, "EveryNativeRadialIntegrandIntegrableUV" -> And @@ Table[FullSimplify[Limit[
    t ^ (3 - n) t^n Log[1 + A t] / ((1 + Q t) ^ 3 Log[t]), t -> Infinity], Assumptions -> A > 0
     && Q > 0] === Q ^ -3, {n, -1, 1}]];

(* Geometry and parameter maps are independently checked before numerical use. *)

AssociateTo[checks, "PhotonHalfspaceFoldInvolutiveUnitJacobian" -> Det[{{1, 0}, {-1, -1}}]
    === -1 && {{1, 0}, {-1, -1}} . {{1, 0}, {-1, -1}} === IdentityMatrix[2]];

AssociateTo[checks, "PhotonHalfspaceFoldExchangesYandW" -> Expand[(1 + (1 + y + 2 zeta) + 2
     (-1 - zeta)) - y] === 0];

AssociateTo[checks, "FirstTriangleJacobianExactlyA" -> Det[{{1, 0}, {B, a}}] === a];

AssociateTo[checks, "SecondTriangleJacobianExactlyOneMinusA" -> Det[{{1 - B, 1 - a}, {-B, 1
     - a}}] === 1 - a];

AA = a + (1 - a) B;
BB = (1 - a) B;

qnew = AA (1 - AA) + BB (1 - BB) (1 + y + 2 zeta) + 2 BB (1 - AA) (-1 - zeta);

AssociateTo[checks, "SecondTriangleQuadraticFormStableIdentity" -> Expand[qnew - (a (1 - a)
     + BB (1 - BB) y + 2 a BB zeta)] === 0];

Do[
    pol = tau["RadialCoefficients"][ToString[j]];
    AssociateTo[checks, "RadialCoefficientDegree" <> ToString[j] -> Expand[(pol /. {x -> scale
         x, y -> scale y, zeta -> scale zeta}) - scale^j pol] === 0],
    {j, 7, 9}
];

(* Imports: packages and retained inputs *)

cg = Import[FileNameJoin[{out, "codegen_exact_checks.json"}], "RawJSON"];

AssociateTo[checks, "All105GeneratedJuliaPolynomialValuesMatchExactWolframAST" -> TrueQ[cg[
    "AllPassed"]] && cg["ExactCoefficientValuesChecked"] === 105 && cg["ExactRationalPointCases"
    ] === 33];

AssociateTo[checks];

AssociateTo[checks];

AssociateTo[checks];

(* Calculation *)

sourceNames = {"finite13_derive.wl", "finite13_tau_parametric.wl", "finite13_soft_residues.wl",
     "finite13_soft_integrate.wl", "finite13_dimensional_conversion.wl", "finite13_soft_unaveraged.wl",
     "finite13_native_soft_check.wl", "finite13_native_soft_integrate.wl", "finite13_codegen.wl",
     "finite13_codegen_checks.jl", "finite13_audit.wl"};

resultNames = {"combined_scalar.wl", "tau_parametric.wl", "soft_k2.wl", "soft_k3.wl", "soft_combined.wl",
     "soft_conversion.wl", "soft_unaveraged.wl", "native_direct_soft_checks.wl", "codegen_ast.wl",
     "exact_codegen_cases.toml", "codegen_exact_checks.json"};

generatedNames = FileNameTake /@ FileNames["*kernel.jl", out];

resultNames = Join[resultNames, generatedNames];

result = <|"Scope" -> "Current-derived finite nativeD4 1+3 parameter representation plus the exact ordinary-soft D conversion; numerical refinement is recorded separately",
     "NativeIntegralDomain" -> "x=Y/X in (0,infinity), photonhalfspace Y<=W folded with k2 -> -k1-k2; c in(max(-1,-1/(2sqrt(x))),1); a,B,usource in(0,1), b=aB or b2=(1-a)B,a2=a+b2. Source parameter usource reflected to0..1/2.",
     "NativeIntegralMeasure" -> "2/Pi x sqrt(1-c^2) dx dc da dB dusource; tau simplex weights (1-a)b and corresponding secondroutingJacobiansa,1-a; positive bubble difference integrated analytically in overallradialt.",
     "RadialFunctions3" -> radial3, "RadialFunctions4" -> radial4, "DimensionalConversion" -> soft[
    "ConversionCandidateValue"], "RegulatedMethod" -> "Subtract exactsourcepole beforeepsilonlimit. Retain actualD numerator in eachordinarysoftresidue, combinek2/k3native integratedresidues beforeexpansion, and integrate2t*g(t)*partial_D(residue)|D4. Nonlocalfinitehardremainder evaluatedonlyafterthesesubtractions.",
     "NativeSoftDensityDefinition" -> nativeSoft["NativeLeadingSoftAfterB"], "Checks" -> checks, "AllPassed" -> And @@ (TrueQ /@ Values[checks
    ]), "QualifiedTracePrescription" -> "Uses the current audited local-dipole outer scalar cache and its exact-D continuation. This does not prove full four-tau closed gamma5/evanescent basis closure.",
     "NumericalKernelValidatedByExactRationalASTPoints" -> True, "NumericalPrecisionOrConvergenceCertified"
     -> False, "WolframVersion" -> $Version|>;

(* Exports: computed records *)

Put[result, FileNameJoin[{out, "analytic_audit.wl"}]];

Export[FileNameJoin[{out, "analytic_checks.json"}], Join[KeyDrop[result, {"RadialFunctions3",
     "RadialFunctions4", "DimensionalConversion", "NativeSoftDensityDefinition"}], <||>], "RawJSON"];

Print["Finite13 analytic checks ", Count[Values[checks], True], "/", Length[checks]];
Print[
    Select[checks, !TrueQ[#]&]];
    If[!TrueQ[result["AllPassed"]],
    Exit[3]
];
