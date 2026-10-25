(* Current-source c1 NLO evaluator. No archived result or report number is read. *)
(* Imports and exports are marked at their execution points. *)
Module[{root, work, outputRoot, leadingDirectory, path, need, read, require, finite,
        f3record, f3rules, f3masters, data, a0, m2, f3values, amp, pr, b1, b2, b3, b4,
        series3, bare, bareSeries, bareWard, meData, jF2, series2, me, mes, poleRows,
        poleWeights, ct1, r1, r1finite, ctWard, totalWard, totalWardPoles, r1Record, vrecord, vrules, masterValue,
        sunsetSeries, evaluateRaw, rawFiles, evaluated, uv, cf, z, leading, scheme,
        kRecord, zf1, zf2, ze21, d1, d2, gA, gB, z11two, z11simple,
        del1, del2, c31two, zinv2, z131two, w21, dipole, x2, dp1, dp2,
        zpptwo, p21, c11, c31leading, c32, denominator, c12, equation,
        b31RGExpected, ppRGExpected, rgPoleComparisons, b33Diagnostic, dipoleUnwantedPoles,
        e2Result, e2Finite, schemeDependencies,
        checks, result, flavourClosure, unknown, labels, rows, twoLoop, oneLoop, value,
        sTwo, sOne, s, nh, index, wardValue},
    root = Environment["BMHV_PROJECT_ROOT"];
    work = Environment["BMHV_C1_NLO_WORK"];
    If[!StringQ[root] || !StringQ[work], Print["Missing c1 NLO work/root environment"]; Exit[2]];
    outputRoot = Environment["BMHV_OUTPUT_ROOT"];
    If[!StringQ[outputRoot] || outputRoot === "", outputRoot = FileNameJoin[{root, "numer_out"}]];
    leadingDirectory = FileNameJoin[{outputRoot, "four_loop_sp_edm", "evanescent_coefficients"}];
    path[name_] := FileNameJoin[{work, name}];
    need[file_] := If[!FileExistsQ[file], Print["Required calculation input missing: ", file]; Exit[2]];
    read[file_] := (need[file]; Get[file]);
    require[condition_, message_] := If[!TrueQ[condition], Print["c1 NLO mathematical/input obstruction: ", message]; Exit[3]];
    cf[x_, k_] := FullSimplify[Coefficient[Expand[x], ep, k]];
    finite[x_] := cf[x, 0];
    uv[x_] := Sum[cf[x, -k] ep^-k, {k, 1, 6}];
    (* Imports *)
    Get[FileNameJoin[{root, "crosscheck", "c1_g0_4", "src", "eval_keys.wl"}]];
    zr = Join[zr, {PolyGamma[4, 1] -> -24 Zeta[5], PolyGamma[4, 2] -> 24 - 24 Zeta[5],
                PolyGamma[3, 1] -> Pi^4/15, PolyGamma[3, 2] -> Pi^4/15 - 6}];
    z = read[FileNameJoin[{leadingDirectory, "one_loop_inputs.wl"}]];
    leading = read[FileNameJoin[{leadingDirectory, "c1_leading.wl"}]];
    Scan[(require[KeyExistsQ[z, #], "Missing fresh one-loop input " <> #]) &, {"z11", "w1", "p1", "ze1", "z2", "z3half", "z31"}];
    Scan[(require[KeyExistsQ[leading, #], "Missing fresh leading coefficient " <> #]) &, {"c11", "c31"}];
    scheme = read[FileNameJoin[{root, "script", "common", "evanescent_scheme.wl"}]];
    require[AssociationQ[scheme] && And @@ (KeyExistsQ[scheme, #] & /@
        {"C3NLOScheme", "C2", "C33Leading", "C33Next", "C1U3", "FurtherPhysicalAdmixtures"}),
        "Finite scheme input is incomplete"];
    require[And @@ (scheme[#] === 0 & /@
        {"C2", "C33Leading", "C33Next", "C1U3", "FurtherPhysicalAdmixtures"}),
        "This calculation requires the specified zero physical admixtures"];
    kRecord = read[path["results/oed_kterm.wl"]];
    require[AssociationQ[kRecord] && KeyExistsQ[kRecord, "Kterm"], "Fresh finite hatted-dipole Kterm is missing"];

    (* Calculation: three-loop electron-current component of the Maxwell-EOM E1 insertion. *)
    f3record = read[path["ibp/F3/reduction_normalized.wl"]];
    f3rules = Dispatch[f3record["Rules"]]; f3masters = f3record["Masters"];
    data = read[path["results/e1_three_all.m"]];
    a0 = -Gamma[-1 + ep];
    m2 = Gamma[ep] Gamma[1 - ep]^2 Gamma[-2 + 3 ep] Gamma[-1 + 2 ep]^2/(Gamma[2 - ep] Gamma[-2 + 4 ep]);
    f3values = {j[F3, 1, 1, 1, 0, 0, 0] -> a0^3,
                j[F3, 0, 1, 1, 1, 0, 1] -> m2, j[F3, 1, 0, 1, 1, 1, 0] -> m2, j[F3, 1, 1, 0, 0, 1, 1] -> m2};
    amp[label_] := Total[Cases[data, {label, F3, indices_List, coefficient_} :> coefficient j[F3, Sequence @@ indices]]];
    pr = Association[(# -> Collect[amp[#] /. f3rules, f3masters, Together]) & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
    unknown = DeleteDuplicates[Cases[Values[pr] /. f3values, _j, Infinity]];
    require[unknown === {}, {"Unresolved/unsupported F3 masters", unknown}];
    b1 = -(5 pr["t1"] - pr["t2"] - pr["t3"])/288;
    b2 = -(-pr["t1"] + 5 pr["t2"] - pr["t3"])/288;
    b3 = -(-pr["t1"] - pr["t2"] + 5 pr["t3"])/288;
    b4 = -pr["t4"]/96;
    series3[x_, n_] := Collect[FullSimplify[Normal[Series[(x /. f3values /. d -> 4 - 2 ep) Exp[3 EulerGamma ep], {ep, 0, n}]] /. zr], ep, FullSimplify];
    bare = I (pr["a1"] - I b2); bareSeries = series3[bare, 1];
    bareWard = series3[#, 1] & /@ {pr["a2"], b3, b4, b1 + b2};
    meData = read[path["results/me2_Btilde.m"]];
    jF2[a_, b_, c_] := If[a <= 0 || b <= 0, 0,
                (-1)^(a + b + c) Gamma[a + b + c - d] Gamma[a + c - d/2] Gamma[b + c - d/2] Gamma[d/2 - c]/
                        (Gamma[a] Gamma[b] Gamma[d/2] Gamma[a + b + 2 c - d])];
    series2[x_, n_] := Collect[FullSimplify[Normal[Series[Exp[2 EulerGamma ep] (x /. d -> 4 - 2 ep), {ep, 0, n}]] /. zr], ep, FullSimplify];
    me[sector_] := Module[{p, bs},
            p = Association[(# -> Total[Cases[meData, {sector[[1]], sector[[2]], #, {a_, b_, c_}, coefficient_} :> coefficient jF2[a, b, c]]]) & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
            bs = {-(5 p["t1"] - p["t2"] - p["t3"])/288, -(-p["t1"] + 5 p["t2"] - p["t3"])/288,
                    -(-p["t1"] - p["t2"] + 5 p["t3"])/288, -p["t4"]/96};
            {series2[p["a1"] - I bs[[2]], 2], Sequence @@ (series2[#, 1] & /@ {p["a2"], bs[[3]], bs[[4]], bs[[1]] + bs[[2]]})}];
    poleRows = read[path["results/ct1_simple_poles.wl"]];
    require[MatchQ[poleRows, {{{_Integer, _Integer}, _} ..}], "No nonzero fresh one-loop CT poles"];
    poleWeights = Association[(#[[1]] -> #[[2]]) & /@ poleRows];
    mes = Association[(# -> me[#]) & /@ Keys[poleWeights]];
    ct1 = Collect[Expand[Total[(-I poleWeights[#] mes[#][[1]]/ep) & /@ Keys[poleWeights]]], ep, FullSimplify];
    ctWard = Table[Collect[Expand[Total[(-I poleWeights[#] mes[#][[index]]/ep) & /@ Keys[poleWeights]]], ep, FullSimplify], {index, 2, 5}];
    (* The bare physical EDM has the overall I in bare=I(a1-I b2).
                Use that same phase for its Ward structures before adding CT1. *)
    totalWard = MapThread[Collect[Expand[I #1 + #2], ep, FullSimplify] &, {bareWard, ctWard}];
    totalWardPoles = AssociationThread[{"a2", "b3", "b4", "b1_plus_b2"}, uv /@ totalWard];
    r1 = Collect[Expand[bareSeries + ct1], ep, FullSimplify]; r1finite = finite[r1];
    flavourClosure = <|"Method" -> "structural charge-conjugation and zero-insertion-momentum tensor argument; not an additional flavour engine run",
            "Assumptions" -> {"three-loop static EDM at O(e^6)", "zero operator-insertion momentum", "complete C-paired diagrams and counterterms, including same-tau single-trace exchange and double-trace contractions"},
            "ChargeConjugation" -> "BMHV gamma5 commutes with gammahat: tau hatted axial current and the flavour vector current are both C-odd; their local product is C-even",
            "OddPhotonBlob" -> "for f=mu,tau both operator currents are closed: a three-photon blob vanishes by C pairing over the complete Wick-contraction set",
            "TwoPhotonBlob" -> "the CP-odd two-photon blob has only k,-k at zero insertion momentum, so epsilon(mu,nu,rho,sigma) k(rho) k(sigma)=0; barred/hatted projections add no independent barred vector",
            "PowerCounting" -> "the Maxwell-EOM vertex carries e, leaving five ordinary QED vertices at O(e^6); three electron-to-blob photon connections need at least six and lie beyond this order",
            "RemainingCases" -> "one connecting photon gives the same two-photon tensor zero when the measured photon is on the blob, or a one-photon pseudovector with no EDM; internal QED corrections do not create another independent external momentum"|>;
    r1Record = <|"BareSeries" -> bareSeries, "CT1" -> ct1, "BarePlusCT1" -> r1,
            "Finite" -> r1finite, "RemainingLocalMSPole" -> uv[r1], "BareWardSeries" -> bareWard,
            "CTWardSeries" -> ctWard, "PhysicalTotalWardSeries" -> totalWard, "PhysicalTotalWardUVPoles" -> totalWardPoles,
            "PhysicalTotalWardNormalization" -> "I times bare Ward series plus CT Ward series, matching the bare EDM overall phase",
            "FreshCTPoleWeights" -> poleWeights, "FreshTwoLoopMatrixElements" -> mes,
            "SourceFlavourClosure" -> flavourClosure,
            "Scope" -> "electron-current diagrams computed explicitly; muon/tau currents excluded structurally at this static three-loop order"|>;
    Put[r1Record, path["results/r1.wl"]];

    (* Two-loop UV pieces. Keep the finite sunset constants symbolic; they must
                disappear from the extracted UV residues rather than being set to zero. *)
    vrecord = read[path["ibp/V3/reduction_normalized.wl"]];
    vrules = Dispatch[vrecord["Rules"] /. j[V3, a__] :> V[a]];
    masterValue[V[a_, b_, c_]] := Which[c == 0, T1[a] T1[b], b == 0, T1[a] T1[c],
            a == 0, T1[b] T1[c], {a, b, c} === {1, 1, 1}, S111, True, Missing["UnknownV3Master", {a, b, c}]];
    sunsetSeries = 3/(2 ep^2) + 9/(2 ep) + s0 + s1 ep + s2 ep^2;
    evaluateRaw[file_, allowedLabels_: All] := Module[{raw, labelSet, answer, selected, t, o, st, so},
            raw = read[file];
            If[allowedLabels =!= All, raw = Select[raw, MemberQ[allowedLabels, First[#]] &]];
            labelSet = Union[raw[[All, 1]]]; answer = Association[];
            Do[
                selected = Select[raw, #[[1]] === label &];
                t = Total[Cases[selected, {_, key_kJ2, coefficient_} :> coefficient key]] /. kJ2 -> j2 /. vrules;
                t = t /. V[a__] :> masterValue[V[a]];
                require[FreeQ[t, _V | _Missing | _j], {"Unresolved V3 master", file, label}];
                o = Total[Cases[selected, {_, key : (_kCT | _kL1), coefficient_} :> coefficient key]] /. {kCT -> T1, kL1 -> T1};
                st = If[t === 0, 0, Normal[Series[Exp[2 EulerGamma ep] (t /. d -> 4 - 2 ep /. S111 -> sunsetSeries Exp[-2 EulerGamma ep]), {ep, 0, 0}]]];
                so = If[o === 0, 0, Normal[Series[Exp[EulerGamma ep] (o /. d -> 4 - 2 ep), {ep, 0, 0}]]];
                answer[label] = Collect[Expand[(st + so) /. zr], ep, FullSimplify], {label, labelSet}];
            answer];
    rawFiles = <|"A" -> "e1_tta_2loop_A.m", "B" -> "e1_tta_2loop_B.m", "T" -> "e1_ttee_2loop_all.m", "X" -> "oed_two_2loop_X.m", "W" -> "oed_two_2loop_W.m"|>;
    evaluated = Association[KeyValueMap[(#1 -> evaluateRaw[path["results/" <> #2],
                    If[#1 === "T", {"B31"}, All]]) &, rawFiles]];
    Put[evaluated, path["results/two_loop_evaluated.wl"]];
    (* Z2 Z3^(1/2) and Ze two-loop coefficients below are the analytic massless
                QED MSbar renormalisation input at Nf=3, Feynman gauge. They are not claimed
                as freshly recomputed diagram outputs of this entry. *)
    zf1 = (z["z2"] + z["z3half"])/ep;
    zf2 = 1/(2 ep^2) + 3/(4 ep); ze21 = 3;
    d1 = zf1 - z["z11"]/ep;
    gA = Expand[evaluated["A"]["E1"]/(16 ep PQ^2)];
    gB = Expand[evaluated["B"]["E1"]/(16 ep PQ^2)];
    d2 = -uv[gA + gB];
    z11two = Expand[zf2 - zf1 d1 - d2 + d1^2]; z11simple = cf[z11two, -1];
    c31two = Expand[evaluated["T"]["B31"]/(-768 ep)];
    del1 = -z["w1"]/ep; del2 = uv[c31two]/6;
    zinv2 = Expand[del2 - 2 z["z2"]/ep del1];
    z131two = Expand[-zinv2 - del1 z["z11"]/ep]; w21 = cf[z131two, -1];
    dipole = Merge[{evaluated["X"], evaluated["W"]}, Total];
    x2 = Expand[FullSimplify[dipole["T2"]/(-2 Q2 (Q2 - 4 mm^2))]];
    dp1 = zf1 - z["p1"]/ep; dp2 = uv[x2];
    zpptwo = Expand[zf2 - zf1 dp1 - dp2 + dp1^2]; p21 = cf[zpptwo, -1];
    (* RG double-pole identities use the calculated one-loop residues.
       The diagonal E1 relation additionally needs four-tau feedback. *)
    b31RGExpected = FullSimplify[z["w1"] (6 z["ze1"] + 2 z["z11"] + 2 z["z31"])/4];
    ppRGExpected = FullSimplify[z["p1"] (2 z["p1"] + 4 z["ze1"])/4];
    rgPoleComparisons = <|"E1ToE31" -> <|"Computed" -> cf[z131two, -2], "RGExpected" -> b31RGExpected,
                    "Difference" -> FullSimplify[cf[z131two, -2] - b31RGExpected]|>,
            "PhysicalDipole" -> <|"Computed" -> cf[zpptwo, -2], "RGExpected" -> ppRGExpected,
                    "Difference" -> FullSimplify[cf[zpptwo, -2] - ppRGExpected]|>|>;
    dipoleUnwantedPoles = Association[(# -> uv[Lookup[dipole, #, 0]]) & /@ {"T1", "T3"}];
    b33Diagnostic = <|"Computed" -> False,
            "Reason" -> "The final E1-to-fourfermion projection needs B31 only for this c1 NLO condition. The required E33 physical projection is calculated in the preceding coefficient stage; all intermediate operator sectors remain in the forests."|>;
    c11 = leading["c11"]; c31leading = leading["c31"]; c32 = scheme["C3NLOScheme"];
    e2Result = read[FileNameJoin[{outputRoot, "three_loop_tau_edm", "e2_result.wl"}]];
    require[AssociationQ[e2Result] && KeyExistsQ[e2Result, "ComputedSeries"], "Fresh E2 physical projection is missing"];
    e2Finite = FullSimplify[Coefficient[Expand[e2Result["ComputedSeries"]], eps, 0]];
    schemeDependencies = <|"C2" -> <|"Choice" -> scheme["C2"], "FreshE2FiniteProjection" -> e2Finite,
                    "Source" -> "fixed finite scheme, consistent with the preceding fresh E2 leading-static three-loop calculation; no all-orders c2 inference"|>,
            "C3NLO" -> <|"Choice" -> c32, "Source" -> "script/common/evanescent_scheme.wl"|>,
            "C33NextOrder" -> <|"Choice" -> scheme["C33Next"], "Source" -> "fixed finite scheme; no next-order E33 boundary is claimed to have been derived"|>,
            "FurtherGeneratedEpsilonPhysicalAdmixtures" -> <|"Choice" -> scheme["FurtherPhysicalAdmixtures"],
                    "Source" -> "script/common/evanescent_scheme.wl"|>|>;
    denominator = 4 z["ze1"] + z["p1"] - z["z11"];
    require[denominator =!= 0, "Degenerate c1 NLO response"];
    c12 = FullSimplify[-(r1finite + c11 (2 ze21 + p21 + kRecord["Kterm"] - z11simple) - c31leading w21 - z["w1"] c32)/denominator];
    equation = FullSimplify[r1finite + denominator c12 + c11 (2 ze21 + p21 + kRecord["Kterm"] - z11simple) - c31leading w21 - z["w1"] c32];
    checks = <|"NoUnresolvedMasterConstantsInUV" -> FreeQ[{z11two, z131two, zpptwo}, s0 | s1 | s2 | S111 | _Gamma | _V | _j | d],
            "R1NoHigherThanSimpleLocalPole" -> And @@ Table[cf[r1, -index] === 0, {index, 2, 6}],
            "R1FiniteKnown" -> FreeQ[r1finite, _Gamma | _j | _SeriesData | d | ep | $Failed],
            "KinematicsCancelFromUV" -> FreeQ[{z11two, z131two, zpptwo}, PQ | Q2 | mm],
            "E1ToE31DoublePoleRG" -> (rgPoleComparisons["E1ToE31"]["Difference"] === 0),
            "PhysicalDipoleDoublePoleRG" -> (rgPoleComparisons["PhysicalDipole"]["Difference"] === 0),
            "UnwantedDipoleT1T3UVPolesZero" -> And @@ ((# === 0 &) /@ Values[dipoleUnwantedPoles]),
            "NoHigherThanDoubleUVPoles" -> And @@ Flatten[Table[cf[s, -index] === 0, {s, {z11two, z131two, zpptwo}}, {index, 3, 6}]],
            "BareFiniteWardIdentities" -> And @@ ((finite[#] === 0 &) /@ bareWard),
            "CTFiniteWardIdentities" -> And @@ ((finite[#] === 0 &) /@ ctWard),
            "TotalWardNegativePowersZero" -> And @@ ((# === 0 &) /@ Values[totalWardPoles]),
            "FreshE2FiniteProjectionAllowsC2Zero" -> (e2Finite === 0 && scheme["C2"] === 0),
            "LeadingEquation" -> TrueQ[FullSimplify[c11 (2 z["ze1"] + z["p1"] - z["z11"]) - z["w1"] c31leading] === 0],
            "ConditionalNLOEquation" -> (equation === 0)|>;
    result = <|"c1_2" -> c12, "r1" -> r1finite, "Kterm" -> kRecord["Kterm"],
            "z11_21" -> z11simple, "w21" -> w21, "p21" -> p21,
            "Z11two" -> z11two, "Z131two" -> z131two, "ZPPtwo" -> zpptwo,
            "IndependentRGDoublePoleComparisons" -> rgPoleComparisons, "UnwantedDipoleUVPoles" -> dipoleUnwantedPoles,
            "B33Diagnostic" -> b33Diagnostic,
            "FreshLeadingInputs" -> leading, "FreshOneLoopInputs" -> z,
            "AnalyticQEDRenormalisationInputs" -> <|"Nf" -> 3, "GaugeXi" -> 1, "Z2Z3halfTwoLoop" -> zf2, "Ze21" -> ze21|>,
            "C3NLOFiniteScheme" -> c32, "SchemeDependencies" -> schemeDependencies,
            "Checks" -> checks, "SourceFlavourClosure" -> flavourClosure,
            "Scope" -> <|"R1" -> "fresh 18 electron-current diagrams and tau-e pole times two-loop feedback; other source flavours excluded by the recorded structural argument",
                    "Engine" -> "reuses the existing custom BMHV Dirac engine; it has not been independently redesigned",
                    "Conclusion" -> "c1 NLO in the finite scheme specified by script/common/evanescent_scheme.wl and the stated static three-loop scope"|>|>;
    (* Exports *)
    Put[result, path["results/assembly.wl"]];
    Print["Fresh inputs: ", {r1finite, kRecord["Kterm"], z11simple, w21, p21}];
    Print["Computed c1 NLO: ", c12];
    Print["Computed checks: ", checks]; Print["Scope: ", result["Scope"]];
    If[!And @@ Values[checks], Exit[4]];
];
