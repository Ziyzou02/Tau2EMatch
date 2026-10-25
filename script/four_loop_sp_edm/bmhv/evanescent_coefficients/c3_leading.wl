(* Fresh two-loop E31/E33 Gamma integrals and one-loop BMHV mixing.
        Run c1_leading_inputs.py and c3_projection.py first. No historical results
        or target coefficient is used to construct either zero-projection equation. *)
ClearAll["Global`*"];
(* Imports and local definitions *)
Module[{root, base, out, required, one, exactOne, laurent, residue, tree1, treeP,
    field, z2, z3, z3half, ze1, photonParameter, g1, vertexP, z11, p1, mix,
    norm31, z31, mix3133, mix3331, input, data, ve, integral, selection,
    amp, projected, series, sectors, sector, a, b1, b2, b3, b4, r31, r33, scheme,
    response31, equations, solution, v, result, checks, e1Projection},
    root = Nest[DirectoryName, $InputFileName, 5];
    base = Environment["BMHV_OUTPUT_ROOT"];
    If[!StringQ[base] || base === "", base = FileNameJoin[{root, "numer_out"}]];
    out = FileNameJoin[{base, "four_loop_sp_edm", "evanescent_coefficients"}];
    required = Join[{"c3_projection.m", "c1_leading_E1_tree.m", "c1_leading_dipole_tree.m",
            "c1_leading_E31_norms.m"},
        ("c1_leading_" <> # <> "_integrals.m" &) /@
            {"selfenergy", "E1", "fourfermion", "dipole", "E31"}];
    If[!And @@ (FileExistsQ[FileNameJoin[{out, #}]] & /@ required),
        Print["Missing fresh integral input(s): ", Select[required, !FileExistsQ[FileNameJoin[{out, #}]] &]]; Exit[2]];
    one[tag_] := Get[FileNameJoin[{out, "c1_leading_" <> tag <> "_integrals.m"}]];
    exactOne[rows_, label_] := Total[Cases[rows, {label, kL1[n_], coefficient_} :>
        coefficient If[n <= 0, 0, (-1)^n Gamma[n - d/2]/Gamma[n]]]];
    laurent[x_, n_: 0] := FullSimplify[Normal[Series[
        Exp[EulerGamma ep] (x /. {d -> 4 - 2 ep, D -> 4 - 2 ep}), {ep, 0, n}]]];
    residue[x_] := Coefficient[Expand[laurent[x]], ep, -1];

    (* Z2 from the newly generated self-energy. Z3 from the transverse fermion
        loop: the Dirac trace gives 8 x(1-x), with minus sign in the field CT. *)
    scheme = Get[FileNameJoin[{root, "script", "common", "evanescent_scheme.wl"}]];
    If[scheme["C33Leading"] =!= 0, Print["This E33 prescription requires a zero leading admixture"]; Exit[2]];

    (* Calculation *)
    z2 = residue[I exactOne[one["selfenergy"], "p"]/(4 P2)];
    photonParameter = Integrate[8 nf x (1 - x), {x, 0, 1}];
    z3 = -photonParameter /. nf -> 3;
    z3half = z3/2; ze1 = -z3half;
    field = z2 + z3half;
    tree1 = Get[FileNameJoin[{out, "c1_leading_E1_tree.m"}]];
    treeP = Get[FileNameJoin[{out, "c1_leading_dipole_tree.m"}]];
    g1 = residue[exactOne[one["E1"], "E1"]/tree1];
    vertexP = residue[exactOne[one["dipole"], "T2"]/treeP["T2"]];
    z11 = field + g1;
    p1 = field + vertexP;
    norm31 = Get[FileNameJoin[{out, "c1_leading_E31_norms.m"}]];
    (* E31=6 i B31, E33=2 i B33; converting the E1→B31 vertex to
        O_B=Z O_R introduces -1/6. This is independent of v and w. *)
    mix = -residue[exactOne[one["fourfermion"], "B31"]/norm31["B31"]]/6;
    z31 = 2 z2 + residue[exactOne[one["E31"], "B31"]/norm31["B31"]];
    mix3133 = residue[exactOne[one["E31"], "B33"]/norm31["B33"]];
    selection = Get[FileNameJoin[{DirectoryName[$InputFileName], "c3_rank_selection.wl"}]];
    mix3331 = selection["one_loop_E33_to_E31"];
    input = <|"z2" -> z2, "z3" -> z3, "z3half" -> z3half, "ze1" -> ze1,
        "photon_parameter_integral" -> photonParameter, "E1_vertex_pole" -> g1,
        "dipole_vertex_pole" -> vertexP, "z11" -> z11, "p1" -> p1,
        "w1" -> mix, "z31" -> z31,
        "mix31to33" -> mix3133, "mix33to31" -> mix3331|>;
    Put[input, FileNameJoin[{out, "one_loop_inputs.wl"}]];

    (* Closed-form two-loop vacuum family from eval_meB3.wl, evaluated afresh. *)
    data = Get[FileNameJoin[{out, "c3_projection.m"}]];
    ve[aa_, bb_, cc_] := Gamma[aa + bb + cc - d] Gamma[aa + cc - d/2]
        Gamma[bb + cc - d/2] Gamma[d/2 - cc]/
        (Gamma[aa] Gamma[bb] Gamma[d/2] Gamma[aa + bb + 2 cc - d]);
    integral[aa_, bb_, cc_] := If[aa <= 0 || bb <= 0, 0, (-1)^(aa + bb + cc) ve[aa, bb, cc]];
    series[x_] := FullSimplify[Normal[Series[Exp[2 EulerGamma ep] (x /. {d -> 4 - 2 ep, D -> 4 - 2 ep}), {ep, 0, 1}]]];
    amp[n_, h_, label_] := Total[Cases[data, {n, h, label, {aa_, bb_, cc_}, coefficient_} :>
        coefficient integral[aa, bb, cc]]];
    sectors = Association[];
    Do[
    a = Association[(# -> amp[3, h, #]) & /@ {"a1", "a2", "t1", "t2", "t3", "t4"}];
    b1 = -(5 a["t1"] - a["t2"] - a["t3"])/288;
    b2 = -(-a["t1"] + 5 a["t2"] - a["t3"])/288;
    b3 = -(-a["t1"] - a["t2"] + 5 a["t3"])/288;
    b4 = -a["t4"]/96;
    projected = series[a["a1"] - I b2];
    sectors["B3" <> ToString[h]] = <|"Laurent_series" -> projected,
        "finite" -> Coefficient[Expand[projected], ep, 0],
        "Ward_finite" -> (Coefficient[Expand[series[#]], ep, 0] & /@ {a["a2"], b3, b4, b1 + b2})|>,
    {h, {1, 3}}];
    a = Association[(# -> amp[1, 1, #]) & /@ {"a1", "t1", "t2", "t3"}];
    b2 = -(-a["t1"] + 5 a["t2"] - a["t3"])/288;
    e1Projection = series[a["a1"] - I b2];
    (* Q_tau^2 Q_e=-1; E31=6i B31, E33=2i B33. A proper
        one-loop contact CT has 2+3+2=7 ordinary gammas against gamma5 in
        its remaining H1 EDM trace, hence zero in BMHV (four extra barred
        gammas in the defining gamma5 trace still give an odd trace). Its
        mass tadpole also has odd degree; the slash tadpole is odd in l. *)
    r31 = FullSimplify[-6 I sectors["B31"]["finite"]];
    r33 = FullSimplify[-2 I sectors["B33"]["finite"]];
    response31 = ze1 + p1 - z31;
    (* w1=0 is the specified E33 bare prescription; its diagonal response
        is immaterial. E33→E31 mixing could nevertheless feed c31 and is
        computed. E33/E31 normalizations give Z33,31=(1/3) ZB33,B31. *)
    equations = {r31 + response31 v == 0, r33 - mix3331 v/3 == 0};
    solution = Solve[First[equations], v];
    If[Length[solution] =!= 1, Print["Leading E3 response is not uniquely solved: ", solution]; Exit[3]];
    checks = <|"No_unreduced_integrals" -> FreeQ[sectors, _integral | _ve | _Gamma | _SeriesData | d | D],
        "One_loop_coefficients_numeric" -> VectorQ[Values[KeyDrop[input, "photon_parameter_integral"]], NumberQ],
        "No_EDM_UV_poles" -> And @@ Flatten[Table[
            Coefficient[Expand[sectors[key]["Laurent_series"]], ep, -k] === 0,
            {key, Keys[sectors]}, {k, 1, 4}]],
        "Finite_Ward_projections_zero" -> And @@ ((# === 0 &) /@ Flatten[Lookup[Values[sectors], "Ward_finite"]]),
        "No_one_loop_sector_cross_mixing" -> (mix3133 === 0 && mix3331 === 0 && TrueQ[selection["proven"]]),
        "Unmixed_E1_two_loop_finite_zero" -> (Coefficient[Expand[e1Projection], ep, 0] === 0),
        "Solved_zero_projection" -> And @@ (TrueQ /@ (equations /. First[solution]))|>;
    result = <|"v1" -> (v /. First[solution]), "w1" -> scheme["C33Leading"],
        "raw_two_loop" -> <|"E31" -> r31, "E33" -> r33|>, "B_sectors" -> sectors,
        "response" -> <|"E31" -> response31, "E33_from_c31" -> -mix3331/3|>,
        "scheme_choice" -> "c33 leading is fixed to zero; its zero projection is checked, not uniqueness of that choice",
        "one_loop_inputs" -> input, "equations" -> equations,
        "E33_to_E31_method" -> selection,
        "E1_two_loop_contact_projection" -> e1Projection,
        "checks" -> checks|>;
    (* Exports *)
    Put[result, FileNameJoin[{out, "c3_leading.wl"}]];
    Print["one-loop inputs: ", input];
    Print["E3 two-loop raw, E31 response, solution: ", {r31, r33}, ", ", response31, ", ", solution];
    Print["E3 checks: ", checks];
    If[!And @@ Values[checks], Exit[4]];
];
