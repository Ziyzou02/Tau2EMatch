(* Two-loop static E3 matrix elements in the one- and three-hatted sectors.
   Run e3_projection.py first. *)
ClearAll["Global`*"];
Module[{root, base, out, path, record, data, ve, integral, series, amp, sectors, a,
        b1, b2, b3, b4, projected, r31, r33, checks, result},
    root = Nest[DirectoryName, $InputFileName, 4];
    base = Environment["BMHV_OUTPUT_ROOT"];
    If[!StringQ[base] || base === "", base = FileNameJoin[{root, "numer_out"}]];
    out = FileNameJoin[{base, "four_loop_sp_edm", "e3_projection"}];
    path = FileNameJoin[{out, "e3_projection.m"}];
    If[!FileExistsQ[path], Print["Missing input: ", path]; Exit[2]];
    record = Get[path];
    If[!MatchQ[record, {_List, _List}] ||
       First[record] =!= Tuples[{{3}, {1, 3}, {1, 3}, {0, 1}}] ||
       !MemberQ[Last[record], {3, 1, _, _, _}],
        Print["Incomplete E3 integral data"]; Exit[2]];
    data = Last[record];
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
    (* Q_tau^2 Q_e=-1; E31=6i B31, E33=2i B33. A proper
        one-loop contact CT has 2+3+2=7 ordinary gammas against gamma5 in
        its remaining H1 EDM trace, hence zero in BMHV (four extra barred
        gammas in the defining gamma5 trace still give an odd trace). Its
        mass tadpole also has odd degree; the slash tadpole is odd in l. *)
    r31 = FullSimplify[-6 I sectors["B31"]["finite"]];
    r33 = FullSimplify[-2 I sectors["B33"]["finite"]];
    checks = <|"No_unreduced_integrals" -> FreeQ[sectors, _integral | _ve | _Gamma | _SeriesData | d | D],
        "No_EDM_UV_poles" -> And @@ Flatten[Table[
            Coefficient[Expand[sectors[key]["Laurent_series"]], ep, -k] === 0,
            {key, Keys[sectors]}, {k, 1, 4}]],
        "Finite_Ward_projections_zero" -> And @@ ((# === 0 &) /@ Flatten[Lookup[Values[sectors], "Ward_finite"]]),
        "Three_hatted_projection_zero" -> (r33 === 0),
        "One_hatted_projection_matches_b3" -> (r31 === 24)|>;
    result = <|"E31" -> r31, "E33" -> r33, "B_sectors" -> sectors, "Checks" -> checks|>;
    Print["Two-loop E3 projections: ", {r31, r33}];
    Print["E3 checks: ", checks];
    If[!AllTrue[Values[checks], TrueQ], Exit[4]];
    Put[result, FileNameJoin[{out, "e3_result.wl"}]];
];
