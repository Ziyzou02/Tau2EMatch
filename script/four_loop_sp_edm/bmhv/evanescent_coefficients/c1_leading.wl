(* Solve the leading E1 condition from newly computed one-loop mixing and
        newly integrated two-loop E3 projections. No target coefficient in Solve. *)
ClearAll["Global`*"];
(* Imports and local definitions *)
Module[{root, base, out, inputs, c3, u, equation, solution, effective, result, checks},
    root = Nest[DirectoryName, $InputFileName, 5];
    base = Environment["BMHV_OUTPUT_ROOT"];
    If[!StringQ[base] || base === "", base = FileNameJoin[{root, "numer_out"}]];
    out = FileNameJoin[{base, "four_loop_sp_edm", "evanescent_coefficients"}];
    If[!And @@ (FileExistsQ[FileNameJoin[{out, #}]] & /@ {"one_loop_inputs.wl", "c3_leading.wl"}),
        Print["Run the fresh c3 leading calculation first."]; Exit[2]];
    inputs = Get[FileNameJoin[{out, "one_loop_inputs.wl"}]];
    c3 = Get[FileNameJoin[{out, "c3_leading.wl"}]];
    (* Calculation *)
    effective = 2 inputs["ze1"] + inputs["p1"] - inputs["z11"];
    (* T Z_MS0 = Z_c F: finite a^2 E1→P entry. The unmixed two-loop
        E1 EDM projection vanishes; its hatted rank-one current cannot pair
        with the grade-three heavy H2 epsilon tensor at a barred photon. *)
    equation = Coefficient[Expand[c3["E1_two_loop_contact_projection"]], ep, 0] +
        u effective - inputs["w1"] c3["v1"] == 0;
    solution = Solve[equation, u];
    If[Length[solution] =!= 1, Print["Leading E1 response is not unique: ", solution]; Exit[3]];
    checks = <|"Input_E3_checks" -> And @@ Values[c3["checks"]],
        "Solved_E1_zero_projection" -> TrueQ[equation /. First[solution]]|>;
    result = <|"u1" -> (u /. First[solution]), "c11" -> (u /. First[solution]),
        "c31" -> c3["v1"], "z11" -> inputs["z11"], "w1" -> inputs["w1"],
        "p1" -> inputs["p1"], "ze1" -> inputs["ze1"], "effective_response" -> effective,
        "equation" -> equation, "checks" -> checks|>;
    (* Exports *)
    Put[result, FileNameJoin[{out, "c1_leading.wl"}]];
    Print["Leading E1 equation: ", equation];
    Print["Computed u1 = ", u /. First[solution]];
    If[!And @@ Values[checks], Exit[4]];
];
