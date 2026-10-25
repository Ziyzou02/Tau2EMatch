(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "soft_unaveraged.wl"
    }]];

    (* Calculation *)

    f = d["UnaveragedCombinedSoftParametricD4"];
    num = Expand[f * X^2 * (1 + u (1 - u) X)
    ^ 3];
    h = Table[HornerForm[Coefficient[num, X, j], {u, c}], {j, 0, 2}];
    jl = StringRiffle[MapIndexed[
    "h" <> ToString[First[#2] - 1] <> " = " <> ToString[#1, InputForm]&, h], "\n"];

    (* Exports: computed records *)

    Export[FileNameJoin[
    {out, "soft_kernel.jl"}], "function soft_polynomials13(u,c)\n" <> jl <> "\nreturn h0,h1,h2\nend\n",
     "Text"];
