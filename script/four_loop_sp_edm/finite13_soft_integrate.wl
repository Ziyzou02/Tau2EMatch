(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    a = Get[FileNameJoin[{out, "soft_k2.wl"
    }]];
    b = Get[FileNameJoin[{out, "soft_k3.wl"}]];

    (* Calculation *)

    f0 = Together[a["TauParametricResidueD4"]
    + b["TauParametricResidueD4"]];
    symmetric = Factor[(f0 + (f0 /. u -> 1 - u)) / 2];
    primitive = FullSimplify[
    Integrate[symmetric, u, GenerateConditions -> False], Assumptions -> X > 0];
    endpoints = FullSimplify[
    (primitive /. u -> 1) - (primitive /. u -> 0), Assumptions -> X > 0];
    Print["combined symmetric native primitive ",
     primitive];
     Print["integrated native residue ", endpoints];
     f1 = FullSimplify[a["TauParametricDderivativeD4"
    ] + b["TauParametricDderivativeD4"]];
    r1 = TimeConstrained[FullSimplify[Integrate[f1, {u, 0,
     1}, Assumptions -> X > 0, GenerateConditions -> False], Assumptions -> X > 0], 120, $TimedOut
    ];
    Print["integrated D derivative ", r1];

    (* Exports: computed records *)

    Put[<|"NativeSymmetricResidue" -> symmetric, "NativeResiduePrimitive"
     -> primitive, "NativeIntegratedResidue" -> endpoints, "CombinedDderivative" -> f1, "IntegratedDderivative"
     -> r1|>, FileNameJoin[{out, "soft_combined.wl"}]];
