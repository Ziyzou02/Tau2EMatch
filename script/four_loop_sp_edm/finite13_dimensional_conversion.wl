(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "soft_combined.wl"
    }]];

    (* Calculation *)

    r1 = d["IntegratedDderivative"];
    q = 4 z^2 / (1 - z^2);
    rZ = FullSimplify[r1 /. X -> q,
     Assumptions -> 0 < z < 1];
     rZ = rZ /. Log[(1 - z) / (1 + z)] -> -2 ArcTanh[z];
     g = -2 + 2 ArcTanh[
    z] / z;
    integrand = FullSimplify[2 q g rZ D[q, z], Assumptions -> 0 < z < 1];
    Print["z integrand ",
     integrand];
     res = TimeConstrained[Integrate[integrand, {z, 0, 1}, GenerateConditions -> False
    ], 90, $TimedOut];
    Print["dim conversion ", res];

    (* Exports: computed records *)

    Put[Join[d, <|"SourceBubblePositiveWeight"
     -> (-2 + 2 ArcTanh[Sqrt[X / (X + 4)]] / Sqrt[X / (X + 4)]), "ConversionIntegral" -> Inactive[
    Integrate][integrand, {z, 0, 1}], "ConversionZIntegrand" -> integrand, "ConversionCandidateValue"
     -> res, "Scope" -> "Independently derived ordinary-soft D derivative; nativeD4 finiteintegral not yet evaluated andfullpoleaudit pending"
    |>], FileNameJoin[{out, "soft_conversion.wl"}]];
