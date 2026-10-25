(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "native_direct_soft_checks.wl"
    }]];

    (* Calculation *)

    lead = d["NativeLeadingSoftAfterB"];
    ang = Together[lead /. {c^4 -> 1/8, c^2 -> 1/4}];
    res = FullSimplify[
    Integrate[ang, {a, 0, 1}, Assumptions -> t > 0, GenerateConditions -> False], Assumptions ->
     t > 0];
     Print["native actualleading integrated residue ", res];

     (* Exports: computed records *)

     Put[Join[d, <|"ActualNativeIntegratedLeadingResidue"
     -> res, "EquivalentAfterFeynmanIntegration" -> res === 0|>], FileNameJoin[{out, "native_direct_soft_checks.wl"
    }]];
