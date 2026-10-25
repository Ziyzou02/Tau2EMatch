(* Imports and exports are marked at their execution points; no statement is reordered. *)
ClearAll["Global`*"];
root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
out = FileNameJoin[
    {root, "numer_out", "four_loop_sp_edm", "finite13"}];

    (* Imports: packages and retained inputs *)

    d = Get[FileNameJoin[{out, "tau_parametric.wl"
    }]];

    (* Calculation *)

    g = d["RadialCoefficients"];
    gt = g["7"] t^7 + g["8"] t^8 + g["9"] t^9;

sh1 = {x -> 1, y -> eta^2, zeta -> eta c, b -> a B};
bb = (1 - a) B;
aa = a + bb;
sh2 = {x
    -> 1, y -> 1 + 2 eta c + eta^2, zeta -> -1 - eta c, a -> aa, b -> bb};

p1 = Expand[a (1 - a) (a B) (gt /. sh1)];
p2 = Expand[(1 - a) (1 - aa) bb (gt /. sh2)];

Print["power range nativefold ", {Exponent[p1, eta, Min], Exponent[p2, eta, Min]}];

delta = 1 + t a (1 - a);

lead = Expand[Coefficient[p1 + p2, eta, 4] - 8 c Coefficient[p1 + p2, eta, 3] - 6 t c / delta
     * ((a B) (1 - a) Coefficient[p1, eta, 3] + a bb Coefficient[p2, eta, 3])] / (12 delta^3 t^
    8);

leadB = Factor[Integrate[lead, {B, 0, 1}, GenerateConditions -> False]];

(* Imports: packages and retained inputs *)

soft = Get[FileNameJoin[{out, "soft_unaveraged.wl"}]]["UnaveragedCombinedSoftParametricD4"] /.
     {u -> a, X -> t};

Print["native versus directsoft ", Factor[Together[leadB - t soft]]];
Print["leadB ", leadB
    ];

    (* Exports: computed records *)

    Put[<|"NativeLeadingSoftAfterB" -> leadB, "DirectSoftHardRadial" -> t soft, "ExactEquality"
     -> Together[leadB - t soft] === 0|>, FileNameJoin[{out, "native_direct_soft_checks.wl"}]];
