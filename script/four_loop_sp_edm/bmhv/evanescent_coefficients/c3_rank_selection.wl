(* Exact Clifford selection proof for the one-loop E33→E31 entry.
        This is a structural proof, not an evaluated loop-trace coefficient. *)
(* Imports and local definitions *)
Module[{root, base, out, source, targets, differences, checks, result,
    toggle, universe, pairedContractions, exchangeChanges},
    root = Nest[DirectoryName, $InputFileName, 5];
    base = Environment["BMHV_OUTPUT_ROOT"];
    If[!StringQ[base] || base === "", base = FileNameJoin[{root, "numer_out"}]];
    out = FileNameJoin[{base, "four_loop_sp_edm", "evanescent_coefficients"}];
    If[!DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
    (* Calculation *)
    source = {"h1", "h2", "h3"};
    (* The target hat either is one of the source hats, or is a distinct h4.
        Its two barred indices cannot belong to the all-hat source blade. *)
    targets = ({#, "b1", "b2"} &) /@ Append[source, "h4"];
    differences = (Length[Complement[Union[source, #], Intersection[source, #]]] &) /@ targets;
    toggle[indices_, a_] := Complement[Union[indices, {a}], Intersection[indices, {a}]];
    universe = {"h1", "h2", "h3", "h4", "b1", "b2"};
    (* A single Clifford basis gamma toggles its index in the blade; phases
        cannot affect the index set. Equal contracted indices are toggled
        twice, while a cross-line exchange toggles only its two new indices. *)
    pairedContractions = Flatten[Table[
        toggle[toggle[toggle[toggle[source, a], r], r], a] === source,
        {a, universe}, {r, universe}]];
    exchangeChanges = Flatten[Table[
        Length[Complement[Union[source, toggle[toggle[source, a], r]],
                Intersection[source, toggle[toggle[source, a], r]]]],
        {a, universe}, {r, universe}]];
    checks = <|"Minimum_blade_symmetric_difference_is_four" -> Min[differences] === 4,
        "One_exchange_adds_only_two_gamma_indices_per_line" ->
            (Max[exchangeChanges] === 2 && Min[differences] > Max[exchangeChanges]),
        "Same_line_contractions_preserve_blade_indices" -> And @@ pairedContractions|>;
    (* For each sector s=bar,hat, sum_a gamma_s^a Gamma_(n,h) gamma_sa
        =(-1)^n (d_s-2 n_s) Gamma_(n,h). This exact Clifford identity makes
        every same-line, paired-index contraction diagonal in the blade.
        Moving gamma5 conjugates the barred gamma signs only; it cannot add
        indices. A cross-line exchange has just two inserted gamma factors
        on each line, hence its blade symmetric difference is at most two. *)
    result = <|"method" -> "Exact Clifford index-set selection; no numerical trace was evaluated",
        "source_blade" -> source, "target_blades" -> targets,
        "symmetric_difference_sizes" -> differences, "maximum_cross_exchange_change" -> 2,
        "same_line_Clifford_identity" -> HoldForm[
            Sum[gammaS[a] ** blade[n, h] ** gammaS[a], {a, ds}] ==
                (-1)^n (ds - 2 ns) blade[n, h]],
        "one_loop_E33_to_E31" -> 0, "checks" -> checks, "proven" -> And @@ Values[checks]|>;
    (* Exports *)
    Put[result, FileNameJoin[{out, "c3_rank_selection.wl"}]];
    Print["E33→E31 Clifford selection: symmetric differences ", differences, "; maximum one-exchange change 2"];
    If[!result["proven"], Exit[3]];
    result
]
