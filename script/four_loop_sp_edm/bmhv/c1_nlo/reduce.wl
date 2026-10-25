(* Build both reduction families from the newly generated raw integrals. *)
(* Imports and exports are marked at their execution points. *)
Module[{root, work, required, rawFiles, raw, f3data, f3targets, vtargets, keys,
        f3result, vresult, normalize, ensure, path, settings, readUV},
    root = Environment["BMHV_PROJECT_ROOT"];
    work = Environment["BMHV_C1_NLO_WORK"];
    If[!StringQ[root] || !StringQ[work], Print["Missing c1 NLO work/root environment"]; Exit[2]];
    path[name_] := FileNameJoin[{work, name}];
    ensure[file_] := If[!FileExistsQ[file], Print["Required calculation input missing: ", file]; Exit[2]];
    rawFiles = {"e1_tta_2loop_A.m", "e1_tta_2loop_B.m", "e1_ttee_2loop_all.m", "oed_two_2loop_X.m", "oed_two_2loop_W.m"};
    required = Join[{path["results/e1_three_all.m"]}, FileNameJoin[{work, "results", #}] & /@ rawFiles];
    Scan[ensure, required];
    ensure[FileNameJoin[{root, "script", "three_loop_tau_edm", "reduction.wl"}]];
    (* Imports *)
    Get[FileNameJoin[{root, "crosscheck", "c1_g0_4", "src", "eval_keys.wl"}]];
    f3data = Get[First[required]];
    f3targets = Union[Cases[f3data, {_, F3, indices_List, _} :> j[F3, Sequence @@ indices]]];
    readUV[file_] := Module[{rows = Get[file]},
            If[FileNameTake[file] === "e1_ttee_2loop_all.m",
                    Select[rows, First[#] === "B31" &], rows]];
    raw = Join @@ (readUV /@ Rest[required]);
    keys = (raw[[All, 2]] /. {kCT[_] -> 0, kL1[_] -> 0, kJ2 -> j2});
    vtargets = Union[Cases[keys, V[a__] :> j[V3, a], Infinity]];
    (* Exports: integral targets *)
    Put[<|"F3" -> f3targets, "V3" -> vtargets|>, path["integral_targets.wl"]];
    If[f3targets === {}, Print["No F3 targets in generated amplitude"]; Exit[3]];
    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "reduction.wl"}]];
    settings = <|"Dimension" -> d|>;
    normalize[x_] := x /. (head_Symbol[arguments___] /; SymbolName[head] === "j") :> j[arguments];
    (* Calculation *)
    f3result = BMHVVacuumReduction`ReduceFamily[F3,
            {sp[l, l] - 1, sp[l + k1, l + k1] - 1, sp[l + k1 + k2, l + k1 + k2] - 1,
                sp[k1, k1], sp[k2, k2], sp[k1 + k2, k1 + k2]}, {l, k1, k2}, f3targets,
            path["ibp/F3"], settings];
    If[FailureQ[f3result], Print["F3 reduction incomplete: ", f3result]; Exit[3]];
    Put[normalize[f3result], path["ibp/F3/reduction_normalized.wl"]];
    If[vtargets === {},
            vresult = <|"Targets" -> {}, "Reduced" -> {}, "Masters" -> {}, "Rules" -> {}|>,
            vresult = BMHVVacuumReduction`ReduceFamily[V3,
                    {sp[q1, q1] - 1, sp[q2, q2] - 1, sp[q1 + q2, q1 + q2] - 1},
                    {q1, q2}, vtargets, path["ibp/V3"], settings]];
    If[FailureQ[vresult], Print["V3 reduction incomplete: ", vresult]; Exit[3]];
    If[!DirectoryQ[path["ibp/V3"]], CreateDirectory[path["ibp/V3"], CreateIntermediateDirectories -> True]];
    Put[normalize[vresult], path["ibp/V3/reduction_normalized.wl"]];
    Print["New reduction targets: F3=", Length[f3targets], "; V3=", Length[vtargets]];
];
