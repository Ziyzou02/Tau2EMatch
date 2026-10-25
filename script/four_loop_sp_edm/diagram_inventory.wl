Get[FileNameJoin[{DirectoryName[$InputFileName], "../common/portable_io.wl"}]];
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Explicit source expansion inventory; terms are not a diagram-count claim. *)

ClearAll["Global`*"];

Module[{root, out, photons, subsets, terms, classes, files, checks, data},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm"}];
    If[!DirectoryQ[out],
        CreateDirectory[out, CreateIntermediateDirectories -> True]
    ];
    photons = {0, 1, 2, 3};
    subsets = Subsets[photons];
    terms =
        Flatten[
            Table[
                With[{j = Complement[photons, i]},
                    {<|"SubsetI" -> i, "SubsetJ" -> j, "WickType" -> "DirectTrace", "Expression"
                         -> "Tr H_I Tr(P H_J)", "WickSign" -> 1|>, <|"SubsetI" -> i, "SubsetJ" -> j, "WickType" ->
                        "ExchangeTrace", "Expression" -> "Tr(H_I P H_J)", "WickSign" -> -1|>}
                ],
                {i, subsets}
            ],
            1
        ];
    classes = {<|"Distribution" -> "0+4", "InternalLines" -> 11, "Vertices" -> 8, "Loops" ->
         4, "Role" -> "CP mass/tadpole and real-mass subtraction; no exclusion before algebra"|>, <|
        "Distribution" -> "1+3", "InternalLines" -> 11, "Vertices" -> 8, "Loops" -> 4, "Role" -> "Off-shell one-photon source bubble at external or any internal port"
        |>, <|"Distribution" -> "2+2", "InternalLines" -> 11, "Vertices" -> 8, "Loops" -> 4, "Role"
         -> "Two source two-photon matrices; direct and exchange Wick contractions"|>, <|"Distribution"
         -> "DipoleCT", "InternalLines" -> 9, "Vertices" -> 7, "Loops" -> 3, "PerturbativeLoopOrder"
         -> 4, "Role" -> "Source mixing counterterm at all four local-EDM ports"|>};


    checks = <|"AllSixteenPhotonSubsets" -> Length[subsets] === 16 && DuplicateFreeQ[subsets
        ], "AllThirtyTwoWickTerms" -> Length[terms] === 32, "FourLoopSourceClasses" -> And @@ (#["InternalLines"
        ] - #["Vertices"] + 1 === 4& /@ Take[classes, 3]), "CountertermTopologicalLoopOrder" -> classes
        [[4, "Loops"]] === 3, "SixElectronPhotonOrders" -> Length[Permutations[{1, 2, 3}]] === 6|>;
    data = <|"Process" -> "e-(p)->e-(p-q_e)+gamma*(q_e); static q_e-linear EDM coefficient",
         "Operators" -> "C_SP (bar tau tau)(bar tau i gamma5 tau); same OS e,M and MSbar dipole/source conventions",
         "Photons" -> "0 is measurement photon; 1,2,3 from electron to tau; k3=q_e-k1-k2", "WickFunctional"
         -> "Tr S_A Tr(P S_A)-Tr(S_A P S_A), P=i gamma5", "KernelDefinition" -> "H_I contains every photon ordering in subset I, with the inherited i0 and loop measure",
         "EnumerationScope" -> "32 terms in the functional photon expansion; not a claim of 32 physical Feynman diagrams",
         "WickTerms" -> terms, "Classes" -> classes, "ElectronOrders" -> Permutations[{1, 2, 3}], "PhotonPartitions22"
         -> Select[subsets, Length[#] === 2 && MemberQ[#, 0]&], "NormalizationScope" -> "Closed-loop signs from Wick functional; final 2+2 sewing factor to be independently audited before a finite coefficient is claimed",
         "CompleteFourLoopMatching" -> False, "Checks" -> checks,
         "AllPassed" -> And @@ Values[checks]|>;

    (* Exports: computed records *)

    Export[FileNameJoin[{out, "diagram_inventory.json"}], data, "RawJSON"];
    Print["Four-loop graph inventory: ", checks];
    If[!data["AllPassed"],
        Exit[2]
    ];
];
