(* Windows compatibility entry. This assembles existing symbolic/endpoint inputs;
   it does not rerun the forest or the quadrature. Cross-platform entry:
   python -B script/reproduce.py --run assembly *)
ClearAll["Global`*"];
If[!MemberQ[$CommandLine, "-noinit"], Print["Use -noinit."]; Exit[2]];
rsScript = FileNameJoin[{DirectoryName[$InputFileName], "run_static.ps1"}];
If[!FileExistsQ[rsScript] || StringContainsQ[rsScript, "\"" | "\n" | "\r"], Exit[2]];
If[!StringQ[Environment["BMHV_WOLFRAM"]] || Environment["BMHV_WOLFRAM"] === "",
    SetEnvironment["BMHV_WOLFRAM" -> First[$CommandLine]]];
rsExit = Run["powershell.exe -NoProfile -ExecutionPolicy Bypass -File \"" <> rsScript <> "\""];
Exit[If[IntegerQ[rsExit], rsExit, 2]];
