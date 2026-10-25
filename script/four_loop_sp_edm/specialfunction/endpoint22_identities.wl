(* Imports: exact algebra only; no physical loop calculation or external package. *)
ClearAll["Global`*"];
root = Nest[DirectoryName, $InputFileName, 4];
out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "specialfunction", "endpoint22"}];

(* Calculation: identities used in the positive-form kernel and endpoint maps. *)
h = 1 + r^2 + 2 r c;
hh = a (1 - a) + r^2 z (1 - z) + 2 r c a z;
k2 = 10 v^3 - 15 v^4 + 6 v^5;
k3 = 35 v^4 - 84 v^5 + 70 v^6 - 20 v^7;
checks = <|
  "PositiveHIdentity" -> Expand[hh - ((1 - a - z) (a + r^2 z) + a z h)] === 0,
  "PositiveH0Identity" -> Expand[(a (1 - a) + r^2 z (1 - z)) - (a (1 - a) + r^2 z (a + 1 - a - z))] === 0,
  "PositiveAngularPlus" -> FullSimplify[(h /. c -> Cos[theta]) - ((1 - r)^2 + 4 r Cos[theta/2]^2)] === 0,
  "PositiveAngularMinus" -> FullSimplify[(h /. c -> -Cos[theta]) - ((1 - r)^2 + 4 r Sin[theta/2]^2)] === 0,
  "FirstMeasureAbsorption" -> Together[3 r^3 p/(9 r^3 h^2) ss/h - p ss/(3 h^3)] === 0,
  "SecondMeasureAbsorption" -> Together[3 r^3 (2 ap/(9 r^2 h^2)) tt/h^2 - 2 r ap tt/(3 h^4)] === 0,
  "Korobov2Jacobian" -> Expand[D[k2, v] - 30 v^2 (1 - v)^2] === 0,
  "Korobov3Jacobian" -> Expand[D[k3, v] - 140 v^3 (1 - v)^3] === 0,
  "Korobov2Interval" -> {k2 /. v -> 0, k2 /. v -> 1} === {0, 1},
  "Korobov3Interval" -> {k3 /. v -> 0, k3 /. v -> 1} === {0, 1},
  "Korobov2Reflection" -> Expand[(k2 /. v -> 1 - v) + k2 - 1] === 0,
  "Korobov3Reflection" -> Expand[(k3 /. v -> 1 - v) + k3 - 1] === 0
|>;

(* Exports: separate symbolic validation for the numerical representation. *)
If[!DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
Export[FileNameJoin[{out, "algebraic_checks.json"}], <|
  "AllPassed" -> And @@ Values[checks], "Checks" -> checks,
  "WolframVersion" -> $Version,
  "Scope" -> "Exact coordinate and prefactor identities only; original physical kernels and subtraction scheme unchanged"
|>, "RawJSON"];
Print["ENDPOINT22_IDENTITIES=", And @@ Values[checks]];
If[!And @@ Values[checks], Exit[2]];
