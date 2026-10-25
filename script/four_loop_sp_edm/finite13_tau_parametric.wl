(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Parametric route derived directly from the current exact-D frozen 1+3 scalar kernel. *)

ClearAll["Global`*"];

root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];

out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "finite13"}];

(* Imports: packages and retained inputs *)

data = Get[FileNameJoin[{out, "combined_scalar.wl"}]];

(* Calculation *)

z = data["Variables"];

expr = data["NativeD4"];

num = Numerator[expr];
den = Denominator[expr];

cNative = Cancel[den / (z[[1]] ^ 3 z[[2]] ^ 4 z[[3]] ^ 4 z[[4]] ^ 2 z[[5]] z[[6]] ^ 2)];

base = Expand[(12 num / cNative) /. Thread[z -> {X, Y, X + Y + 2 Z, S + 1, S + 2 T + X + 1,
     S + 2 T + 2 U + X + Y + 2 Z + 1}]];

lap[f_, d_] :=
    Expand[4 S D[f, {S, 2}] + 4 T D[f, S, T] + 4 U D[f, S, U] + 2 d D[f, S] + X D[f, {T, 2}
        ] + Y D[f, {U, 2}] + 2 Z D[f, T, U]];

shift = {S -> a^2 X + b^2 Y + 2 a b Z, T -> -a X - b Z, U -> -a Z - b Y};

mom = NestList[lap[#, 4]&, base, 3];

Print["tau cubic angular numerator zero ", Last[mom] === 0];

p = Table[Expand[(mom[[h + 1]] /. shift) / (4^h Factorial[h])], {h, 0, 2}];

q = a (1 - a) x + b (1 - b) y + 2 b (1 - a) zeta;

pp = Expand[# /. {X -> t x, Y -> t y, Z -> t zeta}]& /@ p;

g = Expand[2 pp[[1]] + (1 + t q) pp[[2]] + (1 + t q) ^ 2 pp[[3]]];

Print["radial polynomial power range ", {Exponent[g, t, Min], Exponent[g, t]}];

Print["radial coefficients counts ", Table[Length[CoefficientRules[Coefficient[g, t, j], {a,
     b, x, y, zeta}]], {j, Exponent[g, t, Min], Exponent[g, t]}]];

coeff = Association @ Table[ToString[j] -> Factor[Coefficient[g, t, j]], {j, Exponent[g, t,
     Min], Exponent[g, t]}];

(* Exports: computed records *)

Put[<|"NativeD4TauGaussianMoments" -> p, "RadialPolynomial" -> g, "RadialCoefficients" -> coeff,
     "q" -> q, "RadialMeasurePower" -> -8, "RadialDenominatorPower" -> 3, "FeynmanWeight" -> (1
     - a) b, "FeynmanDomain" -> "0<b<a<1; a=x5+x6,b=x6", "PhotonShapeDenominator" -> 12 x^3 y^4
     (x + y + 2 zeta) ^ 4, "ThetaMeasure" -> "2/Pi sqrt(1-c^2)dc", "ShapeRadial" -> "x=r,y=1-r,zeta=sqrt(r(1-r))*c",
     "Scope" -> "Native D4 scalar route, not yet full regulated matching", "ExactTauUVHighestMomentVanishes"
     -> Last[mom] === 0|>, FileNameJoin[{out, "tau_parametric.wl"}]];
