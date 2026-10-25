(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Independent finite-evolution validation of the actual
   completed static-leading RGE.  This checks cancellation of logarithms
   along full Wilson trajectories, not just a differential identity. *)

ClearAll["Global`*"];

(* Calculation *)

rvRoot = Nest[DirectoryName, $InputFileName, 4];

rvOut = FileNameJoin[{rvRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

rvNames = {"extended_rg.wl"};

rvPaths = FileNameJoin[{rvOut, #}]& /@ rvNames;
rvData = AssociationThread[rvNames, Get /@
    rvPaths];

rvRG = rvData["extended_rg.wl"];
rvGamma = rvRG["MSGammaMatrix"];

rvS = rvRG["PhysicalZeroFiniteCoordinateConversion"];

rvH = rvRG["MSObservableRow"];
rvHDG = rvRG["ConvertedObservableRow"];

rvInitial = {xe0, dt0, hat0, mixed0, k0};

rvEvolution = IdentityMatrix[5] + tt rvGamma + tt^2 rvGamma . rvGamma / 2;

rvState = Expand[rvEvolution . rvInitial];

rvObserved = FullSimplify[(rvH /. lm -> lm0 + 2 tt) . rvState];

rvObservedInitial = FullSimplify[(rvH /. lm -> lm0) . rvInitial];

rvDGState = FullSimplify[rvS . rvState];

rvSourceOnly = FullSimplify[rvState /. {hat0 -> 0, mixed0 -> 0}];

rvDGSourceOnly = FullSimplify[rvDGState /. {hat0 -> 0, mixed0 -> 0}];

(* extended_rg is source-only at this order: d/d log(mu)=Gamma x;
   L=log(mu²/M²). Nonzero initial evanescent coefficients are allowed. *)

rvChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "ActualGammaIsNilpotentAtThirdPower" -> rvGamma . rvGamma
    . rvGamma === ConstantArray[0, {5, 5}], "FiniteEvolutionSolvesWilsonEquationExactly" -> FullSimplify[
    D[rvState, tt] - rvGamma . rvState] === ConstantArray[0, 5], "PhysicalObservableConstantAlongArbitraryMSWilsonTrajectory"
     -> FullSimplify[rvObserved - rvObservedInitial] === 0, "ConvertedElectronDipoleCoordinateConstantAlongArbitraryTrajectory"
     -> D[rvDGState[[1]], tt] === 0, "ConvertedObservableAndMSObservableAgreeAtEveryScale" -> FullSimplify[
    (rvHDG /. lm -> lm0 + 2 tt) . rvDGState - rvObserved] === 0, "ActualMSDoubleLogCoefficient"
     -> Coefficient[rvSourceOnly[[1]], tt, 2] === k0 / 24, "ActualMixedContactDoubleLogCoefficient"
     -> Coefficient[rvSourceOnly[[4]], tt, 2] === -k0 / 576, "FiniteE3FeedbackCancelsPhysicalDipoleDoubleLog"
     -> FullSimplify[Coefficient[rvSourceOnly[[1]] + 24 rvSourceOnly[[4]], tt, 2]] === 0, "AllSourceLogarithmsCancelInConvertedElectronDipole"
     -> rvDGSourceOnly[[1]] === xe0, "StaticEffectiveTauDipoleConstantAlongTrajectory" -> FullSimplify[
    rvState[[2]] - rvState[[5]] (lm0 + 2 tt) - (dt0 - k0 lm0)] === 0, "ArbitraryFinitePhysicalBSPDoesNotAffectScaleCancellation"
     -> FreeQ[FullSimplify[rvObserved - rvObservedInitial], BSP], "OffshellBasisClosureStillIncomplete"
     -> rvRG["FullDerivativeEOMOffshellClosureComputed"] === False, "FullPhysicalFiniteSourceMatchingStillSeparate"
     -> rvRG["CompleteFourLoopFiniteBSPComputed"] === False|>;

rvResult = <|
     "ScaleParameter" -> "tt=log(mu/mu0), lm=lm0+2tt; OS e and masses fixed at this order", "GeneralInitialMSWilsonCoordinates"
     -> rvInitial, "ExactMSEvolutionMatrix" -> rvEvolution, "ExactMSWilsonTrajectory" -> rvState,
     "ExactPhysicalZeroWilsonTrajectory" -> rvDGState, "ObservableAlongTrajectory" -> rvObserved,
     "ObservableAtInitialScale" -> rvObservedInitial, "SourceOnlyInitialEvanescentZeroMSTrajectory"
     -> rvSourceOnly, "SourceOnlyPhysicalZeroElectronDipoleCoordinate" -> rvDGSourceOnly[[1]],
     "Assumptions" -> "This is the leading C_SP source order, with higher QED running of C_SP and homogeneous alpha*d_tau corrections excluded consistently. It does not assume zero finite BSP or zero independent electron-dipole matching data.",
     "StaticLeadingPhysicalSourceScaleInvarianceValidated" -> And @@ Values[rvChecks], "CompleteGeneralOffshellOperatorBasis"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> rvChecks, "AllPassed" -> And @@
     Values[rvChecks] |>;

(* Exports: computed records *)

Put[rvResult, FileNameJoin[{rvOut, "extended_rg_validation.wl"}]];

Export[FileNameJoin[{rvOut, "extended_rg_validation_checks.json"}], <|"Checks" -> rvChecks,
     "AllPassed" -> And @@ Values[rvChecks],    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EXTENDED_RG_VALIDATION_CHECKS=", rvChecks];

If[!TrueQ[And @@ Values[rvChecks]],
    Exit[2]
];
