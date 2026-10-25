(* Resolve inputs within this relocatable project; preserve existing call interfaces. *)
BeginPackage["Tau2EMatch`PortableIO`"];
RelocatedInputPath::usage = "Resolve a project-relative input path.";
HistoricalAssetAvailableQ::usage = "Test whether a project input exists.";
HistoricalReferenceText::usage = "Read a project input as text.";
PresentationFileNames::usage = "List matching files in a project directory.";
Begin["`Private`"];
root = Nest[DirectoryName, $InputFileName, 3];
RelocatedInputPath[p_String] := If[StringMatchQ[p, LetterCharacter ~~ ":" ~~ ("/" | "\\") ~~ ___] || StringStartsQ[p, "/" | "\\"], p, FileNameJoin[{root, p}]];
HistoricalAssetAvailableQ[p_String] := FileExistsQ[RelocatedInputPath[p]];
HistoricalReferenceText[p_String] := Import[RelocatedInputPath[p], "Text"];
PresentationFileNames[pattern_, directory_String] := FileNames[pattern, RelocatedInputPath[directory]];
End[];
EndPackage[];
