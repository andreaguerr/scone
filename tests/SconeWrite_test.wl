(* SconeWrite_test.wl: the cases of tools/SconeWrite.wl, the writer of scone's native format for Mathematica.

     math -script tests/SconeWrite_test.wl        (or: wolframscript -file tests/SconeWrite_test.wl)

   One line is printed for each case, then the count; the exit status is 0 if every case passes and 1
   otherwise.  The cases: the file of examples/01_toy, byte for byte; the eight files of docs/FORMAT.md,
   "One example of each record"; numbers of every kind, each against the text that is expected or against
   its own value; the two messages that are said once; the errors of use, each with its message; what an
   error of use leaves of the file of an earlier run; the two scripts of examples/06_write_your_own.

   The files are written to a temporary folder, which is removed at the end.  If the environment variable
   SCONE_WRITE_TEST_OUT names a folder, they are written there and kept.  The package is tools/SconeWrite.wl of
   the folder above this file, or of the current folder, or the file that the environment variable
   SCONE_WRITE_WL names. *)

Off[General::stop];          (* every message of a kind is wanted, not the first three *)
$MaxExtraPrecision = 2000;   (* the comparisons below are between numbers that agree to 200 digits *)

top = If[StringQ[$InputFileName] && $InputFileName =!= "", ParentDirectory[DirectoryName[ExpandFileName[$InputFileName]]], Directory[]];
If[! FileExistsQ[FileNameJoin[{top, "tools", "SconeWrite.wl"}]], top = Directory[]];
package = If[StringQ[Environment["SCONE_WRITE_WL"]], Environment["SCONE_WRITE_WL"], FileNameJoin[{top, "tools", "SconeWrite.wl"}]];
Get[package];

kept = StringQ[Environment["SCONE_WRITE_TEST_OUT"]];
out = If[kept, Environment["SCONE_WRITE_TEST_OUT"], CreateDirectory[]];
If[! DirectoryQ[out], CreateDirectory[out]];
passed = 0; failed = 0;

case[ok_, name_String, what_String : ""] := (
  If[TrueQ[ok], passed++, failed++];
  Print[If[TrueQ[ok], "ok   ", "FAIL "], name, StringJoin[ConstantArray[" ", Max[1, 52 - StringLength[name]]]], what]);

fileText[f_] := If[FileExistsQ[f], FromCharacterCode[BinaryReadList[f], "UTF8"], "(no file)"];
path[name_] := FileNameJoin[{out, name}];

(* an evaluation with what it prints as messages: {result, text of the messages} *)
SetAttributes[withMessages, HoldFirst];
withMessages[expr_] := Module[{f = path["messages.txt"], s, r},
  s = OpenWrite[f, PageWidth -> Infinity];
  Block[{$Messages = {s}}, r = expr];
  Close[s];
  {r, fileText[f]}];

(* a call that writes a file: the result is the name, the file has this text, and nothing is said *)
SetAttributes[writes, HoldFirst];
writes[call_, file_, text_, name_] := Module[{r, said},
  Quiet[DeleteFile[file]];
  {r, said} = withMessages[call];
  case[r === file && fileText[file] === text && said === "", name,
    If[r =!= file, "returned " <> ToString[r, InputForm], If[said =!= "", "said: " <> StringTake[said, UpTo[80]], ""]]]];

(* a call that is refused: $Failed, the message of this name with these words, and no file *)
SetAttributes[refused, HoldFirst];
refused[call_, file_, message_String, words_List, name_] := Module[{r, said},
  Quiet[DeleteFile[file]];
  {r, said} = withMessages[call];
  case[r === $Failed && StringContainsQ[said, "SconeWrite::" <> message] && AllTrue[words, StringContainsQ[said, #] &] && ! FileExistsQ[file],
    "refused: " <> name, StringTake[StringReplace[said, "\n" -> " "], UpTo[90]]]];

(* the value of a number of the format, exactly *)
exactValue[text_String] := Module[{parts = StringSplit[text, "e" | "E"], mantissa, exponent, digits, decimals},
  mantissa = First[parts];
  exponent = If[Length[parts] > 1, ToExpression[StringReplace[parts[[2]], "+" -> ""]], 0];
  decimals = If[StringContainsQ[mantissa, "."], StringLength[Last[StringSplit[mantissa <> "0", "."]]] - 1, 0];
  digits = StringDelete[mantissa, {"-", "+", "."}];
  If[StringStartsQ[mantissa, "-"], -1, 1] FromDigits[digits] 10^(exponent - decimals)];
digitsOf[text_String] := StringLength[StringDelete[First[StringSplit[text, "e" | "E"]], {"-", "+", "."}]];

(* ---- the file of examples/01_toy ------------------------------------------------------------------------- *)

example1 = "scone-cone-problem 3\nn 4\nobjective 0 0 0 0 1\n# A problem with four unknowns y1, y2, y3, y4, written by hand.  Line 3 says: maximise y4.\n#\n# Record U, unitarity.  With the amplitude T = y1 + i y2, the S-matrix element S = 1 + i T\n# must satisfy |S| <= 1.  The record holds the complex row g of T = g.y, here g = (1, i, 0, 0),\n# as pairs \"real part, imaginary part\".  In the plane (y1, y2) this is the disc of radius 1\n# around the point (0, 1).\nU 1 0 0 1 0 0 0 0\n# Record D, a disc with a centre and a radius: |s_0 + s.y| <= r.  Here r = 1, s_0 = 0 and\n# s = (i, 0, 1, 0), that is |y3 + i y1| <= 1.  The radius is the first number of the record.\nD 1 0 0 0 1 0 0 1 0 0 0\n# Records L, linear inequalities c_0 + p.y >= 0.  Here 0.4 - y2 >= 0 and y3 >= 0.\nL 0.4 0 -1 0 0\nL 0 0 0 1 0\n# Record E, a linear equality c_0 + p.y = 0.  Here 2 y1 + y2 + y3 - y4 = 0.\nE 0 2 1 1 -1\n";

writes[
  SconeWrite[path["example_01.cone"], {y1, y2, y3, y4}, y4, {
    SconeComment["A problem with four unknowns y1, y2, y3, y4, written by hand.  Line 3 says: maximise y4.\n\nRecord U, unitarity.  With the amplitude T = y1 + i y2, the S-matrix element S = 1 + i T\nmust satisfy |S| <= 1.  The record holds the complex row g of T = g.y, here g = (1, i, 0, 0),\nas pairs \"real part, imaginary part\".  In the plane (y1, y2) this is the disc of radius 1\naround the point (0, 1)."],
    SconeUnitarity[y1 + I y2],
    SconeComment["Record D, a disc with a centre and a radius: |s_0 + s.y| <= r.  Here r = 1, s_0 = 0 and\ns = (i, 0, 1, 0), that is |y3 + i y1| <= 1.  The radius is the first number of the record."],
    SconeDisc[1, y3 + I y1],
    SconeComment["Records L, linear inequalities c_0 + p.y >= 0.  Here 0.4 - y2 >= 0 and y3 >= 0."],
    SconeLinear[4/10 - y2],
    SconeLinear[y3],
    SconeComment["Record E, a linear equality c_0 + p.y = 0.  Here 2 y1 + y2 + y3 - y4 = 0."],
    SconeEquality[2 y1 + y2 + y3 - y4]}],
  path["example_01.cone"], example1, "the file of examples/01_toy, byte for byte"];

packaged = FileNameJoin[{top, "examples", "01_toy", "problem.cone"}];
If[FileExistsQ[packaged],
  case[fileText[packaged] === fileText[path["example_01.cone"]], "the same bytes as examples/01_toy/problem.cone"],
  Print["     (examples/01_toy/problem.cone is not next to this file: compared with the text of this file alone)"]];

(* ---- docs/FORMAT.md, "One example of each record" ------------------------------------------------------- *)

head2[objective_String] := "scone-cone-problem 3\nn 2\nobjective " <> objective <> "\n";
writes[SconeWrite[path["u.cone"], {y1, y2}, y2, {SconeUnitarity[y1 + I y2]}], path["u.cone"], head2["0 0 1"] <> "U 1 0 0 1\n",
  "docs/FORMAT.md: unitarity"];
writes[SconeWrite[path["d.cone"], {y1, y2}, y1, {SconeDisc[1/2, -3/10 + y1 + I y2]}], path["d.cone"], head2["0 1 0"] <> "D 0.5 -0.3 0 1 0 0 1\n",
  "docs/FORMAT.md: disc"];
writes[SconeWrite[path["l.cone"], {y1, y2}, y1 + y2, {SconeLinear[y1], SconeLinear[y2], SconeLinear[3 - y1 - 2 y2]}], path["l.cone"],
  head2["0 1 1"] <> "L 0 1 0\nL 0 0 1\nL 3 -1 -2\n", "docs/FORMAT.md: linear inequalities"];
writes[SconeWrite[path["e.cone"], {y1, y2}, y1, {SconeDisc[1, y1 + I y2], SconeEquality[y1 - y2]}], path["e.cone"],
  head2["0 1 0"] <> "D 1 0 0 1 0 0 1\nE 0 1 -1\n", "docs/FORMAT.md: linear equality"];
writes[SconeWrite[path["q.cone"], {y1, y2}, y1, {SconeCone[1 - y1, y1 + I y2]}], path["q.cone"], head2["0 1 0"] <> "Q 1 -1 0 0 0 1 0 0 1\n",
  "docs/FORMAT.md: second-order cone"];
writes[SconeWrite[path["p.cone"], {y1}, y1, {SconeSymmetric[{{1, y1, 0}, {y1, 1, y1}, {0, y1, 1}}]}], path["p.cone"],
  "scone-cone-problem 3\nn 1\nobjective 0 1\nP 3\n1 0\n0 1\n1 0\n0 0\n0 1\n1 0\n", "docs/FORMAT.md: symmetric matrix"];
writes[SconeWrite[path["h.cone"], {y1, y2}, y1 + y2, {SconeHermitian[{{1}, {y1 + I y2, 1}}]}], path["h.cone"],
  head2["0 1 1"] <> "H 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0 0 0 0 0\n", "docs/FORMAT.md: Hermitian matrix, lower triangle"];
writes[SconeWrite[path["h.cone"], {y1, y2}, y1 + y2, {SconeHermitian[{{1, y1 - I y2}, {y1 + I y2, 1}}]}], path["h.cone"],
  head2["0 1 1"] <> "H 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0 0 0 0 0\n", "docs/FORMAT.md: Hermitian matrix, in full"];
writes[SconeWrite[path["c.cone"], {y1, y2}, y2, {SconeCoupled[{{1/2, y1 + I y2}, {y1 + I y2, 1/2}}]}], path["c.cone"],
  head2["0 0 1"] <> "C 2\n0.5 0 0 0 0 0\n0 0 1 0 0 1\n0.5 0 0 0 0 0\n", "docs/FORMAT.md: coupled channels"];

(* ---- rows of numbers, names, several objectives ---------------------------------------------------------- *)

writes[SconeWrite[path["names.cone"], {alpha, beta, gamma}, gamma + 5/2, {SconeLinear[1 - alpha + gamma/2], SconeDisc[2, I + (1 - I) beta]}],
  path["names.cone"],
  "scone-cone-problem 3\nn 3\nobjective 2.5 0 0 1\n# The unknowns, in the order of the columns: y1 = alpha, y2 = beta, y3 = gamma\nL 1 -1 0 0.5\nD 2 0 1 0 0 1 -1 0 0\n",
  "names in a comment, a complex constant"];
writes[SconeWrite[path["indexed.cone"], {g[1], g[2]}, g[2], {SconeUnitarity[g[1] + I g[2]]}], path["indexed.cone"],
  "scone-cone-problem 3\nn 2\nobjective 0 0 1\n# The unknowns, in the order of the columns: y1 = g[1], y2 = g[2]\nU 1 0 0 1\n",
  "unknowns such as g[1]"];
writes[SconeWrite[path["many.cone"], Table[x[k], {k, 30}], x[1], {SconeLinear[1 - Sum[x[k], {k, 30}]]}], path["many.cone"],
  "scone-cone-problem 3\nn 30\nobjective 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\n# The unknowns, in the order of the columns: y1 = x[1], y2 = x[2], y3 = x[3], y4 = x[4], y5 = x[5],\n# y6 = x[6], y7 = x[7], y8 = x[8], y9 = x[9], y10 = x[10], y11 = x[11], y12 = x[12], y13 = x[13],\n# y14 = x[14], y15 = x[15], y16 = x[16], y17 = x[17], y18 = x[18], y19 = x[19], y20 = x[20],\n# y21 = x[21], y22 = x[22], y23 = x[23], y24 = x[24], y25 = x[25], y26 = x[26], y27 = x[27],\n# y28 = x[28], y29 = x[29], y30 = x[30]\nL 1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1\n",
  "thirty names in comments of a hundred characters"];
writes[SconeWrite[path["affine.cone"], {y1, y2}, SconeAffine[0, {1, 1}], {SconeLinear[SconeAffine[3, {-1, -2}]],
    SconeSymmetric[{{SconeAffine[1, {0, 0}]}, {SconeAffine[0, {1, 0}], 1 + y2}}]}], path["affine.cone"],
  head2["0 1 1"] <> "L 3 -1 -2\nP 2\n1 0 0\n0 1 0\n1 0 1\n", "SconeAffine, rows of numbers"];
writes[SconeWrite[path["hfull.cone"], {y1, y2}, y1, {SconeHermitian[{{2, 1 - I y1 + 2 y2}, {1 + I y1 + 2 y2, 3 + y2}}]}], path["hfull.cone"],
  head2["0 1 0"] <> "H 2\n2 0 0 0 0 0\n1 0 0 1 2 0\n3 0 0 0 1 0\n", "a Hermitian matrix in full"];
writes[SconeObjectives[path["objectives.txt"], {y1, y2}, {y1 + y2, "second" -> y2 + 1/2, y1 - y2}], path["objectives.txt"],
  "scone-objectives 3\n0 1 1\nsecond: 0.5 0 1\n0 1 -1\n", "several objectives: the file of --objectives"];

(* ---- numbers ---------------------------------------------------------------------------------------------- *)

Scan[
  Function[{row}, Module[{r, said},
    {r, said} = withMessages[SconeNumber @@ row[[2]]];
    case[r === row[[3]] && said === "", "numbers: " <> row[[1]], If[r === row[[3]], "", "written " <> StringTake[ToString[r], UpTo[60]]]]]],
  {
    {"a whole number", {-12}, "-12"},
    {"a whole number of 2536 digits", {7^3000}, IntegerString[7^3000]},
    {"zero", {0}, "0"},
    {"a fraction that ends", {-3/8}, "-0.375"},
    {"a fraction that ends, small", {1/2^30}, "9.31322574615478515625e-10"},
    {"two fifths", {4/10}, "0.4"},
    {"a fraction that ends, within the digits asked", {1/4, "Digits" -> 12}, "0.25"},
    {"a number with a precision that is short", {N[1/1024, 40]}, "0.0009765625"},
    {"a zero with an accuracy", {0``20}, "0"},
    {"a whole number with a precision", {N[1200, 30]}, "1200"}
  }];
Scan[
  Function[{row}, Module[{r, said},
    {r, said} = withMessages[SconeNumber @@ row[[2]]];
    case[r === row[[3]] && StringContainsQ[said, "SconeWrite::rounded"] === False, "numbers: " <> row[[1]],
      If[r === row[[3]], "", "written " <> StringTake[ToString[r], UpTo[60]]]]]],
  {
    {"a fraction rounded to 30 digits", {2/3, "Digits" -> 30}, "0." <> StringJoin[ConstantArray["6", 29]] <> "7"},
    {"a fraction rounded, a tie to even", {1/8, "Digits" -> 2}, "0.12"},
    {"a fraction rounded upwards to a power of ten", {99995/1000, "Digits" -> 4}, "100"},
    {"a large fraction", {10^40/7, "Digits" -> 5}, "14286e35"},
    {"a small fraction", {1/(7 10^40), "Digits" -> 5}, "1.4286e-41"},
    {"the square root of two", {Sqrt[2], "Digits" -> 20}, "1.4142135623730950488"},
    {"pi", {Pi, "Digits" -> 10}, "3.141592654"},
    {"a large exact number", {E^100, "Digits" -> 5}, "26881e39"}
  }];

(* a number with a precision: the text states its value to that precision and beyond, with all its digits *)
Scan[
  Function[{row}, Module[{x = row[[2]], text, value, binary},
    text = SconeNumber[x];
    If[StringQ[text],
      value = exactValue[text];
      binary = SetPrecision[x, Infinity];
      case[Abs[value - binary] <= Abs[binary] 10^-(Ceiling[Precision[x]] + 2) && Abs[value - row[[3]]] <= Abs[row[[3]]] 10^-(row[[4]]) && digitsOf[text] >= row[[4]],
        "numbers: " <> row[[1]], ToString[digitsOf[text]] <> " digits for the precision " <> ToString[Round[Precision[x]]] <> ": " <> StringTake[text, UpTo[30]]],
      case[False, "numbers: " <> row[[1]], "no text"]]]],
  {
    {"a third to 50 digits", N[1/3, 50], 1/3, 50},
    {"2^-300 to 50 digits", N[2^-300, 50], 2^-300, 50},
    {"pi to 60 digits, less three", N[Pi, 60] - 3, Pi - 3, 58},
    {"a large number to 40 digits", N[10^100/3, 40], 10^100/3, 40},
    {"a small number to 200 digits", N[Exp[-400], 200], Exp[-400], 200}
  }];

(* machine numbers: the text gives the same machine number back, and is as short as Mathematica's own *)
Scan[
  Function[{row}, Module[{x = row[[2]], r, said},
    {r, said} = withMessages[SconeNumber[x]];
    case[StringQ[r] && SetPrecision[N[exactValue[r]], Infinity] == SetPrecision[x, Infinity] && (row[[3]] === None || r === row[[3]]) && said === "",
      "numbers: " <> row[[1]], ToString[r]]]],
  {
    {"the machine number 0.1", 0.1, "0.1"},
    {"the machine number 0.1 + 0.2", 0.1 + 0.2, "0.30000000000000004"},
    {"the machine number 1/3.", 1/3., "0.3333333333333333"},
    {"a small machine number", 1.*^-5, "0.00001"},
    {"a large machine number", 1.5*^300, "15e299"},
    {"a negative machine number", -0.375, "-0.375"},
    {"the machine number 100.", 100., "100"},
    {"the machine number 2/3.", 2/3., None},
    {"the smallest machine number above 1", 1. + $MachineEpsilon, None},
    {"a machine number of 1e-300", 1.2345678901234567*^-300, None},
    {"a machine zero", 0., "0"}
  }];

refused[SconeNumber[1/3], path["none"], "digits", {"SconeNumber: the number 1/3 has no decimal expansion that ends", "\"Digits\" -> n"}, "a third, without digits"];
refused[SconeNumber[Pi], path["none"], "digits", {"the number Pi"}, "pi, without digits"];
refused[SconeNumber[I], path["none"], "real", {"is not a real number"}, "a complex number where a real one stands"];
refused[SconeNumber[someSymbol], path["none"], "number", {"someSymbol is not a number"}, "a symbol"];
refused[SconeNumber[Infinity], path["none"], "number", {"is not a number"}, "an infinity"];
refused[SconeNumber[0.5, "MachineNumbers" -> False], path["none"], "nomachine", {"0.5 is a machine number"}, "a machine number, when asked"];
refused[SconeNumber[1/3, "Digits" -> 0], path["none"], "option", {"1 or more; it is 0"}, "digits that are no number of digits"];
Module[{r, said},
  {r, said} = withMessages[SconeNumber[1, "Digit" -> 3]];
  case[r === $Failed && StringCount[said, "::"] == 1 && StringContainsQ[said, "SconeWrite::optx"] && StringContainsQ[said, "\"Digit\" is not an option"],
    "refused: an option that is none", StringTake[StringReplace[said, "\n" -> " "], UpTo[90]]]];

(* what is said once *)
Module[{r, said, f = path["machine.cone"]},
  {r, said} = withMessages[SconeWrite[f, {y1, y2}, 1.5 y1, {SconeDisc[1, y1 + 1. I y2]}]];
  case[r === f && fileText[f] === head2["0 1.5 0"] <> "D 1 0 0 1 0 0 1\n" && StringCount[said, "SconeWrite::machine"] == 1
      && StringContainsQ[said, "2 of the numbers given were machine numbers"] && StringContainsQ[said, "the first in the objective"],
    "machine numbers are written, and said once", StringTake[StringReplace[said, "\n" -> " "], UpTo[70]]]];
Module[{r, said, f = path["rounded.cone"]},
  {r, said} = withMessages[SconeWrite[f, {y1}, y1, {SconeLinear[1/3 - y1/7]}, "Digits" -> 12]];
  case[r === f && fileText[f] === "scone-cone-problem 3\nn 1\nobjective 0 1\nL 0.333333333333 -0.142857142857\n" && StringCount[said, "SconeWrite::rounded"] == 1
      && StringContainsQ[said, "2 of the numbers"] && StringContainsQ[said, "constraint 1 (SconeLinear)"],
    "rounded numbers are said once", StringTake[StringReplace[said, "\n" -> " "], UpTo[70]]]];

(* a row of numbers with a precision, read back *)
Module[{f = path["precision.cone"], numbers, values},
  SconeWrite[f, {y1, y2}, y1, {SconeLinear[N[Pi, 60] - N[E, 60] y1 + N[1/3, 60] y2]}];
  numbers = Rest[StringSplit[Last[StringSplit[fileText[f], "\n"]], " "]];
  values = exactValue /@ numbers;
  case[Length[values] == 3 && Abs[values[[1]] - Pi] < 10^-59 && Abs[values[[2]] + E] < 10^-59 && Abs[values[[3]] - 1/3] < 10^-60 && Min[digitsOf /@ numbers] >= 60,
    "a row of numbers with 60 digits", ToString[digitsOf /@ numbers] <> " digits"]];

(* a machine number next to a number of 60 digits does not shorten it *)
Module[{f = path["mixed.cone"], numbers, r, said},
  {r, said} = withMessages[SconeWrite[f, {y1, y2}, y1, {SconeLinear[1/4 + N[Pi, 60] y1 + 0.5 y2]}]];
  numbers = Rest[StringSplit[Last[StringSplit[fileText[f], "\n"]], " "]];
  case[Length[numbers] == 3 && numbers[[1]] === "0.25" && numbers[[3]] === "0.5" && Abs[exactValue[numbers[[2]]] - Pi] < 10^-59
      && StringContainsQ[said, "1 of the numbers given were machine numbers"],
    "a machine number next to a number of 60 digits", ToString[digitsOf[numbers[[2]]]] <> " digits kept"]];

(* a larger problem, from expressions and from rows of numbers: the same file *)
Module[{n = 40, vars, data, f1 = path["large_expressions.cone"], f2 = path["large_rows.cone"]},
  SeedRandom[20];
  vars = Table[z[k], {k, n}];
  data = Table[RandomReal[{-1, 1}, n + 1, WorkingPrecision -> 50], {200}];
  SconeWrite[f1, vars, Total[vars],
    Append[Table[SconeLinear[First[row] + Rest[row] . vars], {row, data}], SconeDisc[40, Sum[(1 + I 2^-k) z[k], {k, n}]]]];
  SconeWrite[f2, vars, SconeAffine[0, ConstantArray[1, n]],
    Append[Table[SconeLinear[SconeAffine[First[row], Rest[row]]], {row, data}], SconeDisc[40, SconeAffine[0, Table[1 + I 2^-k, {k, n}]]]]];
  case[fileText[f1] === fileText[f2] && StringLength[fileText[f1]] > 400000 && Length[StringSplit[fileText[f1], "\n"]] == 210,
    "200 rows of 50 digits, from expressions and from numbers",
    ToString[StringLength[fileText[f1]]] <> " and " <> ToString[StringLength[fileText[f2]]] <> " characters, " <> ToString[Length[StringSplit[fileText[f1], "\n"]]] <> " lines"]];

(* ---- errors of use ---------------------------------------------------------------------------------------- *)

bad = path["refused.cone"];
refused[SconeWrite[bad, {y1, y2, y1}, y1, {SconeLinear[y1]}], bad, "twice", {"The unknown y1 is named twice, at the places 1 and 3"}, "a name used twice"];
refused[SconeWrite[bad, {y1, 3}, y1, {SconeLinear[y1]}], bad, "unknowns", {"{y1, 3}"}, "a number among the unknowns"];
refused[SconeWrite[bad, {}, 1, {SconeLinear[1]}], bad, "unknowns", {"{}"}, "no unknown"];
refused[SconeWrite[bad, {y1, y2}, y1 y2, {SconeLinear[y1 + y2]}], bad, "affine", {"the objective: y1*y2 is not affine"}, "an objective that is not affine"];
refused[SconeWrite[bad, {y1, y2}, y1, {SconeLinear[1 - y2], SconeLinear[y1^2]}], bad, "affine", {"constraint 2 (SconeLinear): y1^2 is not affine"}, "a constraint that is not affine"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[1 + someSymbol y1]}], bad, "number", {"constraint 1 (SconeLinear): someSymbol is not a number"}, "a symbol for a coefficient"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[I y1]}], bad, "real", {"constraint 1 (SconeLinear): I is not a real number"}, "a complex coefficient in a linear row"];
refused[SconeWrite[bad, {y1}, y1, {SconeUnitarity[1 + y1]}], bad, "constant", {"the amplitude has the constant part 1", "SconeDisc[1, 1 + I T]"}, "unitarity with a constant"];
refused[SconeWrite[bad, {y1}, y1, {SconeDisc[0, y1]}], bad, "radius", {"this one is 0"}, "a radius that is zero"];
refused[SconeWrite[bad, {y1}, y1, {SconeDisc[-1, y1]}], bad, "radius", {"this one is -1"}, "a radius that is negative"];
refused[SconeWrite[bad, {y1, y2}, y1, {SconeSymmetric[{{1, y1}, {y1 + y2, 1}}]}], bad, "symmetric", {"entry (2, 1) is not equal to entry (1, 2)"}, "a matrix that is not symmetric"];
refused[SconeWrite[bad, {y1}, y1, {SconeHermitian[{{1, I y1}, {I y1, 1}}]}], bad, "hermitian", {"entry (2, 1) is not the complex conjugate of entry (1, 2)"}, "a matrix that is not Hermitian"];
refused[SconeWrite[bad, {y1}, y1, {SconeHermitian[{{1 + I y1}}]}], bad, "diagonal", {"entry (1, 1)"}, "a Hermitian diagonal that is not real"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[1 - y1], SconeSymmetric[Table[1, {i, 65}, {j, i}]]}], bad, "size", {"the matrix has 65 rows"}, "a matrix of 65 rows"];
refused[SconeWrite[bad, {y1}, y1, {SconeSymmetric[{{1, 2, 3}, {2, 1}, {3, 1, 1}}]}], bad, "matrix", {"constraint 1 (SconeSymmetric)"}, "a ragged matrix"];
refused[SconeWrite[bad, {y1, y2}, y1, {SconeLinear[SconeAffine[0, {1, 2, 3}]]}], bad, "row", {"a list p of 2 numbers"}, "SconeAffine with a row of the wrong length"];
refused[SconeWrite[bad, {y1, y2}, y1 + y2, {SconeLinear[1 - y1]}], bad, "unused", {"The unknown y2 (number 2) is in no constraint"}, "an unknown in no constraint"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[1 - y1], y1 >= 0}], bad, "record", {"Element 2 of the list of constraints, y1 >= 0, is not a constraint"}, "an element that is no constraint"];
refused[SconeWrite[bad, {y1}, y1, {SconeComment["nothing else"]}], bad, "none", {"no constraint"}, "no constraint"];
refused[SconeWrite[bad, {y1}, y1], bad, "args", {"takes the name of a file"}, "a call without the constraints"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[0.5 - y1]}, "MachineNumbers" -> False], bad, "nomachine", {"constraint 1 (SconeLinear): 0.5 is a machine number"}, "a machine number, when asked"];
refused[SconeWrite[bad, {y1}, y1, {SconeLinear[1/3 - y1]}], bad, "digits", {"constraint 1 (SconeLinear): the number 1/3"}, "a third in a constraint, without digits"];
refused[SconeWrite[FileNameJoin[{out, "no such folder", "x.cone"}], {y1}, y1, {SconeLinear[1 - y1]}], bad, "file", {"cannot be written"}, "a file in a folder that is not there"];
refused[SconeObjectives[bad, {y1}, {"Up" -> y1, "up" -> -y1}], bad, "labeltwice", {"The label up is used twice"}, "a label used twice"];
refused[SconeObjectives[bad, {y1}, {"a/b" -> y1}], bad, "label", {"a/b"}, "a label that names no folder"];

(* After an error of use the call returns $Failed and the file of an earlier run is still there, unchanged, and
   the evaluation goes on: a script has to test what SconeWrite returns. *)
Module[{f = path["earlier.cone"], before, r, said},
  SconeWrite[f, {y1}, y1, {SconeLinear[1 - y1]}];
  before = fileText[f];
  {r, said} = withMessages[SconeWrite[f, {y1}, y1, {SconeLinear[1/3 - y1]}]];
  case[r === $Failed && StringContainsQ[said, "SconeWrite::digits"] && fileText[f] === before && before === "scone-cone-problem 3\nn 1\nobjective 0 1\nL 1 -1\n",
    "after an error of use the file of an earlier run stays", "the call returns $Failed, and the file has the text of the earlier call"]];

(* ---- the scripts of examples/06_write_your_own, where that folder is next to this file --------------------- *)

(* Each script is run in a copy of its folder, with the package two folders above it, where the script looks for
   it.  It writes the file of the packaged folder, byte for byte, says nothing, and does not end the kernel.  (After
   an error of use its last line ends the kernel with exit status 1: that cannot be a case of this file.) *)
examples = FileNameJoin[{top, "examples", "06_write_your_own"}];
If[DirectoryQ[examples],
  Module[{root = path["scripts"], here},
    here = FileNameJoin[{root, "examples", "06_write_your_own"}];
    Quiet[DeleteDirectory[root, DeleteContents -> True]];
    CreateDirectory[FileNameJoin[{root, "tools"}], CreateIntermediateDirectories -> True];
    CreateDirectory[here, CreateIntermediateDirectories -> True];
    CopyFile[package, FileNameJoin[{root, "tools", "SconeWrite.wl"}]];
    Scan[
      Function[{pair}, Module[{r, said},
        CopyFile[FileNameJoin[{examples, pair[[1]]}], FileNameJoin[{here, pair[[1]]}]];
        SetDirectory[here];
        {r, said} = withMessages[Get[pair[[1]]]];
        ResetDirectory[];
        case[said === "" && fileText[FileNameJoin[{here, pair[[2]]}]] === fileText[FileNameJoin[{examples, pair[[2]]}]],
          "examples/06_write_your_own/" <> pair[[1]], "writes the " <> pair[[2]] <> " of its folder, byte for byte"]]],
      {{"write_problem.wl", "problem.cone"}, {"each_record.wl", "each_record.cone"}}]],
  Print["     (examples/06_write_your_own is not next to this file: its two scripts were not run)"]];

Quiet[DeleteFile[path["messages.txt"]]];
If[! kept, DeleteDirectory[out, DeleteContents -> True]];
Print[passed, " of ", passed + failed, " cases passed"];
If[! TrueQ[sconeWriteTestStays], Exit[If[failed == 0, 0, 1]]];
