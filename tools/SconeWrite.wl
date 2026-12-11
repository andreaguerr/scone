(* ::Package:: *)

(* SconeWrite.wl: write a problem in scone's native format from Mathematica.

     Get["tools/SconeWrite.wl"]
     SconeWrite["problem.cone", {y1, y2, y3, y4}, y4, {
        SconeUnitarity[y1 + I y2],             (* |1 + I T| <= 1 with T = y1 + I y2 *)
        SconeDisc[1, y3 + I y1],               (* |y3 + I y1| <= 1 *)
        SconeLinear[4/10 - y2],                (* 4/10 - y2 >= 0 *)
        SconeLinear[y3],                       (* y3 >= 0 *)
        SconeEquality[2 y1 + y2 + y3 - y4]}]   (* 2 y1 + y2 + y3 - y4 == 0 *)

   The file that these lines write is examples/01_toy/problem.cone without its comments.
   docs/FORMAT.md defines the format; docs/WRITING.md has a smaller example with its result, and
   one example of each kind of constraint.

   THE PROBLEM.  SconeWrite[file, unknowns, objective, constraints] writes: maximise the
   objective over real values of the unknowns, subject to the constraints.  The unknowns are
   a list of symbols, or of expressions such as y[1], that have no values.  The objective and
   every expression in a constraint are affine in the unknowns: a number plus a combination
   of the unknowns with numbers as coefficients.  The function returns the name of the file,
   or $Failed after a message that names what is wrong; then nothing is written.

   THE CONSTRAINTS, one function for each kind of record:

     SconeUnitarity[T]      U   |1 + I T| <= 1, T without a constant and with complex coefficients
     SconeDisc[r, S]        D   |S| <= r, S with complex coefficients, the radius r > 0
     SconeLinear[expr]      L   expr >= 0
     SconeEquality[expr]    E   expr == 0
     SconeCone[t, z]        Q   t >= |z|, t with real coefficients, z with complex ones
     SconeSymmetric[m]      P d the real symmetric d x d matrix m is positive semidefinite
     SconeHermitian[m]      H d the complex Hermitian d x d matrix m is positive semidefinite
     SconeCoupled[m]        C k the complex symmetric k x k matrix m has its largest singular value <= 1
     SconeComment["text"]   a line that begins with #

   A matrix m is given in full, {{m11, m12}, {m21, m22}}, or by its lower triangle,
   {{m11}, {m21, m22}}.  A matrix given in full must be symmetric (SconeSymmetric,
   SconeCoupled) or Hermitian (SconeHermitian).

   ROWS OF NUMBERS.  Where the rows of a problem are lists of numbers, SconeAffine[c0, {p1,
   ..., pn}] stands for c0 + p1 y1 + ... + pn yn and can be used wherever an expression in
   the unknowns can: SconeLinear[SconeAffine[c0, p]].  No expression is then built or taken
   apart.

   NUMBERS.  Every number is written with the digits that it has.

     an integer                   as it is
     a rational number            its decimal expansion, in full if that expansion ends: 3/8 is 0.375
     a number with a precision    (N[x, 60], or what a computation with such numbers gives): with the
                                  digits of its precision and three more, and with every digit that
                                  its mantissa holds beyond those; exactly if it has fewer digits
     a machine number             the shortest decimal number that gives the same machine number back
                                  (15 to 17 digits); see MACHINE NUMBERS

   DIGITS.  1/3, Sqrt[2] and Pi have no decimal expansion that ends.  With the option
   "Digits" -> n such a number is written rounded to n significant digits, to nearest, and
   so is a rational number whose expansion has more than n digits; one message then says how
   many numbers were rounded.  Without the option such a number stops the call with a
   message.  A number that has a precision is not touched by this option.

   MACHINE NUMBERS.  A machine number holds 16 digits.  If the numbers of a problem were
   computed with more, a machine number among them has lost the rest before this file sees
   it (docs/FORMAT.md, "Numbers written with few digits", says what that costs).  SconeWrite
   therefore says in one message how many machine numbers it was given and where the first
   one stood.  With "MachineNumbers" -> False a machine number stops the call instead.

   SEVERAL OBJECTIVES.  SconeObjectives[file, unknowns, {objective, "label" -> objective,
   ...}] writes a file for the option --objectives of scone: the line "scone-objectives 3",
   then one objective on each line, written as line 3 of a problem file, the constant first.

   SconeNumber[x] gives the text with which a real number x is written.

   Tried with Mathematica 14.3 (tests/SconeWrite_test.wl).

   The licence is MIT; see LICENSE. *)

BeginPackage["SconeWrite`"];

SconeWrite::usage = "SconeWrite[file, {y1, ..., yn}, objective, {constraint, ...}] writes the problem \"maximise the objective subject to the constraints\" to file, in the native format of scone (docs/FORMAT.md). The objective and the expressions of the constraints are affine in the unknowns y1, ..., yn. It returns file, or $Failed after a message that names what is wrong. Options: \"Digits\" -> n writes a number that has no decimal expansion that ends, such as 1/3 or Sqrt[2], rounded to n significant digits (the default None refuses such a number); \"MachineNumbers\" -> False refuses machine numbers (by default they are written, and one message says how many there were).";
SconeUnitarity::usage = "SconeUnitarity[T] is the constraint |1 + I T| <= 1 (record U), the unitarity of one partial wave with the amplitude T. T is a combination of the unknowns with complex coefficients, without a constant.";
SconeDisc::usage = "SconeDisc[r, S] is the constraint |S| <= r (record D). S is affine in the unknowns with complex coefficients, and the radius r is a positive number.";
SconeLinear::usage = "SconeLinear[expr] is the linear inequality expr >= 0 (record L).";
SconeEquality::usage = "SconeEquality[expr] is the linear equality expr == 0 (record E).";
SconeCone::usage = "SconeCone[t, z] is the second-order cone t >= |z| (record Q). t is affine in the unknowns with real coefficients, z with complex ones.";
SconeSymmetric::usage = "SconeSymmetric[m] says that the real symmetric matrix m, whose entries are affine in the unknowns, is positive semidefinite (record P). m is the matrix in full, or its lower triangle {{m11}, {m21, m22}, ...}.";
SconeHermitian::usage = "SconeHermitian[m] says that the complex Hermitian matrix m, whose entries are affine in the unknowns, is positive semidefinite (record H). m is the matrix in full, or its lower triangle.";
SconeCoupled::usage = "SconeCoupled[m] says that the complex symmetric matrix m, whose entries are affine in the unknowns, has its largest singular value at most 1 (record C): the unitarity of coupled channels. m is the matrix in full, or its lower triangle.";
SconeComment::usage = "SconeComment[\"text\"], in the list of constraints, is a comment: a line that begins with #, or several if the text has line ends.";
SconeAffine::usage = "SconeAffine[c0, {p1, ..., pn}] stands for the affine function c0 + p1 y1 + ... + pn yn, given by its numbers. It can be used wherever a constraint takes an expression in the unknowns.";
SconeObjectives::usage = "SconeObjectives[file, {y1, ..., yn}, {objective, \"label\" -> objective, ...}] writes a file of objectives for the option --objectives of scone: the line \"scone-objectives 3\", then one objective on each line, the constant first. It takes the options of SconeWrite.";
SconeNumber::usage = "SconeNumber[x] gives the text with which SconeWrite writes the real number x. It takes the options of SconeWrite.";

Begin["`Private`"];

SconeWrite::args = "SconeWrite[file, {y1, ..., yn}, objective, {constraint, ...}] takes the name of a file, the list of the unknowns, the objective and the list of the constraints.";
SconeWrite::optx = "`1` is not an option of SconeWrite: the options are \"Digits\" and \"MachineNumbers\".";
SconeWrite::option = "The option \"Digits\" is None or a whole number of digits, 1 or more; it is `1`.";
SconeWrite::unknowns = "The unknowns must be a list of symbols, or of expressions such as y[1], that have no values: `1`.";
SconeWrite::twice = "The unknown `1` is named twice, at the places `2` and `3` of the list of unknowns.";
SconeWrite::affine = "`1`: `2` is not affine in the unknowns.";
SconeWrite::number = "`1`: `2` is not a number.";
SconeWrite::real = "`1`: `2` is not a real number, and a real number is expected here.";
SconeWrite::digits = "`1`: the number `2` has no decimal expansion that ends. Give the option \"Digits\" -> n, and such a number is written rounded to n significant digits.";
SconeWrite::nomachine = "`1`: `2` is a machine number, and the option \"MachineNumbers\" -> False refuses machine numbers.";
SconeWrite::machine = "`1` of the numbers given were machine numbers (16 digits), the first in `2`. Each is written with the digits that it has. If the numbers were computed with more digits, the others were lost before this file was written (docs/FORMAT.md, \"Numbers written with few digits\").";
SconeWrite::rounded = "`1` of the numbers have no decimal expansion that ends, or more than `2` digits, the first in `3`: they are written rounded to `2` significant digits.";
SconeWrite::constant = "`1`: the amplitude has the constant part `2`. The record U is |1 + I g.y| <= 1, without a constant: write this constraint as SconeDisc[1, 1 + I T].";
SconeWrite::radius = "`1`: the radius of a disc must be a positive number, and this one is `2`.";
SconeWrite::matrix = "`1`: give the matrix as a list of d rows of d entries, or its lower triangle as rows of 1, 2, ..., d entries.";
SconeWrite::size = "`1`: the matrix has `2` rows, and the size of a matrix record lies between 1 and 64.";
SconeWrite::symmetric = "`1`: entry (`2`, `3`) is not equal to entry (`3`, `2`): the matrix is not symmetric.";
SconeWrite::hermitian = "`1`: entry (`2`, `3`) is not the complex conjugate of entry (`3`, `2`): the matrix is not Hermitian.";
SconeWrite::diagonal = "`1`: entry (`2`, `2`), on the diagonal of a Hermitian matrix, must be real.";
SconeWrite::row = "`1`: SconeAffine[c0, p] takes a list p of `2` numbers, one for each unknown.";
SconeWrite::record = "Element `1` of the list of constraints, `2`, is not a constraint. A constraint is SconeUnitarity[T], SconeDisc[r, S], SconeLinear[expr], SconeEquality[expr], SconeCone[t, z], SconeSymmetric[m], SconeHermitian[m], SconeCoupled[m] or SconeComment[text].";
SconeWrite::none = "The list of constraints holds no constraint.";
SconeWrite::unused = "The unknown `1` (number `2`) is in no constraint. Every unknown must appear in a constraint, and scone refuses a file in which one does not.";
SconeWrite::file = "The file `1` cannot be written.";
SconeWrite::label = "`1` cannot be a label: a label names the folder of a result; it is a text without \"/\", \":\" and line ends, with no blank at either end, that does not begin with \"#\" and is neither \".\" nor \"..\".";
SconeWrite::labeltwice = "The label `1` is used twice. Labels must differ in more than the case of their letters, and an objective without a label is called obj and its place, counting from 0.";

(* an error of use: the message, and the end of the call *)
SetAttributes[fail, HoldFirst];
fail[name_, args___] := (Message[name, args]; Throw[$Failed, sconeTag]);

(* an expression as a short text, for a message *)
show[x_] := With[{t = ToString[x, InputForm]}, If[StringLength[t] > 60, StringTake[t, 40] <> "...", t]];

(* The state of one call: the option "Digits"; whether machine numbers are taken; how many machine numbers and how
   many rounded numbers there were, and where the first of each stood; the place that a message names; the place of
   each unknown in their list; which of them a constraint has mentioned; the number of constraints; the place in the
   list of constraints. *)
$digits = None; $machineOK = True; $machine = 0; $machineWhere = None; $rounded = 0; $roundedWhere = None;
$where = ""; $index = <||>; $used = {}; $count = 0; $position = 0;

(* ---- numbers ------------------------------------------------------------------------------------------- *)

(* the whole number m times 10^e, as the format writes a number, with every digit: 0.4, -1200, 2.5e-7 *)
decimalText[0, _] := "0";
decimalText[m_Integer, e0_Integer] := Module[{z = IntegerExponent[m, 10], digits, e, point, sign = If[m < 0, "-", ""]},
  digits = IntegerString[Quotient[Abs[m], 10^z]];
  e = e0 + z;
  point = StringLength[digits] + e;   (* the number of digits in front of the decimal point *)
  Which[
    0 <= e <= 20, sign <> digits <> StringJoin[ConstantArray["0", e]],
    e > 20, sign <> digits <> "e" <> IntegerString[e],
    point > 0, sign <> StringTake[digits, point] <> "." <> StringDrop[digits, point],
    point > -6, sign <> "0." <> StringJoin[ConstantArray["0", -point]] <> digits,
    True, sign <> StringTake[digits, 1] <> If[StringLength[digits] > 1, "." <> StringDrop[digits, 1], ""] <> "e-" <> IntegerString[1 - point]]];

(* the number of digits of the whole number m, which is not zero, without the zeros at its end *)
significant[m_Integer] := IntegerLength[Quotient[Abs[m], 10^IntegerExponent[m, 10]]];

(* An exact rational number r, not zero, rounded to d significant digits, to nearest and to the even digit in a
   tie: {m, e} with the result m 10^e. *)
roundedPair[r_, d_Integer] := Module[{a = Abs[r], e},
  e = IntegerLength[Numerator[a]] - IntegerLength[Denominator[a]];   (* 10^(e-1) < a < 10^(e+1) *)
  If[a < 10^e, e--];                                                 (* now 10^e <= a < 10^(e+1) *)
  {Sign[r] Round[a 10^(d - 1 - e)], e - d + 1}];

(* An exact rational number r whose decimal expansion ends: {m, e} with r = m 10^e exactly.  None if it does not end. *)
finitePair[r_] := Module[{q = Denominator[r], twos, fives},
  twos = IntegerExponent[q, 2];
  fives = IntegerExponent[q, 5];
  If[q == 2^twos 5^fives, {Numerator[r] 10^Max[twos, fives]/q, -Max[twos, fives]}, None]];

noteRounded[] := ($rounded++; If[$roundedWhere === None, $roundedWhere = $where]);

(* one real number as the text that is written *)
realText[x_Integer] := If[x < 0, "-", ""] <> IntegerString[Abs[x]];
realText[x_Rational] := Module[{pair = finitePair[x]},
  If[pair =!= None && ($digits === None || significant[pair[[1]]] <= $digits),
    decimalText @@ pair,
    If[$digits === None, fail[SconeWrite::digits, $where, show[x]]];
    noteRounded[];
    decimalText @@ roundedPair[x, $digits]]];
realText[x_Real] := Which[x == 0, "0", MachineNumberQ[x], machineText[x], True, precisionText[x]];
realText[x_] := Module[{r},   (* an exact number that is no fraction: Sqrt[2], Pi *)
  If[! (NumericQ[x] && TrueQ[Im[x] == 0]), fail[SconeWrite::number, $where, show[x]]];
  If[$digits === None, fail[SconeWrite::digits, $where, show[x]]];
  r = SetPrecision[N[x, $digits + 10], Infinity];
  If[r == 0, "0", noteRounded[]; decimalText @@ roundedPair[r, $digits]]];

(* A machine number: the shortest of the decimal numbers of 15, 16 and 17 digits that gives the same machine number
   back.  17 digits always do. *)
machineText[x_] := Module[{r = SetPrecision[x, Infinity], d = 15, pair},
  If[! $machineOK, fail[SconeWrite::nomachine, $where, show[x]]];
  $machine++;
  If[$machineWhere === None, $machineWhere = $where];
  pair = roundedPair[r, d];
  While[d < 17 && SetPrecision[N[pair[[1]] 10^pair[[2]]], Infinity] != r, d++; pair = roundedPair[r, d]];
  decimalText @@ pair];

(* A number with a precision.  Its value is a whole number times a power of two, so its decimal expansion ends; it
   is written in full if it has no more digits than the precision of the number and three more, or than its
   mantissa holds, and rounded to that many digits otherwise. *)
precisionText[x_] := Module[{r = SetPrecision[x, Infinity], pair, bits, d},
  pair = finitePair[r];
  bits = BitLength[Abs[Numerator[r]]] - IntegerExponent[Numerator[r], 2];
  d = Max[Ceiling[Precision[x]] + 3, Ceiling[bits 30103/100000] + 1];
  If[significant[pair[[1]]] <= d, decimalText @@ pair, decimalText @@ roundedPair[r, d]]];

(* a number where a real one is expected; a complex number as its two texts, real part and imaginary part *)
realOnly[x_] := Which[
  ! NumericQ[x], fail[SconeWrite::number, $where, show[x]],
  ! TrueQ[Im[x] == 0], fail[SconeWrite::real, $where, show[x]],
  True, realText[Re[x]]];
complexTexts[z_] := If[NumericQ[z], {realText[Re[z]], realText[Im[z]]}, fail[SconeWrite::number, $where, show[z]]];

(* ---- affine functions, rows, records --------------------------------------------------------------------- *)

(* An affine function of the unknowns as {constant, {p1, ..., pn}}.  The expression is expanded and read term by
   term: a term without unknowns belongs to the constant; a term that is one unknown, or one unknown times factors
   without unknowns, belongs to that unknown; anything else is not affine.  No number is converted on the way: a
   coefficient is the number that stands in the expression. *)
unknownTerm[x_] := KeyExistsQ[$index, x];
affine[SconeAffine[c_, p_List], n_] := If[Length[p] == n, {c, p}, fail[SconeWrite::row, $where, n]];
affine[_SconeAffine, n_] := fail[SconeWrite::row, $where, n];
affine[expr_List, n_] := fail[SconeWrite::affine, $where, show[expr]];
affine[expr_, n_] := Module[{terms = Expand[expr], c = 0, p = ConstantArray[0, n], factors, which, fine = True},
  terms = If[Head[terms] === Plus, List @@ terms, {terms}];
  Do[
    Which[
      FreeQ[t, _?unknownTerm], c += t,
      unknownTerm[t], p[[$index[t]]] += 1,
      Head[t] === Times,
        factors = List @@ t;
        which = Select[factors, unknownTerm];
        If[Length[which] == 1 && FreeQ[DeleteCases[factors, _?unknownTerm], _?unknownTerm],
          p[[$index[First[which]]]] += Times @@ DeleteCases[factors, _?unknownTerm],
          fine = False],
      True, fine = False],
    {t, terms}];
  If[! fine, fail[SconeWrite::affine, $where, show[expr]]];
  {c, p}];

realRow[c_, p_] := StringRiffle[realOnly /@ Prepend[p, c], " "];                  (* c0 p1 ... pn *)
complexRow[c_, p_] := StringRiffle[Flatten[complexTexts /@ Prepend[p, c]], " "];  (* Re c0 Im c0 Re p1 Im p1 ... *)

(* the unknowns that a row mentions *)
mark[p_] := Do[If[! TrueQ[p[[k]] == 0], $used[[k]] = True], {k, Length[p]}];

(* the lines of one element of the list of constraints *)
record[SconeComment[text_String], n_] := StringReplace["# " <> #, RegularExpression["\\s+$"] -> ""] & /@ StringSplit[text, "\n", All];
record[SconeUnitarity[t_], n_] := Module[{c, p},
  {c, p} = affine[t, n];
  If[! TrueQ[c == 0], fail[SconeWrite::constant, $where, show[c]]];
  mark[p]; $count++;
  {"U " <> StringRiffle[Flatten[complexTexts /@ p], " "]}];
record[SconeDisc[r_, s_], n_] := Module[{c, p},
  If[! (NumericQ[r] && TrueQ[Im[r] == 0] && TrueQ[r > 0]), fail[SconeWrite::radius, $where, show[r]]];
  {c, p} = affine[s, n];
  mark[p]; $count++;
  {"D " <> realOnly[r] <> " " <> complexRow[c, p]}];
record[SconeLinear[e_], n_] := Module[{c, p}, {c, p} = affine[e, n]; mark[p]; $count++; {"L " <> realRow[c, p]}];
record[SconeEquality[e_], n_] := Module[{c, p}, {c, p} = affine[e, n]; mark[p]; $count++; {"E " <> realRow[c, p]}];
record[SconeCone[t_, z_], n_] := Module[{c, p, c2, p2},
  {c, p} = affine[t, n];
  {c2, p2} = affine[z, n];
  mark[p]; mark[p2]; $count++;
  {"Q " <> realRow[c, p] <> " " <> complexRow[c2, p2]}];
record[SconeSymmetric[m_], n_] := matrix["P", m, n];
record[SconeHermitian[m_], n_] := matrix["H", m, n];
record[SconeCoupled[m_], n_] := matrix["C", m, n];
record[other_, n_] := fail[SconeWrite::record, $position, show[other]];

(* the lines of a P, H or C record: the entries of the lower triangle in the order (1,1), (2,1), (2,2), (3,1), ... *)
matrix[letter_, m_, n_] := Module[{d, full, c, p, c2, p2, out},
  If[! ListQ[m] || m === {} || ! AllTrue[m, ListQ], fail[SconeWrite::matrix, $where]];
  d = Length[m];
  full = AllTrue[m, Length[#] == d &];
  If[! full && ! (And @@ Table[Length[m[[i]]] == i, {i, d}]), fail[SconeWrite::matrix, $where]];
  If[d > 64, fail[SconeWrite::size, $where, d]];
  out = {letter <> " " <> IntegerString[d]};
  Do[
    {c, p} = affine[m[[i, j]], n];
    If[full && i != j,
      {c2, p2} = affine[m[[j, i]], n];
      If[letter === "H", c2 = Conjugate[c2]; p2 = Conjugate[p2]];
      If[! (TrueQ[c == c2] && And @@ MapThread[TrueQ[#1 == #2] &, {p, p2}]),
        If[letter === "H", fail[SconeWrite::hermitian, $where, i, j], fail[SconeWrite::symmetric, $where, i, j]]]];
    If[letter === "H" && i == j && ! (TrueQ[Im[c] == 0] && And @@ (TrueQ[Im[#] == 0] & /@ p)), fail[SconeWrite::diagonal, $where, i]];
    mark[p];
    AppendTo[out, If[letter === "P", realRow[c, p], complexRow[c, p]]],
    {i, d}, {j, i}];
  $count++;
  out];

(* ---- the unknowns, the options, the file ------------------------------------------------------------------ *)

unknownQ[v_] := ! NumericQ[v] && (MatchQ[v, _Symbol] || MatchQ[v, _Symbol[___]]);
checkUnknowns[u_] := (
  If[Length[u] < 1 || ! AllTrue[u, unknownQ], fail[SconeWrite::unknowns, show[u]]];
  Do[If[u[[i]] === u[[j]], fail[SconeWrite::twice, show[u[[i]]], j, i]], {i, Length[u]}, {j, i - 1}]);

checkOptions[opts_List] := (
  Scan[If[! MemberQ[{"Digits", "MachineNumbers"}, First[#]], fail[SconeWrite::optx, show[First[#]]]] &, opts];
  If[! ($digits === None || (IntegerQ[$digits] && $digits >= 1)), fail[SconeWrite::option, show[$digits]]]);

(* The names of the unknowns in comments of about a hundred characters; nothing if they are called y1, ..., yn. *)
nameComment[u_] := Module[{n = Length[u], names, line = "# The unknowns, in the order of the columns:", out = {}, word},
  names = ToString[#, InputForm] & /@ u;
  If[names === Table["y" <> IntegerString[k], {k, n}],
    {},
    Do[
      word = " y" <> IntegerString[k] <> " = " <> names[[k]] <> If[k < n, ",", ""];
      If[StringLength[line] + StringLength[word] > 100 && line =!= "#", AppendTo[out, line]; line = "#"];
      line = line <> word,
      {k, n}];
    Append[out, line]]];

writeLines[file_, lines_] := Module[{stream = OpenWrite[file, BinaryFormat -> True]},
  If[Head[stream] =!= OutputStream, fail[SconeWrite::file, file]];
  Scan[BinaryWrite[stream, ToCharacterCode[# <> "\n", "UTF8"]] &, lines];
  Close[stream];
  file];

(* what is said once at the end: the machine numbers, the rounded numbers *)
say[] := (
  If[$machine > 0, Message[SconeWrite::machine, $machine, $machineWhere]];
  If[$rounded > 0, Message[SconeWrite::rounded, $rounded, $digits, $roundedWhere]]);

Options[SconeWrite] = {"Digits" -> None, "MachineNumbers" -> True};
option[opts_List, name_String] := name /. Flatten[opts] /. Options[SconeWrite];   (* the value of an option of a call *)

SconeWrite[file_String, unknowns_List, objective_, constraints_List, opts : OptionsPattern[]] :=
  Catch[
    Block[{$digits = option[{opts}, "Digits"], $machineOK = TrueQ[option[{opts}, "MachineNumbers"]],
        $machine = 0, $machineWhere = None, $rounded = 0, $roundedWhere = None, $where = "the objective", $index = AssociationThread[unknowns, Range[Length[unknowns]]],
        $used = ConstantArray[False, Length[unknowns]], $count = 0, $position = 0},
      Module[{n = Length[unknowns], head, c, p, body},
        checkOptions[Flatten[{opts}]];
        checkUnknowns[unknowns];
        {c, p} = affine[objective, n];
        head = {"scone-cone-problem 3", "n " <> IntegerString[n], "objective " <> StringRiffle[Prepend[realOnly /@ p, realOnly[c]], " "]};   (* the constant first *)
        body = Table[
          $position = i;
          $where = "constraint " <> IntegerString[i] <> " (" <> ToString[Head[constraints[[i]]]] <> ")";
          record[constraints[[i]], n],
          {i, Length[constraints]}];
        If[$count == 0, fail[SconeWrite::none]];
        Do[If[! $used[[k]], fail[SconeWrite::unused, show[unknowns[[k]]], k]], {k, n}];
        writeLines[file, Flatten[{head, nameComment[unknowns], body}]];
        say[];
        file]],
    sconeTag];
SconeWrite[___] := (Message[SconeWrite::args]; $Failed);

labelQ[s_] := StringQ[s] && s =!= "" && s === StringTrim[s] && s =!= "." && s =!= ".." && ! StringStartsQ[s, "#"] && StringFreeQ[s, {"/", ":", "\n", "\r"}];

SconeObjectives[file_String, unknowns_List, objectives_List, opts : OptionsPattern[SconeWrite]] :=
  Catch[
    Block[{$digits = option[{opts}, "Digits"], $machineOK = TrueQ[option[{opts}, "MachineNumbers"]],
        $machine = 0, $machineWhere = None, $rounded = 0, $roundedWhere = None, $where = "", $index = AssociationThread[unknowns, Range[Length[unknowns]]]},
      Module[{n = Length[unknowns], taken = {}, lines, label, expr, name, c, p},
        checkOptions[Flatten[{opts}]];
        checkUnknowns[unknowns];
        lines = Table[
          {label, expr} = If[MatchQ[objectives[[i]], _Rule], List @@ objectives[[i]], {None, objectives[[i]]}];
          If[label =!= None && ! labelQ[label], fail[SconeWrite::label, show[label]]];
          name = If[label === None, "obj" <> IntegerString[i - 1], label];
          If[MemberQ[taken, ToLowerCase[name]], fail[SconeWrite::labeltwice, name]];
          AppendTo[taken, ToLowerCase[name]];
          $where = "objective " <> IntegerString[i];
          {c, p} = affine[expr, n];
          If[label === None, "", label <> ": "] <> StringRiffle[Prepend[realOnly /@ p, realOnly[c]], " "],   (* as line 3: the constant first *)
          {i, Length[objectives]}];
        writeLines[file, Prepend[lines, "scone-objectives 3"]];
        say[];
        file]],
    sconeTag];

SconeNumber[x_, opts : OptionsPattern[SconeWrite]] :=
  Catch[
    Block[{$digits = option[{opts}, "Digits"], $machineOK = TrueQ[option[{opts}, "MachineNumbers"]],
        $machine = 0, $machineWhere = None, $rounded = 0, $roundedWhere = None, $where = "SconeNumber"},
      checkOptions[Flatten[{opts}]];
      realOnly[x]],
    sconeTag];

End[];
EndPackage[];
