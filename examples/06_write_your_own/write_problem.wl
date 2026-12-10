(* Write the smallest problem of docs/WRITING.md, problem.cone, into this folder:  math -script write_problem.wl
   One partial wave with the amplitude T = y1 + I y2: unitarity, and Im T <= 2/5.  Maximise Re T; the answer is 4/5. *)
Get["../../tools/SconeWrite.wl"];
result = SconeWrite["problem.cone",
  {y1, y2},                              (* two unknowns *)
  y1,                                    (* maximise y1 *)
  {SconeComment["One partial wave with the amplitude T = y1 + i y2: unitarity, |1 + i T| <= 1."],
   SconeUnitarity[y1 + I y2],
   SconeComment["The imaginary part of T is at most 2/5: 0.4 - y2 >= 0."],
   SconeLinear[2/5 - y2]}];
If[result =!= "problem.cone", Exit[1]]   (* SconeWrite returns the name of the file; after an error of use, $Failed *)
