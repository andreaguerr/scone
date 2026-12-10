(* Write each_record.cone into this folder: one problem with a record of each of the eight kinds.

     math -script each_record.wl

   Ten unknowns.  The first four records are those of examples/01_toy without its row y3 >= 0, and their
   answer is that of the example, y4 = 13/5.  Each of the other four records bounds one more unknown:
   y5 <= 1/2, y7 <= 1, y8 <= 1 and y10 <= 1/2.  The objective is their sum, and its maximum is
   13/5 + 1/2 + 1 + 1 + 1/2 = 28/5 exactly.

   After an error of use SconeWrite prints a message, returns $Failed and writes nothing, and the script goes on:
   the last line ends the kernel with exit status 1 unless SconeWrite returned the name of the file. *)
Get["../../tools/SconeWrite.wl"];
result = SconeWrite["each_record.cone", {y1, y2, y3, y4, y5, y6, y7, y8, y9, y10}, y4 + y5 + y7 + y8 + y10, {
  SconeComment["U, unitarity: |1 + i T| <= 1 with T = y1 + i y2."],
  SconeUnitarity[y1 + I y2],
  SconeComment["L, a linear inequality: 0.4 - y2 >= 0."],
  SconeLinear[2/5 - y2],
  SconeComment["D, a disc: |y3 + i y1| <= 1."],
  SconeDisc[1, y3 + I y1],
  SconeComment["E, a linear equality: 2 y1 + y2 + y3 - y4 = 0."],
  SconeEquality[2 y1 + y2 + y3 - y4],
  SconeComment["Q, a second-order cone: 1 - y5 >= |y5 + i y6|.  It allows y5 <= 1/2."],
  SconeCone[1 - y5, y5 + I y6],
  SconeComment["P, a real symmetric matrix that is positive semidefinite: [[1, y7], [y7, 1]].  It allows |y7| <= 1."],
  SconeSymmetric[{{1, y7}, {y7, 1}}],
  SconeComment["H, a Hermitian matrix that is positive semidefinite: [[1, conj w], [w, 1]] with w = y8 + i y9.\nThe lower triangle is given: the entries (1,1), (2,1), (2,2).  It allows |w| <= 1."],
  SconeHermitian[{{1}, {y8 + I y9, 1}}],
  SconeComment["C, coupled channels: S = [[1/2, y10], [y10, 1/2]] has its singular values at most 1.  It allows |y10| <= 1/2."],
  SconeCoupled[{{1/2, y10}, {y10, 1/2}}]}];
If[result =!= "each_record.cone", Exit[1]]
