
-----------------------------------------------------------------------
-- package body Givens_QR, QR decomposition using Givens rotations
-- Copyright (C) 2008-2009 Jonathan S. Parker. 
--
-- This program is free software: you can redistribute it and/or modify
-- it under the terms of the GNU General Public License as published by
-- the Free Software Foundation, either version 3 of the License, or
-- (at your option) any later version.
-- This program is distributed in the hope that it will be useful,
-- but WITHOUT ANY WARRANTY; without even the implied warranty of
-- MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
-- GNU General Public License for more details.
-- You should have received a copy of the GNU General Public License
-- along with this program.  If not, see  http://www.gnu.org/licenses/ 
--
-- As a special exception, if other files instantiate generics from
-- this unit, or you link this unit with other files to produce an
-- executable, this  unit  does not  by itself cause  the resulting
-- executable to be covered by the GNU General Public License. This
-- exception does not however invalidate any other reasons why the
-- executable file  might be covered by the  GNU Public License.
-----------------------------------------------------------------------

with Ada.Numerics;
with Ada.Numerics.Generic_Elementary_Functions;

package body Givens_QR is

 package math is new Ada.Numerics.Generic_Elementary_Functions (Real);
 use math;

 -------------------------------
 -- Inverse_Rotate_Col_Vector --
 -------------------------------

 -- for getting Q*B 

 procedure Inverse_Rotate_Col_Vector  
   (B              : in out Column_Vector;
    lower_right_id : in     R_Index;  -- low diagonal element (cos) of rot. matrix
    upper_left_id  : in     R_Index;  -- top diagonal element (cos) of rot. matrix
    Rot            : in     Rotation;
    P_bigger_than_L : in Boolean) 
 is
    B_pvt, B_Low : Real;
    c : real renames Rot.Cosine;
    s : real renames Rot.Sine;
 begin

    -- all you do is flip the sign of Sine.  s in part 1, 
    -- and in part 2, 1 + (s-1) becomes -1 - (s-1), where the s-1 is given as s.

    if P_bigger_than_L then
       if abs s > Zero then -- optimization uses fact that c is always positive.
          B_pvt := B(upper_left_id);
          B_Low := B(lower_right_id);
          B(upper_left_id)  := B_pvt - s*(-c*B_pvt +   B_Low);
          B(lower_right_id) := B_Low - s*(  -B_pvt - c*B_Low);
       end if;
    else
       B_pvt := B(upper_left_id);
       B_Low := B(lower_right_id);
       B(upper_left_id)  :=-B_Low + c*(   B_Pvt - s*B_Low);
       B(lower_right_id) := B_Pvt + c*(+s*B_Pvt +   B_Low);
    end if;

 end Inverse_Rotate_Col_Vector;

 pragma Inline (Inverse_Rotate_Col_Vector);

 -----------------------
 -- Rotate_Col_Vector --
 -----------------------

 -- for getting Q'*B . Uses actual rotation stored in Q, which is the one
 -- used to create R .. (so Q really contains Q_transpose.)

 procedure Rotate_Col_Vector  
   (B              : in out Column_Vector;
    lower_right_id : in     R_Index;  -- low diagonal element (cos) of rot. matrix
    upper_left_id  : in     R_Index;  -- top diagonal element (cos) of rot. matrix
    Rot            : in     Rotation;
    P_bigger_than_L : in Boolean) 
 is
    B_pvt, B_Low : Real;
    c : real renames Rot.Cosine;
    s : real renames Rot.Sine;
 begin
    if P_bigger_than_L then
       if abs s > Zero then -- rot not identity: use fact c is always positive.
          B_pvt := B(upper_left_id);
          B_Low := B(lower_right_id);
          B(upper_left_id)  := B_pvt + s*( c*B_pvt +   B_Low);
          B(lower_right_id) := B_Low + s*(  -B_pvt + c*B_Low);
       end if;
    else
       B_pvt := B(upper_left_id);
       B_Low := B(lower_right_id);
       B(upper_left_id)  := B_Low + c*(   B_Pvt + s*B_Low);
       B(lower_right_id) :=-B_Pvt + c*(-s*B_Pvt +   B_Low);
    end if;

 end Rotate_Col_Vector;

 pragma Inline (Rotate_Col_Vector);

 ------------------
 -- QR_Decompose --
 ------------------

 procedure QR_Decompose 
   (A                  : in out A_Matrix;
    Q                  :    out Q_Matrix;
    Col_Scalings       :    out Row_Vector;
    Col_Permutation    :    out Permutation;
    Final_Row          : in     R_Index := R_Index'Last;
    Final_Col          : in     C_Index := C_Index'Last;
    Starting_Row       : in     R_Index := R_Index'First;
    Starting_Col       : in     C_Index := C_Index'First) is

    No_of_Rows : constant Real 
                := Real (Final_Row) - Real (Starting_Row) + One;
    No_of_Cols : constant Real 
                := Real (Final_Col) - Real (Starting_Col) + One;

    Pivot_Row : R_Index := Starting_Row; -- essential init.

    Norm_Squ_of_Col_of_A : Row_Vector;

    -----------------------------
    -- Find_Max_Element_Of_Row --
    -----------------------------

    -- Reads   Norm_Squ_of_Col_of_A  as global mem.

    procedure Find_Max_Element_Of_Row
      (Starting_Col       : in  C_Index;
       Max_Element        : out C_Index;
       Val_of_Max_Element : out Real) is
       Pivot_Val : Real;
    begin
       Val_of_Max_Element := Norm_Squ_of_Col_of_A (Starting_Col);
       Max_Element        := Starting_Col;
       if Final_Col > Starting_Col THEN
       for k in Starting_Col+1 .. Final_Col loop
          Pivot_Val     := Norm_Squ_of_Col_of_A(k);
          if Pivot_Val > Val_of_Max_Element THEN
             Val_of_Max_Element     := Pivot_Val;
             Max_Element      := k;
          end if;
       end loop;
       end if;
    end Find_Max_Element_Of_Row;

    ------------------------------------------------
    -- Rotate_Rows_to_Zero_Out_Element_Lo_of_pCol --
    ------------------------------------------------

    -- cos = P/r,   sin = L/r,   r = sqrt(P*P + L*L)
    --
    -- (P is for Pivot, L is for Low.
    --
    -- clockwise rotation: notice all rotations are centered on the diagonal
    --
    --   1  0  0  0  0       0       0
    --   0  c  s  0  0       P       r
    --   0 -s  c  0  0   x   L   =   0
    --   0  0  0  1  0       0       0
    --   0  0  0  0  1       0       0
    --
    --
    -- if |L| >= |P| then   tn = P/L  <= 1
    -- if |P| >  |L| then   tn = L/P  <  1
    --
    --
    --  let t = smaller / larger
    --
    --  let u = 1/sqrt(1+t*t) and w = sqrt(t*t/(1+t*t)) with
    --
    --  use (1 - 1/sqrt(1+t*t)) * (1 + 1/sqrt(1+t*t)) = t*t / (1 + t*t)
    --
    --  1/sqrt(1+t*t) - 1 = - t*t/(sqrt(1+t*t) + 1+t*t) 
    --                    = -(t/(sqrt(1+t*t))*(t/(1 + Sqrt(1+t*t)))
    --                    = - Abs (w) * Abs (t)/(1+ sqrt(1+t*t))
    --                    =   u_lo
    --
    --  u_hi = 1   =>   u_lo + u_hi  =  1/sqrt(1+t*t) = u = Abs (cs) if a<b
    --
    --
    --  hypot = |L| * sqrt(1+t*t) = |L| * (1  + t*t/(1+sqrt(1+t*t)) = hi + lo if t<1
    --
    --

    procedure Rotate_Rows_to_Zero_Out_Element_Lo_of_pCol
      (pCol   : in C_Index; 
       Hi_Row : in R_Index;
       Lo_Row : in R_Index)
    is
       Pivot_Col : C_Index renames pCol;
       Pivot_Row : R_Index renames Hi_Row;
       Low_Row   : R_Index renames Lo_Row;

       tn, sq : real;
       sn, cn : Real;
       A_pvt, A_low : real;
       cn_minus_1_over_sn, sn_minus_1_over_cn : real;
       P : Real := A(Pivot_Row, Pivot_Col); -- P is for Pivot
       L : Real := A(Low_Row, Pivot_Col);
       Abs_P : constant Real := Abs (P);
       Abs_L : constant Real := Abs (L);
       P_bigger_than_L : Boolean := True;

    begin

      -- use Identity if no rotation is performed:

      Q.Rot(Low_Row, Pivot_Col).Cosine := Zero;
      Q.Rot(Low_Row, Pivot_Col).Sine   := Zero;
      Q.P_bigger_than_L(Low_Row, Pivot_Col)  := True;

      if (not L'Valid) or (not P'Valid) then
        return; -- having updated Q w. identity
      end if;

      if Abs_P > Abs_L then   -- |s| < |c|

        if Abs_P > Zero then

	   P_bigger_than_L := True;

           -- Make  P>0 always, so if P<0 then flip signs of both P and L
	   -- to ensure zero'd out element.
	   if P < Zero then  
              L := -L; P := Abs_P;
	   end if;
           tn                 := L / P;                --  P>0 so t has sign of L
           sq                 := Sqrt (One + tn*tn);
	   sn                 := tn / sq;              --  sn has sign of L
           cn_minus_1_over_sn :=-tn / (One + sq); 
           -- factored out the sn from cn_minus_1

           for Col in Pivot_Col .. Final_Col  loop 
              A_pvt := A(Pivot_Row, Col);
              A_low := A(Low_Row, Col);
              A(Pivot_Row, Col) := A_pvt + sn * (cn_minus_1_over_sn*A_pvt +  A_low);
              A(Low_Row, Col)   := A_low + sn * (-A_pvt + cn_minus_1_over_sn*A_low);
           end loop;

           Q.Rot(Low_Row, Pivot_Col).Cosine       := cn_minus_1_over_sn;
           Q.Rot(Low_Row, Pivot_Col).Sine         := sn;
           Q.P_bigger_than_L(Low_Row, Pivot_Col)  := P_bigger_than_L;

        end if;

      else  -- Abs_P <= Abs_L, so     abs t := abs (P / L) <= 1

        if Abs_L > Zero then

	   P_bigger_than_L := False;

           -- Make L>0 always, so if L<0 then flip signs of both P and L
	   -- to ensure zero'd out element.
	   if L < Zero then  
              L := Abs_L; P := -P;
	   end if;
 
           tn                 := P / L;               -- L>0 now so, t has sign of P.
           sq                 := Sqrt (One + tn*tn);
           cn                 := tn / sq;             -- has sign of P
           sn_minus_1_over_cn :=-tn / (One + sq);

           -- factored out the cn from sn_minus_1

           for Col in Pivot_Col .. Final_Col  loop 
              A_pvt := A(Pivot_Row, Col);
              A_low := A(Low_Row, Col);
              A(Pivot_Row, Col) := A_low + cn * (A_pvt +  sn_minus_1_over_cn*A_low);
              A(Low_Row, Col)   :=-A_pvt + cn * (-sn_minus_1_over_cn*A_pvt + A_low);
           end loop;

           Q.Rot(Low_Row, Pivot_Col).Cosine       := cn;
           Q.Rot(Low_Row, Pivot_Col).Sine         := sn_minus_1_over_cn;
           Q.P_bigger_than_L(Low_Row, Pivot_Col)  := P_bigger_than_L;

         end if; -- Abs_L > Zero

      end if;

    end Rotate_Rows_to_Zero_Out_Element_Lo_of_pCol;

 begin

  -- Important Inits.

  Col_Scalings   := (others => One);

  Q.Rot             := (others =>  (others => Identity));
  Q.P_bigger_than_L := (others =>  (others => True));
  Q.Final_Row       := Final_Row;
  Q.Final_Col       := Final_Col;
  Q.Starting_Row    := Starting_Row;
  Q.Starting_Col    := Starting_Col;

  for j in C_Index loop
     Col_Permutation(j) := j;
  end loop;

  if No_Of_Cols > No_of_Rows then   raise Ada.Numerics.Argument_Error;  end if;
  if No_Of_Cols < 2.0        then   raise Ada.Numerics.Argument_Error;  end if;

  -- Step 1.  Column Scaling.  Scaling improves reliability by reducing
  -- liklihood of overflows when 2-norms are calculated.  Scaling is
  -- generally a good idea because it reduces condition number in a 
  -- certain class of matrices.
  -- We try to catch some of the badness in A, but not everything.

  if Scaling_Desired then

  Scale_Columns: 
  declare
    Scale_Factor, Norm, Abs_A : Real;
  begin
    for Col in Starting_Col .. Final_Col loop

      Norm := Zero;
      Get_Infinity_Norm:
      for Row in Starting_Row .. Final_Row loop 
         Abs_A := Abs A(Row, Col);
         if Abs_A > Norm then   Norm := Abs_A;   end if;
      end loop Get_Infinity_Norm;

      if not Norm'Valid then 
         raise Ada.Numerics.Argument_Error;
      end if;

      Get_Power_of_Two_Scalings:
      declare 
         Norm_Exp : constant Integer := Real'Exponent (Norm);
      begin
      if Norm_Exp < Real'Machine_Emin+2 then
         Scale_Factor := Zero;
      else
         Scale_Factor := 2.0**(-Norm_Exp);
       --Scale_Factor := 2.0**(-Norm_Exp + (Integer(Col) mod 3) - 3/2);--force more pivot
      end if;
      end Get_Power_of_Two_Scalings;

      Col_Scalings (Col) := Scale_Factor;

    end loop;

    for Row in Starting_Row .. Final_Row loop 
    for Col in Starting_Col .. Final_Col loop 
       A(Row, Col) := Col_Scalings(Col) * A(Row, Col);
    end loop;
    end loop;

  end Scale_Columns;
  end if;

  --  Start the QR decomposition

  Pivot_Row := Starting_Row; -- essential init.

  for Pivot_Col in Starting_Col .. Final_Col loop

     if Pivoting_Desired then

     Do_Column_Pivoting: -- Find sub Column with max norm, swap Columns if necessary. 
     declare
       Pivot_Val, tmp               : Real;
       tmp_index, Desired_Pivot_Col : C_Index;
     begin

       if (Pivot_Col = Starting_Col) or
            ((Integer(Pivot_Col) - Integer(Starting_Col)) mod 6 = 0) then

         --  Get the right answer accurately every 6 steps:

         Norm_Squ_of_Col_of_A := (others => Zero);
         for Row in Pivot_Row .. Final_Row loop 
         for Col in Pivot_Col .. Final_Col loop
            Norm_Squ_of_Col_of_A (Col) := Norm_Squ_of_Col_of_A (Col) +
	      A(Row, Col) * A(Row, Col);
         end loop;
         end loop;
         --  These loops faster using Ada array convention rather than fortran:

       else
       --  An optimization: length of Col is invariant under rotations, so just
       --  subtract away the unwanted element in Col from the old sum for Norm_Squ:

         for Col in Pivot_Col .. Final_Col loop 
            Norm_Squ_of_Col_of_A (Col) := Norm_Squ_of_Col_of_A (Col) -
	                          A(Pivot_Row-1, Col) * A(Pivot_Row-1, Col);
         end loop;
        
       end if;

       Find_Max_Element_Of_Row
         (Starting_Col       => Pivot_Col, 
          Max_Element        => Desired_Pivot_Col,
          Val_of_Max_Element => Pivot_Val);

       if Desired_Pivot_Col > Pivot_Col then
          for i in Starting_Row .. Final_Row loop
             tmp                     :=  A(i, Desired_Pivot_Col);
             A(i, Desired_Pivot_Col) :=  A(i, Pivot_Col);
             A(i, Pivot_Col)         :=  tmp;
          end loop;

          tmp                         := Norm_Squ_of_Col_of_A (Desired_Pivot_Col);
          Norm_Squ_of_Col_of_A (Desired_Pivot_Col) 
	                              := Norm_Squ_of_Col_of_A (Pivot_Col);
          Norm_Squ_of_Col_of_A (Pivot_Col) := tmp;

          tmp_index                          := Col_Permutation(Desired_Pivot_Col);
          Col_Permutation(Desired_Pivot_Col) := Col_Permutation(Pivot_Col);
          Col_Permutation(Pivot_Col)         := tmp_index;
       end if;

     end Do_Column_Pivoting;
     end if; -- pivoting_desired


     if Pivot_Row < Final_Row then

     for Low_Row in Pivot_Row+1 .. Final_Row loop

        Rotate_Rows_to_Zero_Out_Element_Lo_of_pCol
          (pCol   => Pivot_Col, -- Element to zero out is A(Lo_Row, pCol)
           Hi_Row => Pivot_Row, -- High to the eye; its id is lower than Lo_Row's.
           Lo_Row => Low_Row); 

        A(Low_Row, Pivot_Col)  := Zero;

     end loop;  --  over Low_Row

     end if; -- Pivot_Row < Final_Row


     if Pivot_Row < Final_Row then  Pivot_Row := Pivot_Row + 1; end if; 
     --  We are always finished if Pivot_Row = Final_Row because have M rows >= N cols

   end loop; -- over Pivot_Col

   -- To unscale the R matrix (A) you scale the Cols of A=R w/ Inv_Col_Scalings(Col).
   -- Bad idea because the scaled R=A has diag elements in monotonic decreasing order.

 end QR_Decompose;

 --------------------
 -- Q_x_Col_Vector --
 --------------------

 -- Get Product = Q*B
 --
 -- Apply the inverses of all the 2x2 rotation matrices in the order opposite to the
 -- order in which they were created: Start w/ most recent and wrk backwards in time.

 function Q_x_Col_Vector
   (Q : in Q_Matrix;
    B : in Column_Vector)
    return Column_Vector
 is
    Product : Column_Vector;

    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;

    Pivot_Row : R_Index := Starting_Row;
    P_is_the_Bigger : Boolean;
 begin

    -- The loop bounds reflect the design of Q. Q is stored in
    -- matrix A, which was defined to be M x N via Starting_Row,
    -- Starting_Col, etc.

    Product := B;
    Pivot_Row := R_Index (Integer(Final_Col)
                           + Integer (Starting_Row) - Integer(Starting_Col));

    for Pivot_Col in reverse Starting_Col .. Final_Col loop 
       if Pivot_Row < Final_Row then
          for Low_Row in reverse Pivot_Row+1 .. Final_Row loop
	     P_is_the_bigger := Q.P_bigger_than_L (Low_Row, Pivot_Col); 
             Inverse_Rotate_Col_Vector
              (Product, Low_Row, Pivot_Row, Q.Rot(Low_Row, Pivot_Col), P_is_the_bigger);
          end loop;
       end if;
       if Pivot_Row > Starting_Row then   Pivot_Row := Pivot_Row - 1;   end if;
    end loop;

    return Product;

 end Q_x_Col_Vector;

 ------------------------------
 -- Q_transpose_x_Col_Vector --
 ------------------------------

 -- Get Product = Q'*B
 --
 -- Apply the the 2x2 rotation matrices in the order in which they were created.
 -- Start w/ oldest and wrk forwards in time.

 function Q_transpose_x_Col_Vector
   (Q : in Q_Matrix;
    B : in Column_Vector)
    return Column_Vector
 is
    Product : Column_Vector;

    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;

    Pivot_Row : R_Index := Starting_Row;
    P_is_the_bigger : Boolean;

 begin

    -- The loop bounds reflect the design of Q. Q is stored in
    -- matrix A, which was defined to be M x N via Starting_Row,
    -- Starting_Col, etc.

    Product := B;
    Pivot_Row := Starting_Row;

    for Pivot_Col in Starting_Col .. Final_Col loop 
       if Pivot_Row < Final_Row then
          for Low_Row in Pivot_Row+1 .. Final_Row loop
	     P_is_the_bigger := Q.P_bigger_than_L (Low_Row, Pivot_Col); 
             Rotate_Col_Vector (Product, Low_Row, Pivot_Row,
                       Q.Rot(Low_Row, Pivot_Col), P_is_the_bigger);
          end loop;
          Pivot_Row := Pivot_Row + 1;
       end if;
    end loop;

    return Product;

 end Q_transpose_x_Col_Vector;

 --------------
 -- QR_Solve --
 --------------

 -- A*X = B.  
 -- A*S*P = Q*R where S is diagonal matrix of column scalings; P permutes cols.
 -- So X = S*P*R^(-1)*Q'*B where Q is orthogonal, so Q' = Q^(-1).

 procedure QR_Solve 
   (X                  :    out Row_Vector;
    B                  : in     Column_Vector;
    R                  : in     A_Matrix; -- We overwrote A with R, so input A here.
    Q                  : in     Q_Matrix; 
    Col_Scalings       : in     Row_Vector;
    Col_Permutation    : in     Permutation;
    Singularity_Cutoff : in     Real := Default_Singularity_Cutoff)
 is
    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;

    Max_R_Diagonal_Val : constant Real := R(Starting_Row, Starting_Col);
    R_Diagonal_Inv     : Row_Vector;

    Sum : Real;
    B1  : Column_Vector;
    B0, X0 : Row_Vector;
    Row : R_Index := Starting_Row;
 begin

    -- X = S * P * R_inverse * Q' * B  where  diagonal matrix S scaled the cols of A

    -- X is out, so init:

    for j in C_Index loop
       X(j)  := Zero;
       X0(j) := Zero;
    end loop;

    -- Get B1 = Q'*B

    B1 := Q_transpose_x_Col_Vector (Q, B);

    -- put Column B1 into a row B0 of A (ie indexed by R_Index):

    for i in Starting_Col .. Final_Col loop
       Row   := R_Index(Integer (i-Starting_Col) + Integer(Starting_Row));
       B0(i) := B1(Row);
    end loop;

    -- Now R*X0 = B0; solve for X0.

    -- No_of_Rows >= No_of_Cols.  We stop at Final_Col, so
    -- effectively we are assuming that R is square (upper triangular actually).

    Row := Starting_Row;
    for Col in Starting_Col .. Final_Col loop
       if Abs R(Row,Col) < Abs (Singularity_Cutoff * Max_R_Diagonal_Val) or
          Abs R(Row,Col) < Min_Allowed_Real then
          R_Diagonal_Inv(Col) :=  Zero;
       else
          R_Diagonal_Inv(Col) := One / R(Row,Col);
       end if;
       if Row < Final_Row then Row := Row + 1; end if;
    end loop;

    X0(Final_Col) := B0(Final_Col) * R_Diagonal_Inv(Final_Col);

    if Final_Col > Starting_Col THEN
    
       for i in reverse Starting_Col .. Final_Col-1 loop
          Row := R_Index (Integer (i-Starting_Col) + Integer(Starting_Row));
          Sum := Zero;
          for Col in i+1 .. Final_Col loop
             Sum := Sum + R(Row,Col) * X0(Col);
          end loop;
          X0(i) := (B0(i) - Sum) * R_Diagonal_Inv(i);
       end loop;
       
    end if;

    for i in C_Index loop
       X(Col_Permutation(i)) := X0(i);
    end loop;

    for i in C_Index loop
       X(i) := Col_Scalings(i) * X(i); -- Col_Scalings was initialized to 1.
    end loop;

    -- x = S * P * R_inverse * Q' * B

 end QR_Solve;

 ------------------
 -- Q_x_V_Matrix --
 ------------------

 -- Get Product = Q*V
 -- The columns of V are vectors indexed by R_index.
 -- Not Q' times Matrix V but Q*V, so
 -- apply the inverses of all the 2x2 rotation matrices in the order opposite to the
 -- order in which they were created: Start w/ most recent and wrk backwards in time.
 -- The columns of V must be same length as Columns of original matrix A, (hence Q).
 -- The number of these Cols is unimportant (set statically: V is a generic formal).
 -- Q is MxM: No_of_Rows x No_of_Rows, since Q*R = A, and R has shape of A.

 procedure Q_x_V_Matrix
   (Q : in Q_Matrix;
    V : in out V_Matrix) 
 is
    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;
    s, c         : Real;
    V_pvt, V_Low : Real;

    Pivot_Row : R_Index := Starting_Row;
 begin

    -- The loop bounds reflect the design of Q. Q is stored in
    -- matrix A, which was defined to be M x N via Starting_Row,
    -- Starting_Col, etc.

    Pivot_Row := R_Index (Integer(Final_Col)
                           + Integer (Starting_Row) - Integer(Starting_Col));

    -- The following 2 loops range over all the 2x2 rotation matrices in Q.
    -- Each 2x2 rotates 2 Row_Vectors of V.
    -- The columns of V must be same length as Columns of original matrix A, (hence Q).

    for Pivot_Col in reverse Starting_Col .. Final_Col loop 
       if Pivot_Row < Final_Row then
       for Low_Row in reverse Pivot_Row+1 .. Final_Row loop

          s := Q.Rot(Low_Row, Pivot_Col).Sine;
          c := Q.Rot(Low_Row, Pivot_Col).Cosine;

          if Q.P_bigger_than_L(Low_Row, Pivot_Col) then --abs A(piv,piv )> abs A(low,piv)

             --if abs s > Zero then -- rot isn't identity: use fact c is always positive.
             for Col in V'Range(2) loop
                V_pvt := V(Pivot_Row, Col);
                V_Low := V(Low_Row, Col);
                V(Pivot_Row, Col)  := V_pvt - s*(-c*V_pvt +   V_Low);
                V(Low_Row, Col)    := V_Low - s*(  -V_pvt - c*V_Low);
             end loop;
             --end if;

          else

             for Col in V'Range(2) loop
                V_pvt := V(Pivot_Row, Col);
                V_Low := V(Low_Row, Col);
                V(Pivot_Row, Col)  :=-V_Low + c*(   V_Pvt - s*V_Low);
                V(Low_Row, Col)    := V_Pvt + c*(+s*V_Pvt +   V_Low);
             end loop;

          end if;

       end loop; -- Low_Row  in   Final_Row  to Pivot_Row+1 
       end if;
       if Pivot_Row > Starting_Row then   Pivot_Row := Pivot_Row - 1;   end if;
    end loop;

 end Q_x_V_Matrix;

 ----------------------------
 -- Q_transpose_x_V_Matrix --
 ----------------------------

 -- Get Product = Q'*V
 --
 -- Apply the the 2x2 rotation matrices in the order in which they were created.
 -- Start w/ oldest and wrk forwards in time.  Use the same rotation used to
 -- create R (ie the actual rotation stored on Q, not its inverse.
 -- Q really contains Q_transpose.)
 --
 -- The columns of V are vectors indexed by R_index.
 -- The columns of V must be same length as Columns of original matrix A, (hence Q).
 -- The number of these Cols is unimportant (set statically: V is a generic formal).
 -- Q is MxM: No_of_Rows x No_of_Rows, (since Q*R = A, and R has shape of A).
 --
 procedure Q_transpose_x_V_Matrix
   (Q : in Q_Matrix;
    V : in out V_Matrix) 
 is
    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;
    s, c         : Real;
    V_pvt, V_Low : Real;

    Pivot_Row : R_Index := Starting_Row;
 begin

    -- The loop bounds reflect the design of Q. Q is stored in
    -- matrix A, which was defined to be M x N via Starting_Row,
    -- Starting_Col, etc.

    -- The following 2 loops range over all the 2x2 rotation matrices in Q.
    -- Each 2x2 rotates 2 Row_Vectors of V.
    -- The columns of V must be same length as Columns of original matrix A, (hence Q).

    Pivot_Row := Starting_Row;

    for Pivot_Col in Starting_Col .. Final_Col loop 
       if Pivot_Row < Final_Row then
       for Low_Row in Pivot_Row+1 .. Final_Row loop

          s := Q.Rot(Low_Row, Pivot_Col).Sine;
          c := Q.Rot(Low_Row, Pivot_Col).Cosine;

          if Q.P_bigger_than_L(Low_Row, Pivot_Col) then --abs A(piv,piv )> abs A(low,piv)

             --if abs s > Zero then -- rot not identity: use fact c is always positive.
             for Col in V'Range(2) loop
                V_pvt := V(Pivot_Row, Col);
                V_Low := V(Low_Row, Col);
                V(Pivot_Row, Col)  := V_pvt + s*(c*V_pvt +   V_Low);
                V(Low_Row, Col)    := V_Low + s*( -V_pvt + c*V_Low);
             end loop;
             --end if;

          else

             for Col in V'Range(2) loop
                V_pvt := V(Pivot_Row, Col);
                V_Low := V(Low_Row, Col);
                V(Pivot_Row, Col)  := V_Low + c*(   V_Pvt + s*V_Low);
                V(Low_Row, Col)    :=-V_Pvt + c*(-s*V_Pvt +   V_Low);
             end loop;

          end if;

       end loop;
       Pivot_Row := Pivot_Row + 1;
       end if;
    end loop;

 end Q_transpose_x_V_Matrix;

 --------------------
 -- Q_x_Matrix --
 --------------------

 -- Get Product = Q*A

 procedure Q_x_Matrix
   (Q : in Q_Matrix;
    A : in out A_Matrix)
 is
    B : Column_Vector := (others => Zero);
    C : Column_Vector;

    Final_Row    : R_Index renames Q.Final_Row;
    Final_Col    : C_Index renames Q.Final_Col;
    Starting_Row : R_Index renames Q.Starting_Row;
    Starting_Col : C_Index renames Q.Starting_Col;
 begin

    for Col in Starting_Col .. Final_Col loop

      for Row in Starting_Row .. Final_Row loop
         B(Row) := A(Row, Col);
      end loop;

      C := Q_x_Col_Vector (Q, B);

      for Row in Starting_Row .. Final_Row loop
         A(Row, Col) := C(Row);
      end loop;

    end loop;

 end Q_x_Matrix;

end Givens_QR;
