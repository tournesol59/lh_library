--Package to implement the elementary matrices operations needed by kalman
--

with Ada.Text_IO; use Ada.Text_IO;
with Ada.Numerics;
with Ada.Numerics.Generic_Elementary_Functions;
with Ada.Integer_Text_IO;

package body Kalman_formatrix is

  package math is new Ada.Numerics.Generic_Elementary_Functions (Real);
  use math;
   --------------------
   --A transpose
   --------------------
   procedure A_transpose
     (A            : in out Matrix;
     A_row	   : in Integer;
     A_col	   : in Integer) is
     Item : Real;
   begin
	   -- first case square matrices:
      if (A_row = A_col) then
         for Row in 1..A_row loop
            for Col in Row..A_col loop
		Item :=A(Row, Col);
		A(Row, Col) :=A(Col, Row);
		A(Col, Row) := Item;
	    end loop;
	 end loop;
      end if;
      -- second case: more rows than colums
   if (A_row > A_col) then
         for Row in 1..A_row loop
            for Col in Row..A_row loop
		Item :=A(Row, Col);
		A(Row, Col) :=A(Col, Row);
		A(Col, Row) := Item;
	    end loop;
	 end loop;      
   end if;	
      -- third case: more columns than rows
   if (A_row < A_col) then
         for Row in 1..A_col loop
            for Col in Row..A_col loop
		Item :=A(Row, Col);
		A(Row, Col) :=A(Col, Row);
		A(Col, Row) := Item;
	    end loop;
	 end loop;      
   end if;   
   end A_transpose;
   
   ----------------------------
   -- A_transpose_times_Vec  --
   ----------------------------
   function A_transpose_times_Vec 
     (A            : in     Matrix;
      Vector       : in     Col_Vect)
    --Final_Row    : in     Index; 
    --Final_Col    : in     Index;
    --Starting_Row : in     Index; 
    --Starting_Col : in     Index)
      return Col_Vect is
      Result : Col_Vect := (others => Zero);
      Sum : Real_Extended;
   begin

      for Col in Col_Index range Starting_Col .. Final_Col loop
         Sum := +0.0;
         for Row in Row_Index range Starting_Row .. Final_Row loop
            Sum := Sum + Real_Extended (A(Row, Col)) * Real_Extended (Vector(Row));
         end loop;
	 Result (Col) := Real (Sum);
      end loop;

      return Result;

   end A_transpose_times_Vec;

   ------------------------------
   -- Multiplication 2 matrices with first is transposated
   ------------------------------
   function MultiplicationA_trans_X
	   (A      : in Matrix;
	    X      : in Matrix;
	    A_row  : in Integer;
	    A_col  : in Integer;  -- must be equal to X_row
	    X_col  : in Integer)
	    return Matrix is
	    Result : Matrix :=(others => ( others => Zero));
	    Vector, ResultVec : Col_Vect;
   begin
      for Col in 1..A_col loop	  
	 for Row in 1..A_row loop
	    Vector(Row) :=X(Row, Col);
	 end loop;
	 ResultVec :=A_transpose_times_Vec(A, Vector);
	 for Row in 1..A_row loop
	    Result(Row, Col) :=ResultVec(Row);
	 end loop;
      end loop;

      return Result;
   end MultiplicationA_trans_X;

   -----------------
   -- A_times_Vec --
   -----------------
  
   function A_times_Vec 
     (A            : in     Matrix;
      Vector       : in     Col_Vect)
    --Final_Row    : in     Index; 
    --Final_Col    : in     Index;
    --Starting_Row : in     Index; 
    --Starting_Col : in     Index)
      return Col_Vect is
      Result : Col_Vect := (others => Zero);
      Sum : Real_Extended;
   begin

      for Row in Row_Index range Starting_Row .. Final_Row loop
         Sum := +0.0;
         for Col in Col_Index range Starting_Col .. Final_Col loop
            Sum := Sum + Real_Extended (A(Row, Col)) * Real_Extended (Vector(Col));
         end loop;
	 Result (Row) := Real (Sum);
      end loop;

      return Result;

   end A_times_Vec;

   ------------------------------
   -- Multiplication 2 matrices (classical)
   ------------------------------
   function MultiplicationXA
	   (X      : in Matrix;
	    A      : in Matrix;
	    X_row  : in Integer;
	    A_row  : in Integer;  -- must be equal to X_col
	    A_col  : in Integer)
	    return Matrix is
	    Result : Matrix :=(others => (others => Zero));
	    Vector, ResultVec : Col_Vect;
   begin
      for Col in 1..A_col loop	  
	 for Row in 1..A_row loop
	    Vector(Row) :=A(Row, Col);
	 end loop;
	 ResultVec :=A_times_Vec(X, Vector);
	 for Row in 1..A_row loop
	    Result(Row, Col) :=ResultVec(Row);
	 end loop;
      end loop;

      return Result;
   end MultiplicationXA;
  

   --------------------
   -- Frobenius_Norm --
   --------------------
   function Frobenius_Norm 
     (A : in Matrix)
      return Real
    is
      Max_A_Val : Real := Zero;
      Sum, Scaling, tmp : Real := Zero;
    begin
 
      Max_A_Val := Zero;
      for Row in Starting_Row .. Final_Row  loop
      for Col in Starting_Col .. Final_Col  loop
         if Max_A_Val < Abs A(Row, Col) then Max_A_Val := Abs A(Row, Col); end if;
      end loop;
      end loop;

      Max_A_Val := Max_A_Val + Two ** (Real'Machine_Emin + 4);
      Scaling := One / Max_A_Val;

      Sum := Zero;
      for Row in Starting_Row .. Final_Row  loop
      for Col in Starting_Col .. Final_Col  loop
         tmp := Scaling * A(Row, Col);
         Sum := Sum + tmp * tmp;
      end loop;
      end loop;

      return Sqrt (Sum) * Max_A_Val;

   end Frobenius_Norm;


end Kalman_formatrix;
