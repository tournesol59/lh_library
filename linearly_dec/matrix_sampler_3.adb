
----------------------------------------------------------------------
-- package body matrix_sampler_3, test matrix generator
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
    

with Ada.Numerics.Discrete_Random;
package body matrix_sampler_3 is

 --  for Random nums:

 type Unsigned32 is mod 2**32;

 package Discrete_32_bit is new Ada.Numerics.Discrete_Random (Unsigned32);

 Random_Stream_id : Discrete_32_bit.Generator;

 type Bits_per_Ran is range 1 .. 32;

 -----------------
 -- Real_Random --
 -----------------

 -- if you use  No_of_Bits = 1, then get 0.5 and 0.0.
 -- if you use  No_of_Bits = 2, then get 0.75, 0.5, 0.25, 0.0.

 function Real_Random (No_of_Bits : Bits_per_Ran) return Real is
   N : constant Integer := Integer (No_of_Bits);
 begin
  
   return Two**(-N) * Real (Discrete_32_bit.Random (Random_Stream_id) / 2**(32-N));

 end Real_Random;

 ----------------
 -- Get_Zielke --
 ----------------

 procedure Get_Zielke
   (M              : out Matrix;
    Starting_Index : in Index;
    Max_Index      : in Index;
    Z              : in Real) 
  is
    x : constant Real := One;
    y : constant Real := Two;
    Start   : constant Index'Base := Starting_Index;
    Finish  : constant Index'Base := Max_Index;
    M_Order : constant Index'Base := Finish - Start + 1;
    Test : Index'Base;
  begin

    for i in Start .. Finish loop
    for j in Start .. Finish loop
       Test := (i-Start+1)+(j-Start+1);
       if i = j then
         if Test <= M_Order then
           M(i, j) := x + y + z;
         elsif Test < 2*M_Order then
           M(i, j) := x + z;
         else
           M(i, j) := x - y + z;
         end if;
       else
         if  Test <= M_Order then
           M(i, j) := x + y;
         else
           M(i, j) := x;
         end if;
       end if;
    end loop;
    end loop;

 end Get_Zielke;

 
 procedure Get_Pas_Fib_Rescaled
   (M              :     out Matrix;
    Starting_Index : in      Index := Index'First;
    Max_Index      : in      Index := Index'Last)
 is
    E_max : constant Integer := Real'Machine_Emax;
    Max_Allowed_Real     : constant Real := Two ** (E_max/2 + E_max/4);
    Inv_Max_Allowed_Real : constant Real := One / Max_Allowed_Real;
    M_max : Real;
 begin
    M := (others => (others => One));

    if Integer (Max_Index) - Integer (Starting_Index) > 0 then
    for Row in Starting_Index+1 .. Max_Index loop

      M_max := Zero;
      for Col in Starting_Index+1 .. Max_Index loop
        M(Row, Col) := M(Row-1, Col-1) + M(Row-1, Col);
        if abs M(Row, Col) > M_max then M_max := abs M(Row, Col); end if;
      end loop;

      -- rescale the whole Matrix:

      if M_max > Max_Allowed_Real then
        for r in Starting_Index .. Max_Index loop
        for c in Starting_Index .. Max_Index loop
          M(r, c) := Inv_Max_Allowed_Real * M(r, c);
        end loop;
        end loop;
      end if;

    end loop;
    end if;
 end Get_Pas_Fib_Rescaled;
 
 procedure Get_Pascal_Rescaled
   (M              :     out Matrix;
    Starting_Index : in      Index := Index'First;
    Max_Index      : in      Index := Index'Last)
 is
    E_max : constant Integer := Real'Machine_Emax;
    Max_Allowed_Real     : constant Real := Two ** (E_max/2 + E_max/4);
    Inv_Max_Allowed_Real : constant Real := One / Max_Allowed_Real;
    M_max : Real;
 begin
    M := (others => (others => Zero));

    for Col in Index loop
      M(Col, Col) := One; 
    end loop;

    for Row in Starting_Index .. Max_Index loop
      M(Row, Starting_Index) := One; 
    end loop;


    if Integer (Max_Index) - Integer (Starting_Index) > 1 then
    for Row in Starting_Index+2 .. Max_Index loop

      M_max := Zero;
      for Col in Starting_Index+1 .. Row-1 loop
        M(Row, Col) := M(Row-1, Col-1) + M(Row-1, Col);
        if abs M(Row, Col) > M_max then M_max := abs M(Row, Col); end if;
      end loop;

      -- rescale the whole Matrix:

      if M_max > Max_Allowed_Real then
        for r in Starting_Index .. Max_Index loop
        for c in Starting_Index .. Max_Index loop
          M(r, c) := Inv_Max_Allowed_Real * M(r, c);
        end loop;
        end loop;
      end if;

    end loop;
    end if;
 end Get_Pascal_Rescaled;
   
 procedure Init_Matrix 
   (M                    : out Matrix;
    Desired_Matrix       : in  Matrix_Id := Easy_Matrix;
    Starting_Index       : in  Index     := Index'First;
    Max_Index            : in  Index     := Index'Last)
 is
    A, OffFactor : Real;
    Prime_Factors, Denominator : Real;
    Start : Index;
 begin

   M := (others => (others => Zero));     --essential init.
   --the 0.0 is essential.

   case Desired_Matrix is

   when Anti_Hadamard_Upper_Tri =>

      M := (others => (others => Zero));     --essential init.

      for Col in Index'First+1 .. Index'Last loop
      for Row in Index'First .. Col-1 loop
         if ((Integer(Col) + Integer(Row)) mod 2) = 1 then
            M(Row, Col) := One;
         else
            M(Row, Col) := Zero;
         end if;
      end loop;
      end loop;

      for Col in Index loop
         M(Col, Col) :=  One;  
      end loop;

   when Anti_Hadamard_Lower_Tri =>

      M := (others => (others => Zero));     --essential init.

      for Col in Index'First .. Index'Last-1 loop
      for Row in Col+1 .. Index'Last loop
         if ((Integer(Col) + Integer(Row)) mod 2) = 1 then
            M(Row, Col) := One;
         else
            M(Row, Col) := Zero;
         end if;
      end loop;
      end loop;

      for Col in Index loop
         M(Col, Col) :=  One;  
      end loop;

   when Symmetric_Banded =>

      OffFactor := 2.101010101;

      for I in Index loop
        M(I, I) := One;
      end loop;

      for BottomDiagonal in Starting_Index+1..Index'Last loop
      for Row in BottomDiagonal..Index'Last loop
        M(Row, Row-BottomDiagonal+Starting_Index) 
                 := OffFactor * Real(BottomDiagonal);
      end loop;
      end loop;

      for Row in Starting_Index+1..Index'Last loop
      for Col in Starting_Index..Row-1 loop
         M(Col, Row) :=  M(Row, Col);  
      end loop;
      end loop;

   when Easy_Matrix =>

      OffFactor := 0.10101010101;

      for I in Index loop
        M(I, I) := 1.010101010101;
      end loop;

      for BottomDiagonal in Starting_Index+1..Index'Last loop
      for Row in BottomDiagonal..Index'Last loop
        M(Row, Row-BottomDiagonal+Starting_Index) 
         := 0.013 * Real(Row) / Real(Index'Last) 
                           + OffFactor / Real(BottomDiagonal);
      end loop;
      end loop;

      for Row in Starting_Index+1..Index'Last loop
      for Col in Starting_Index..Row-1 loop
         M(Col, Row) :=  M(Row, Col) + 0.333;  
      end loop;
      end loop;

   when Small_Diagonal  =>

      OffFactor := 1010101.01;

      for I in Index loop
        M(I, I) := 0.010101010101;
      end loop;

      for BottomDiagonal in Starting_Index+1..Index'Last loop
      for Row in BottomDiagonal..Index'Last loop
        M(Row, Row-BottomDiagonal+Starting_Index) 
         := 0.013 * Real(Row) / Real(Index'Last) 
                           + OffFactor / Real(BottomDiagonal);
      end loop;
      end loop;

      for Row in Starting_Index+1..Index'Last loop
      for Col in Starting_Index..Row-1 loop
         M(Col, Row) :=  M(Row, Col) + 0.333; -- the 333 illconditions it
      end loop;
      end loop;
   
   when Pascal_Col_Scaled  =>

      Get_Pascal_Rescaled (M, Starting_Index, Max_Index);

      declare
          Max, Scaling : Real;
          Col_Norm : array(Index) of Real;
      begin
        for Col in Starting_Index .. Max_Index loop
          Max := Zero;
          for Row in Starting_Index .. Max_Index loop
             if Abs M(Row, Col) > Max then Max := Abs M(Row, Col); end if; 
          end loop;
          Col_Norm(Col) := Max;
        end loop;
  
        for Col in Starting_Index .. Max_Index loop
          Scaling := Two ** (-Real'Exponent (Col_Norm(Col)));
          for Row in Starting_Index .. Max_Index loop
             M(Row, Col) :=  M(Row, Col) * Scaling; 
          end loop;
        end loop;
      end;


   when Pascal_Row_Scaled  =>

      Get_Pascal_Rescaled (M, Starting_Index, Max_Index);

      declare
          Max, Scaling : Real;
          Row_Norm : array(Index) of Real;
      begin
        for Row in Starting_Index .. Max_Index loop
          Max := Zero;
          for Col in Starting_Index .. Max_Index loop
             if Abs M(Row, Col) > Max then Max := Abs M(Row, Col); end if; 
          end loop;
          Row_Norm(Row) := Max;
        end loop;
  
        for Row in Starting_Index .. Max_Index loop
          Scaling := Two ** (-Real'Exponent (Row_Norm(Row)));
          for Col in Starting_Index .. Max_Index loop
             M(Row, Col) :=  M(Row, Col) * Scaling; 
          end loop;
        end loop;
      end;

   when Pas_Fib =>

      Get_Pas_Fib_Rescaled (M, Starting_Index, Max_Index);

   when Pascal  =>

      Get_Pascal_Rescaled (M, Starting_Index, Max_Index);

   when Forsythe_Symmetric  =>

      M := (others => (others => Zero));

      A := Two**(-8);

      for I in Index loop
         M(I, I) := A;
      end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col, Col-1) := One;
      end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

   when Forsythe_0 =>

      M := (others => (others => Zero));

      A := Two**(-8);

      for I in Index loop
         M(I, I) := A;
      end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col, Col-1) := One;
      end loop;

   when Forsythe_1 =>

      M := (others => (others => Zero));

      A := Two**(-15);

      for I in Index loop
         M(I, I) := A;
      end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col, Col-1) := One;
      end loop;

   when Zero_Diagonal  =>

      M := (others => (others => Zero));

     --for I in Index loop
     --   M(I, I) := Two**(-63);
     --end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Starting_Index .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Ring_Adjacency_0  =>

      M := (others => (others => Zero));

      M(Starting_Index, Max_Index) := One;
      M(Max_Index, Starting_Index) := One;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Starting_Index .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Ring_Adjacency_1  =>

      M := (others => (others => Zero));

      M(Starting_Index, Max_Index) :=  One;
      M(Max_Index, Starting_Index) := -One;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Starting_Index .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Wilkinson_plus_2I  =>

      Start := (Max_Index - Starting_Index + 1) / 2;

      for I in Index loop
        M(I, I) := Abs (Real (Start) - Real (I - Starting_Index)) + Two;
      end loop;

      for Col in Index'First+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Wilkinson_plus  =>

      Start := (Max_Index - Starting_Index + 1) / 2;

      for I in Index loop
        M(I, I) := Abs (Real (Start) - Real (I - Starting_Index));
      end loop;

      for Col in Index'First+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Wilkinson_minus  =>

      Start := (Max_Index - Starting_Index + 1) / 2;

      for I in Index loop
        M(I, I) := Real (Start) - Real (I - Starting_Index);
      end loop;

      for Col in Index'First+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

   when Zero_Diagonal_2  =>

      for I in Index loop
        M(I, I) := -Two ** (-32);
      end loop;

      for Col in Starting_Index+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Starting_Index .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

      --M(Starting_Index+2, Starting_Index) := One;
      --M(Starting_Index, Starting_Index+2) := One;

   when Upper_Ones  =>

      for Row in Starting_Index .. Index'Last loop
      for Col in Row .. Index'Last loop
         M(Row, Col) := One; 
      end loop;
      end loop;
   
      for Col in Starting_Index .. Index'Last loop
         M(Col, Col) := One;
      end loop;

   when Lower_Ones  =>

      for Row in Starting_Index .. Index'Last loop
      for Col in Row .. Index'Last loop
         M(Col, Row) := One; 
      end loop;
      end loop;
   
      for Col in Starting_Index .. Index'Last loop
         M(Col, Col) := One;
      end loop;

   when Zero_Cols_and_Rows  =>

      for Row in Starting_Index .. Index'Last loop
      for Col in Row .. Index'Last loop
         M(Col, Row) := One; 
      end loop;
      end loop;
   
      for Row in Starting_Index .. Starting_Index+3 loop
      for Col in Starting_Index .. Index'Last loop
         M(Col, Row) := Zero; 
      end loop;
      end loop;
   
      for Col in Starting_Index .. Starting_Index+3 loop
      for Row in Starting_Index .. Index'Last loop
         M(Col, Row) := Zero; 
      end loop;
      end loop;
   
   when Frank_1  =>   -- upper Hessenberg

      for Row in Starting_Index .. Max_Index loop
      for Col in Starting_Index .. Max_Index loop
         M(Row, Col) := Real (Max_Index) - Real (Index'Min (Col,Row))
                                         + Real (Starting_Index);
      end loop;
      end loop;

      for Col in Index'Base (Starting_Index) .. Index'Base (Max_Index)-2 loop
      for Row in Col+2 .. Max_Index loop
         M(Row, Col) := Zero;
      end loop;
      end loop;

   when Frank  =>

      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Index'Last loop
         M(Row, Col) := Real(Index'Min(Col,Row)) -  Real(Starting_Index) + One; 
      end loop;
      end loop;

   when Moler  =>

      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Index'Last loop
         M(Row, Col) :=  (Real(Index'Min(Col,Row)) -  Real(Starting_Index) - One);
      end loop;
      end loop;

      for Col in Starting_Index .. Index'Last loop
         M(Col, Col) :=  (Real(Col) -  Real(Starting_Index) + One); 
      end loop;

   when Random_16_bit  =>

      Discrete_32_bit.Reset (Random_Stream_id);

      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Index'Last loop
        M(Row, Col) := Real_Random(16);
      end loop;
      end loop;
   
   when Random_1_bit_anti  =>

      Discrete_32_bit.Reset (Random_Stream_id);

      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Row loop
        M(Row, Col) := Real_Random(1) - Half;
      end loop;
      end loop;

      for Row in Starting_Index .. Index'Last loop
      for Col in Row .. Index'Last loop
        M(Row, Col) := -M(Col, Row);
      end loop;
      end loop;
   
      for Row in Index loop
        M(Row, Row) := Zero;
      end loop;

   when Ding_Dong  =>
  
      --Prime_Factors := 166966608033225.0 * Two**(-47); 
      -- bring it near exact integer elements, but lose the Pi valued eigs.
  
      for Row in Starting_Index .. Max_Index loop
      for Col in Starting_Index .. Max_Index loop
         Denominator :=  Real(Max_Index - 1 + Starting_Index - Row - Col) + 1.5;
         M(Row, Col) :=  One / Denominator;
      end loop;
      end loop;
       
   when Hilbert  =>
  
    --Prime_Factors := 3.0*3.0*3.0*5.0*5.0*7.0*11.0*13.0*17.0; -- 8 x 8
    --Prime_Factors := 3.0*3.0*3.0*5.0*5.0*7.0*11.0*13.0*17.0*19.0*23.0; -- 14 x 14
    --Prime_Factors := 3.0*3.0*3.0*5.0*5.0*7.0*11.0*13.0*17.0*19.0*23.0*29.0; -- 15 x 15

    --Prime_Factors := 3.0*3.0*3.0*5.0*5.0*7.0*11.0*13.0*17.0*19.0*23.0*29.0*31.0*37.0;
      -- so  Prime_Factors / D  is exactly represented in 15 digit floating point
      -- up to D = 39 (allowing an 20x20 matrix).  Prime_Factors = 166966608033225.0

    --Prime_Factors := +166966608033225.0 * Two**(-47); -- bring it near to One
      Prime_Factors := (+166966608033225.0) * (+580027.0) * Two**(-68);
  
      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Index'Last loop
         Denominator :=  Real(Row) + Real(Col) - Two*Real(Starting_Index) + One;
         M(Row, Col) :=  Prime_Factors / Denominator;
      end loop;
      end loop;

   when Lotkin  =>
  
      -- up to D = 39 (allowing an 20x20 matrix).  Prime_Factors = 166966608033225.0

      Prime_Factors := +166966608033225.0 * Two**(-47); -- bring factor near to One
  
      for Row in Starting_Index .. Index'Last loop
      for Col in Starting_Index .. Index'Last loop
        Denominator :=  Real(Row) + Real(Col) - Two*Real(Starting_Index) + One;
        M(Row, Col) :=  Prime_Factors / Denominator;
      end loop;
      end loop;
       
      for Row in Starting_Index .. Index'Last loop
        M(Row, Starting_Index) :=  One;
      end loop;
       
   when Fiedler_0  =>

      declare
        C : array(Index) of Real;
	Length : constant Real := (Real (Max_Index) - Real (Starting_Index) + One);
        Scale  : constant Real := Two**(-Real'Exponent (Length) + 8);
      begin

        for i in Starting_Index .. Max_Index loop
          C(i) := Scale / (Real(i) - Real(Starting_Index) + One)**2;
        end loop;
      
        for Row in Starting_Index .. Max_Index loop
        for Col in Starting_Index .. Max_Index loop
           M(Col, Row) := Abs (C(Row) - C(Col));
        end loop;
        end loop;

      end;
   
   when Fiedler_1  =>

      declare
        C : array(Index) of Real;
	Length : constant Real := 0.5*(Real (Max_Index) - Real (Starting_Index) + One);
        Scale  : constant Real := Two**((-4)*Real'Exponent (Length));
      begin

        for i in Starting_Index .. Max_Index loop
          C(i) :=  Scale * (Real(i) - Real(Starting_Index) - 2.0) ** 3;
        end loop;
      
        for Row in Starting_Index .. Max_Index loop
        for Col in Row .. Max_Index loop
           M(Col, Row) := Abs (C(Row) - C(Col));
        end loop;
        end loop;

      end;
   
   when U_hard  => 

      -- hard on calculation of  U, V

      M := (others => (others => One));

      for Col in Index loop
       --M(Starting_Index, Col) := Zero; 
         M(Col, Starting_Index) := Zero;
      end loop;

   when Companion  => 

      -- eigvals are zeros of poly w/ coefficients in 1st Row:
      --   P(x) = x**n + M(1)*x**(n-1) + ... + M(n)
      -- here M = n, n-1, ...

      M := (others => (others => Zero));

      for Row in Starting_Index .. Max_Index-1 loop
        M(Row, Row+1) := One;
      end loop;

      for Row in Starting_Index .. Max_Index loop
      --M(Row, Starting_Index) := Real (Max_Index) - Real (Row) + Two**(-8);
      --M(Row, Starting_Index) := Two**(-48) + Two**(Integer(Row)-Integer(Max_Index)-1);
        M(Row, Starting_Index) := One/Real(-Integer(Row)+Integer(Starting_Index)-1)**5;
      end loop;

   when Gear_0  => 

      M := (others => (others => Zero));

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

      for Col in Index'First+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      M(Max_Index, Starting_Index) := -(One + Two**(-8)); 
      M(Starting_Index, Max_Index) :=  (One + Two**(-8));
      -- the "-" makes it almost singular if M = One

   when Gear_1  => 

      M := (others => (others => Zero));

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

      for Col in Index'First+1 .. Index'Last loop
        M(Col-1, Col) := One;
      end loop;

      M(Max_Index, Starting_Index) := -One;
      M(Starting_Index, Max_Index) :=  One;
      -- the "-" makes it almost singular if M = One

   when Fibonacci  => 

      -- golden mean eigval p = (1+sqrt(5))/2 (all same val); maximally defective;
      -- Has eigenvalue p with eigenvector (1, p, p^2, ..., p^(N-1)).

      M := (others => (others => Zero));

      for Col in Index loop
        M(Col, Col) := One;
      end loop;

      for Col in Index'First .. Index'Last-1 loop
        M(Col+1, Col) := One;
      end loop;

      M(Starting_Index, Starting_Index)   := Zero;
      M(Starting_Index, Starting_Index+1) := One;

   when Peters  =>  -- one small eig., lower triangular

      for Col in Starting_Index .. Max_Index loop
      for Row in Starting_Index .. Col loop
         M(Col, Row) := -One; 
      end loop;
      end loop;
   
      for Col in Index loop
         M(Col, Col) := One;
      end loop;

   when Peters_0  =>  -- one small eig., upper triangular

      for Col in Starting_Index .. Max_Index loop
      for Row in Starting_Index .. Col loop
         M(Row, Col) := -One; 
      end loop;
      end loop;
   
      for Col in Index loop
         M(Col, Col) := One;
      end loop;

   when Combin  =>  

      M := (others => (others => Half));
   
      for Col in Index loop
         M(Col, Col) := Half + Half**11;
      end loop;

   when Peters_1  =>  -- transpose of peters_2 matrix. row pivoting likes this:

      for Row in Starting_Index .. Max_Index loop
      for Col in Row .. Max_Index loop
         M(Row, Col) := -One; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
         M(Max_Index, Col) := One;
      end loop;

      for Col in Starting_Index .. Max_Index loop
         M(Col, Col) := One;
      end loop;

   when Peters_2  =>  -- real peters matrix. row pivoting hates this:

      declare 
        Eigval : constant Real := Zero;
      begin
        for Row in Starting_Index .. Max_Index loop
        for Col in Starting_Index .. Row       loop
           M(Row, Col) := -One + Eigval; -- Eigval is one of the eigs
        end loop;
        end loop;
      end;

      for Row in Starting_Index .. Max_Index loop
       --M(Row, Max_Index) := One - 1.0E-9; -- kills the error growth
         M(Row, Max_Index) := One;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

   when Non_Diagonalizable =>

      M := (others => (others => Zero));  -- Essential init. The 0.0 is essential.

      for Col in Starting_Index+1 .. Max_Index loop
        M(Col-1, Col) := One;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := 0.5;
      end loop;

   when Upper_Tri_K  => 

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     c : Real;
    begin

    --c := Half; 
      c := Two;  -- high condition num! 

      for Row in Starting_Index .. Max_Index loop
      for Col in  Row .. Max_Index      loop
         M(Row, Col) := -c; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

    end;

   when Lower_Tri_K  => 

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     c : Real;
    begin

    --c := Half; 
      c := Two;  -- high condition num! 

      for Row in Starting_Index .. Max_Index loop
      for Col in Starting_Index .. Row       loop
         M(Row, Col) := -c; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

    end;

   when Kahan_Row_Scaled  =>  --  make max element of Kahan Row = 1

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     c : Real;
    begin

      c := Two; 
    --c := One - Two**(-10);
    --c := 0.70710678118654752440;
    --c := Half;

      for Row in Starting_Index .. Max_Index loop
      for Col in  Row .. Max_Index      loop
         M(Row, Col) := -c; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

    end;

   when Kahan  =>  --  need s**2 + c**2 = 1

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     s, c, s_i : Real;
     i : Integer;
    begin

      s := 0.70710678118654752440;
      c := 0.70710678118654752440;

      for Row in Starting_Index .. Max_Index loop
      for Col in  Row .. Max_Index      loop
         M(Row, Col) := -c; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

      i := 0;
      for Row in Starting_Index .. Max_Index loop
        s_i := s**i;
        i   := i + 1;
        for Col in Starting_Index .. Max_Index loop
           M(Row, Col) := s_i * M(Row, Col); 
        end loop;
      end loop;

    end;

   when Kahan_Col_Scaled_2  =>  --  make length of Col = 1

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     s, c, s_i : Real;
     i : Integer;
     Col_Norm : array(Index) of Real;
    begin

      s := 0.70710678118654752440;
      c := 0.70710678118654752440;

      for Row in Starting_Index .. Max_Index loop
      for Col in  Row .. Max_Index      loop
         M(Row, Col) := -c; 
      end loop;
      end loop; 
      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

      i := 0;
      for Row in Starting_Index .. Max_Index loop
        s_i := s**i;
        i   := i + 1;
        for Col in Starting_Index .. Max_Index loop
           M(Row, Col) := s_i * M(Row, Col); 
        end loop;
      end loop;

      -- Got Kahan, now normalize the cols:

      for Col in Starting_Index .. Max_Index loop
        s_i := Zero;
        for Row in Starting_Index .. Max_Index loop
           s_i := s_i + Abs M(Row, Col); 
        end loop;
        Col_Norm(Col) := S_i;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        for Row in Starting_Index .. Max_Index loop
           M(Row, Col) :=  M(Row, Col) / Col_Norm(Col); 
        end loop;
      end loop;

    end;

   when Kahan_Col_Scaled  =>  --  need s**2 + c**2 = 1; make max element of Col = 1

    M := (others => (others => Zero));     --essential init.
    --the 0.0 is essential.

    declare
     s, c, s_i : Real;
     i : Integer;
    begin

      s := 0.70710678118654752440;
      c := 0.70710678118654752440;

      for Row in Starting_Index .. Max_Index loop
      for Col in  Row .. Max_Index      loop
         M(Row, Col) := -c; 
      end loop;
      end loop;

      for Col in Starting_Index .. Max_Index loop
        M(Col, Col) := One;
      end loop;

      i := 0;
      for Row in Starting_Index .. Max_Index loop
        s_i := s**i;
        i   := i + 1;
        for Col in Starting_Index .. Max_Index loop
           M(Row, Col) := s_i * M(Row, Col); 
        end loop;
      end loop;

      for Col in Starting_Index+1 .. Max_Index loop
        for Row in Starting_Index .. Max_Index loop
           M(Row, Col) := M(Row, Col) / (c);
        end loop;
      end loop;

    end;

   when Vandermonde  =>
 
     -- small elements underflow; max element near ~1.

     Vandermondes_Matrix:
     declare
       Exp, X_Count : Integer;
       X : Real;
       Half_No_Of_Rows : constant Integer 
                  := (Integer(Max_Index) - Integer(Starting_Index) + 1)/2;
       B : constant Real := One / Real (Half_No_Of_Rows);
       A : constant Real := Two ** (Real'Exponent(B) - 1);
     begin
       for Row in Starting_Index .. Max_Index loop
       for Col in Starting_Index .. Max_Index loop
         Exp         := Integer(Col) - Integer(Starting_Index);
         X_Count     := Integer(Row) - Integer(Starting_Index); 
         X           := A * (Real (X_Count - Half_No_Of_Rows));
         M(Row, Col) := X ** Exp;
       end loop;
       end loop;
     end Vandermondes_Matrix;
     
   when Trench =>
  
     Get_Trench:
     declare
     --Alpha : constant Real := -One; -- singular submatrices.
       Alpha : constant Real := One; -- highest cond. num.
       i, j : Integer;
       subtype Row_Index is Index;
       subtype Col_Index is Index;
       Starting_Row : constant Row_Index := Starting_Index;
       Starting_Col : constant Col_Index := Starting_Index;
     begin
       for Row in Starting_Row .. Max_Index loop
       for Col in Starting_Col .. Max_Index loop

         if Row = Col then
           M(Row, Col) := Alpha;
         else
	   i := Integer(Row);
	   j := Integer(Col);
           M(Row,Col) := 2.0**(-Abs (i - j) + 1);
         end if;

    end loop;
    end loop;
    end Get_Trench;

   when Zielke_0 =>

     --z : constant Real :=  One; -- Singular

     Get_Zielke (M, Starting_Index, Max_Index, One);

   when Zielke_1 =>

     --z : constant Real :=  -One; -- ill conditioned

     Get_Zielke (M, Starting_Index, Max_Index, -One);

   when Zielke_2 =>

     Get_Zielke (M, Starting_Index, Max_Index, (+2.0));

   when All_Zeros  =>
 
      M := (others => (others => Zero));
 
   when All_Ones  =>
 
      M := (others => (others => One));
 
   end case;

 end Init_Matrix;


end Matrix_Sampler_3;
