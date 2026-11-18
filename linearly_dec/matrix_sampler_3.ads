
-----------------------------------------------------------------------
-- package matrix_sampler_3, test matrix generator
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
    
-- Collection of square matrices.  Most are ill conditioned, singular
-- or badly scaled.

generic
  type real is digits <>;
  type Index is range <>;
  type Matrix is array(Index, Index) of Real;
package matrix_sampler_3 is

   type Matrix_Id is 
     (U_Hard,           -- slow convergence on Golub SVD, all 1's except 1st col=0
      Pas_Fib,     -- ill-conditioned if > 9x9; , rescaled if big
      Pascal,      -- ill-conditioned if > 9x9; eigvals = x, 1/x all>0, rescaled if big
      Lower_Tri_K,      -- lower tri, non-singular, v high condition num
      Zielke_0,         -- symmetric, clustered eigs, ill conditioned
      Zielke_1,         -- symmetric, clustered eigs, singular
      Zielke_2,         -- symmetric, clustered eigs, singular
      Vandermonde, -- 
      Pascal_Row_Scaled,
      Pascal_Col_Scaled,
      Non_Diagonalizable, -- one small singular val.
      Gear_0,             -- non symm, non singular, one small sing val
      Gear_1,             -- non symm, singular
      Upper_Tri_K,
      Frank,            -- symmetric, ill conditioned
      Frank_1,          -- 1 small singular val, upper Hessenberg
      Hilbert,     -- exactly represented in 15 digit Real only up to 20x20 matrix.
      Lotkin,      -- like Hilbert, but not symmetric
      Kahan,
      Kahan_Col_Scaled,
      Kahan_Col_Scaled_2,
      Kahan_Row_Scaled,
      Ding_Dong,   -- eigs clustered very near (18+ sig. figures) +/- pi
      Random_16_bit,        -- on [0,1), new seed each run. 
      Random_1_bit_anti,    -- anti-sym, singular, on [0,1), new seed each run.
      Zero_Cols_and_Rows,  -- 1st 3 rows and cols all 0; else its Random
      Upper_Ones,          -- triangular
      Lower_Ones,          -- triangular
      Combin,           -- solutions with maximally high error for given condition num?
      Symmetric_Banded, -- but not diagonally dominant, moderately ill-conditioned
      All_Ones,
      Peters,      -- 1 small eig, like Givens_Moler, lower triangular
      Peters_0,    -- 1 small eig, like Givens_Moler, upper triangular
      Peters_1,    -- ok w. row pivoting, LU
      Peters_2,    -- bad w/ row pivoting, LU
      Fiedler_0,   -- symm, non singular
      Fiedler_1,   -- non symm, upper tri,0 diagonal, singular, one 0 sing val
      Trench,
      Forsythe_Symmetric,
      Forsythe_0,       -- Small diag, all eigs on circle of radius A=2**(-8)
      Forsythe_1,       -- Small diag, all eigs on circle of radius A=2**(-15)
      Companion,        -- Eigs are roots of companion polynomial
      Small_Diagonal,   -- but not symmetric
      Ring_Adjacency_0, 
      Ring_Adjacency_1, 
      Zero_Diagonal,    -- odd matrix order singular, eg 13x13
      Zero_Diagonal_2,  -- odd matrix order singular, eg 13x13
      Moler,            -- stnd moler's matrix
      Wilkinson_minus,  -- strictly its W- only for odd N: then just one 0.0 eigval
      Wilkinson_plus,   -- strictly its W+ only for odd N.
      Wilkinson_plus_2I,
      Fibonacci,        -- non symm, non singular, tri diag
      Anti_Hadamard_Upper_Tri, -- 1 small sing.val, non singular
      Anti_Hadamard_Lower_Tri, -- 1 small sing.val, non singular
      Easy_Matrix, 
      All_Zeros);


   procedure Init_Matrix 
     (M                    : out Matrix;
      Desired_Matrix       : in  Matrix_Id := Easy_Matrix;
      Starting_Index       : in  Index     := Index'First;
      Max_Index            : in  Index     := Index'Last);
     
private

   Zero : constant Real := +0.0;
   Half : constant Real := +0.5;
   One  : constant Real := +1.0;
   Two  : constant Real := +2.0;

end matrix_sampler_3;
