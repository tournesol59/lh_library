
-----------------------------------------------------------------------
-- package Givens_QR, QR decomposition using Givens rotations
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
--  
--  PACKAGE Givens_QR
--  
--  QR decomposition and linear equation solving for rectangular real
--  valued matrices. The procedure uses Givens rotations with column 
--  pivoting and scaling to factor matrix A into a product of an 
--  orthogonal matrix Q and an upper triangular matrix R:  A*S*P = Q*R. 
--  Matrix S is a diagonal matrix that scales the columns of A. Matrix
--  P contains the column permutations performed during col pivoting.
--  
--  A matrix with m rows, n columns (m x n) and elements of generic type
--  Real is input as "A" and returned in Q R form.  Matrix A is overwritten
--  with R and should be saved prior to decomposition if it needed. The
--  QR decomposition can be performed on arbitrary sub-blocks of matrix A.
--  Must have No_of_Rows >= No_Of_Cols: m >= n.  (If m < n it is usually
--  best to get the QR decompostion of A_transpose anyway; see below.)
--  
--  The decomposition uses Givens rotations rather than Householder
--  reflections. Givens rotations require more
--  floating point operations than the usual Householder method, but
--  Householder QR's are common, so I decided to do a Givens version.
--  Givens QR's are easier to optimize for numerical accuracy.
--  The Givens arithmetic is slightly enhanced to provide a few additional
--  bits of numerical accuracy, (which increases the total FLOP count
--  even more). Scaling and column pivoting also slow down the QR 
--  decomposition. Pivoting slows down the routine even more by degrading
--  the ability of the compiler to optimize the matrix vector operations.
--  So generally, accuracy is favored over speed.
--  
--  Without column pivoting, it would probably have been a waste of time
--  writing this - might as well use LU decomposition. Column pivoting is 
--  what makes QR rank revealing.  Actually, there are cases in which
--  the rank-revealing fails completely, but in practice it works well. 
--
--  The rank revealing property is the key to producing high-quality least 
--  squares solutions, and makes QR applicable in a lot of cases that
--  would otherwise require (slower) singular value decompositions (SVD).
--  
--  If the diagonal of R contained the singular values of A exactly, then
--  the rank-revealing would be perfect. It is a good idea to assume that R
--  contains at the very best a rough approximation of the max and min singular 
--  values. If you need accuracy and reliability in rank-revealing and
--  null-space calculations, then SVD is still best. There are QR algorithms
--  that guarantee rank-revealing, but Givens_QR is not one of them.
--  
--  Column scaling is mostly done to prevent floating point overflow
--  during multiplication. It improves the reliability of the decomposition,
--  its done by default. Scaling also reduces condition number in 
--  a few cases.
--  
--  Procedures QR_Decompose and QR_Solve return solutions of the simultaneous 
--  linear equations A*x = b, where A is an arbitrary real valued matrix.
--  The vector b is input into procedure QR_Solve, and the solution is 
--  returned as x.  Actually, QR can be used to generate least squares 
--  solutions: vectors x that minimize the sum of squares: |A*x - b|^2.
--  (The system of linear equations A*x = b may have no exact solution x, or
--  it may have an infinite number of solutions.)
--  
--  The QR assumes m >= n. (Number of Rows is greater than or equal to 
--  number of Cols.)  If m < n (an underdetermined system of equations)
--  then you QR decompose the transpose of A.  The user of the routine
--  does the transpose, not the routine.  (See Notes on Use below.)
--  
--  
--  Notes on Use
--  
--  Notice we require No_of_Rows >= No_Of_Cols: m >= n.
--
--   A*x = b is
--  
--   a  a  a  a        x       b
--   a  a  a  a        x       b
--   a  a  a  a    *   x   =   b
--   a  a  a  a        x       b
--   a  a  a  a                b
--   a  a  a  a                b
--   a  a  a  a                b
--   a  a  a  a                b
--  
--  Suppose instead that m < n.  (Number of rows is less than number of 
--  columns.)  Then  A x = b is an underdetermined system of
--  equations.  In this case there may exist an infinite
--  number of solutions for x. Usually the preferred solution x is the
--  x of minimum length. To solve for the x of minimum length, decompose 
--  the transpose of A. Let A' = transpose(A) and obtain the usual Q*R = A'.  
--  Using Q and R in this form yields solutions of x in A x = b that have the
--  desired property. Here the equation A x = b becomes R' (Q' x) = b, 
--  or R' z = b, where R' is m x m, and z and b are vectors of length m.

generic

   type Real is digits <>;

   type R_Index is range <>;  --  Row_id : R_Index; 
   type C_Index is range <>;  --  Col_id : C_Index;
   --  This means:
   --  Col vectors are indexed by R_Index, 
   --  Row vectors are indexed by C_Index. 
   --  The matrix is M x N:  M rows by N cols.
   --  M rows means that:    M = R_Index'Last - R_Index'First + 1
   --  N cols means that:    N = C_Index'Last - C_Index'First + 1

   type A_Matrix is array(R_Index, C_Index) of Real;
   --  A is the matrix to be QR decomposed.
   --  The Q matrix (a sequence of Givens rotations) is stored in a 
   --  matrix with the same shape as A.


package Givens_QR is

   type Row_Vector is array(C_Index) of Real; 
   --  Row vector of A_Matrix
   --  Row vector of R_Matrix also (R is essentially a square matrix)

   type Column_Vector is array(R_Index) of Real; 
   --  Col vector of A_Matrix

   type Permutation is array(C_Index) of C_Index;
   --  The columns are rearranged as a result of pivoting. The swaps are
   --  stored in Col_Permutation : Permutation.  So if Col 1 is swapped with
   --  Col 6, then Col_Permutation(1) = 6, and Col_Permutation(6) = 1.

   type Rotation is record
     Cosine : Real;
     Sine   : Real;
   end record;

   Identity : constant Rotation := (+0.0, +0.0);

   type Rot_Set  is array (R_Index, C_index) of Rotation;
   type Rot_Code is array (R_Index, C_index) of Boolean;
   pragma Pack (Rot_Code);

   type Q_matrix is record
      Rot              : Rot_Set;
      P_bigger_than_L  : Rot_Code;
      Final_Row    :  R_Index;
      Final_Col    :  C_Index;
      Starting_Row :  R_Index;
      Starting_Col :  C_Index;
   end record;

   --  Notice   Q_matrix.Rot   has the same shape as A: M x N.
   --  The true Q is M x M, not M x N like A, but the above matrix holds
   --  the rotation matrices that can be used to create Q.


   procedure QR_Decompose 
     (A                  : in out A_Matrix;     --  overwritten with R
      Q                  :    out Q_Matrix;
      Col_Scalings       :    out Row_Vector;
      Col_Permutation    :    out Permutation;
      Final_Row          : in     R_Index := R_Index'Last;
      Final_Col          : in     C_Index := C_Index'Last;
      Starting_Row       : in     R_Index := R_Index'First;
      Starting_Col       : in     C_Index := C_Index'First);
   
   --  procedure QR_Decompose factors A into  A*S*P = Q*R, where S is diagonal,
   --  and P permutes the order of the columns of a matrix.
   --  
   --  The input matrix A is overwritten with R.
   --  
   --  Must have No_of_Rows >= No_Of_Cols, and at least 2 rows and at least 2 cols.
   --  otherwise Argument_Error is raised:
   --  
   --  if No_Of_Cols > No_of_Rows then   raise Ada.Numerics.Argument_Error;  end if;
   --  if No_Of_Cols < 2.0        then   raise Ada.Numerics.Argument_Error;  end if;


   Default_Singularity_Cutoff  : constant Real := Real'Epsilon * (+2.0)**12;
   --  Used by QR_Solve to handle singular matrices, and ill-conditioned matrices:
   --  
   --  If a diagonal element of R falls below this fraction of the max R element,
   --  then QR_Solve tosses out the corresponding Q column (to get a matrix that
   --  is very near the original matrix, but much better conditioned). The range
   --  Real'Epsilon * 2**10 to Real'Epsilon * 2**24 seems ok. Ill-conditioned
   --  matrices can behave either worse or better as you vary over this range. 
   --  2.0**12 is a good compromise. It means Default_Singularity_Cutoff ~ 2**(-38).

   procedure QR_Solve 
     (X                  :    out Row_Vector;    --  Solution vector
      B                  : in     Column_Vector;
      R                  : in     A_Matrix; --  Original A holds the R after call to QR
      Q                  : in     Q_Matrix; 
      Col_Scalings       : in     Row_Vector;
      Col_Permutation    : in     Permutation;
      Singularity_Cutoff : in     Real := Default_Singularity_Cutoff);


   --  Get Product = Q'*B

   function Q_transpose_x_Col_Vector
     (Q : in Q_Matrix;
      B : in Column_Vector)
      return Column_Vector;


   --  Get Product = Q*B   

   function Q_x_Col_Vector
     (Q : in Q_Matrix;
      B : in Column_Vector)
      return Column_Vector;

   --  type A_Matrix is a list of Column_Vector's:

   procedure Q_x_Matrix
     (Q : in Q_Matrix;
      A : in out A_Matrix);


  --  type V_Index is range <>;

  --  Get Product = Q*V

   subtype V_Index is R_Index;  
   --  This makes V is square, so can be used for making Q in 
   --  explicit matrix form.

   type V_Matrix is array(R_Index, V_Index) of Real;
   --  V might for example be the identity matrix so can get Q in 
   --  matrix form: Q*I = Q, using    procedure Q_x_V_Matrix.
 
   procedure Q_x_V_Matrix
    (Q : in     Q_Matrix;
     V : in out V_Matrix);


   procedure Q_transpose_x_V_Matrix
    (Q : in     Q_Matrix;
     V : in out V_Matrix);


   Scaling_Desired  : constant Boolean := True;
   --  Scaling prevents overflows. 

   Pivoting_Desired : constant Boolean := True;
   --  Pivoting prevents certain catastrophic failures in equation solving.
   --  Also pivoting is a necessary condition for rank-revealing decomposition.
   --  It is not a sufficient condition, but complete failure is rare in practice.

private

   Zero : constant Real := +0.0;
   One  : constant Real := +1.0;
   Two  : constant Real := +2.0;

   Exp_Min          : constant Integer := Real'Machine_Emin;
   Min_Allowed_Real : constant Real    := Two**(Exp_Min / 2 + Exp_Min / 4);

end Givens_QR;
