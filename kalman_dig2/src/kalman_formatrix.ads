--Package to implement the elementary matrices operations needed by kalman
--
---------------------------------------------
	--Step 1: define generics
---------------------------------------------	
   type Real is digits <>;

   subtype Row_Index is range <>;
   subtype Col_Index is range <>;
   --  This means:
   --  Col vectors are indexed by R_Index, 
   --  Row vectors are indexed by C_Index. 
   --  The matrix is M x N:  M rows by N cols.
   --  M rows means that:    M = R_Index'Last - R_Index'First + 1
   --  N cols means that:    N = C_Index'Last - C_Index'First + 1

   type Matrix is array(Row_Index, Col_Index) of Real;
   type Row_Vect is array(Index) of Real;

   subtype Col_Vect is Row_Vect;

package Kalman_formatrix is

   -- transpose matrix A -> A'
   procedure A_transpose
     (A            : in out Matrix;
     A_row	   : in Integer;
     A_col	   : in Integer);


   -- product transposed A times V, A'x V 
   function A_transpose_times_Vec 
     (A            : in     Matrix;
      Vector       : in     Col_Vect)
    --Final_Row    : in     Index; 
    --Final_Col    : in     Index;
    --Starting_Row : in     Index; 
    --Starting_Col : in     Index)
      return Col_Vect;

   -- product transposed A times X, A' x X
   function MultiplicationA_trans_X
	   (A      : in Matrix;
	    X      : in Matrix;
	    A_row  : in Integer;
	    A_col  : in Integer;  -- must be equal to X_row
	    X_col  : in Integer)
	    return Matrix ;

   -- product matrix A times V, A x V
   function A_times_Vec 
     (A            : in     Matrix;
      Vector       : in     Col_Vect)
    --Final_Row    : in     Index; 
    --Final_Col    : in     Index;
    --Starting_Row : in     Index; 
    --Starting_Col : in     Index)
      return Col_Vect;

    -- product matrix A times X, A x X
    function MultiplicationXA
	   (X      : in Matrix;
	    A      : in Matrix;
	    X_row  : in Integer;
	    A_row  : in Integer;  -- must be equal to X_col
	    A_col  : in Integer)
	    return Matrix;

   -- Frobenius Norm of a Matrix   
   function Frobenius_Norm 
     (A : in Matrix)
      return Real;
      
end Kalman_formatrix;
