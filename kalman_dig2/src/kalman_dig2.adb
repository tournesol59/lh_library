-- Big program to test the kalman filter matrix recursive programming
-- NOT COMPLETED NOW!
with Ada.Text_IO; use Ada.Text_IO;
with cholesky_LU;
with Crout_LU;
with Ada.Numerics;
with Ada.Numerics.Generic_Elementary_Functions;
--with Ada.Float_IO;
with Ada.Integer_Text_IO;

procedure Kalman_Dig2 is

---------------------------------------------
--Step 1: charging vars and packages
---------------------------------------------
type Real is digits 15;

subtype Index is Integer range 1..191;

subtype Row_Index is Index;
subtype Col_Index is Index;

Starting_Row : constant Row_Index := Index'First + 0;
Starting_Col : constant Col_Index := Index'First + 0;
Final_Row : constant Row_Index := Index'Last- 0;
Final_Col : constant Col_Index := Index'Last- 0;

type Matrix is array(Row_Index, Col_Index) of Real;
type Row_Vect is array(Index) of Real;

subtype Col_Vect is Row_Vect;
--pragma Convention (Fortran, Matrix); --No! This QR prefers Ada convention.

package math is new Ada.Numerics.Generic_Elementary_Functions (Real);
use math;

package for_mat is new Kalman_formatrix
(Real     => Real,
Index  => Index,
Matrix => Matrix);
use for_mat;

--   package ch_LU is new cholesky_LU
--     (Real     => Real,
--      Index  => Index,
--      Matrix => Matrix);
--   use ch_LU;

--   package cr_LU is new Crout_LU
--     (Real     => Real,
--      Index  => Index,
--      Matrix => Matrix);
--   use cr_LU;

package rio is new Float_IO(Real);
use rio;

package iio is new Integer_IO(Integer);
use iio;

subtype Real_Extended  is Real;     -- general case, and for best speed
--type Real_Extended  is digits 18;   -- 18 ok on intel
Zero : constant Real := +0.0;
One  : constant Real := +1.0;
Two  : constant Real := +2.0;

----------------
-- VARIABLES
----------------
MaxName      : CONSTANT Positive := 80;
SUBTYPE NameRange IS Positive RANGE 1..MaxName;
DecomposeTypName   : String(NameRange):= (others => '#');
InFileName   : String(NameRange):= (others => '#');
OutFileName  : String(NameRange):= (others => '#');
TypNameLength : NameRange;
InNameLength : NameRange;
OutNameLength: NameRange;
InData       : Ada.Text_IO.File_Type;
OutData      : Ada.Text_IO.File_Type;

DecCholesky : Boolean;
-- NextCh       : Character;
Sum, Number       : Real;
R_Index, C_Index : Integer;
DP_norm, DPSym_norm      : Real;
Max_DP_norm : constant Real :=0.0001;
Col_Result_1, Col_Source_1      : Ch_LU.Col_Vector;
Col_Result_2, Col_Source_2      : Cr_LU.Col_Vector;
Result_1, Result_2              : Matrix;
F_IN, G_IN, H_IN, Q_IN, R_IN    : Matrix;  --inputs
begin
---------------------------------------------
-- Step 2: read input file and initialization
---------------------------------------------
--import matrix F_IN and Q_IN only
--

-- get input file name and open it
Ada.Text_IO.Put(Item => "Please enter name of file to copy >");
Ada.Text_IO.Get_Line(Item => InFileName, Last => InNameLength);
Ada.Text_IO.Open(File => InData, Mode => Ada.Text_IO.In_File,
Name => InFileName(1..InNameLength));
-- get output file name and create it
Ada.Text_IO.Put(Item => "Please enter name of the new file >");
Ada.Text_IO.Get_Line(Item => OutFileName, Last => OutNameLength);
Ada.Text_IO.Create(File=>OutData, Mode=>Ada.Text_IO.Out_File,
Name=>OutFileName(1..OutNameLength));
-- get cholesky or crout:
Ada.Text_IO.Put(Item => "Please enter 'ch' for cholesky or 'cr' for crout >");
Ada.Text_IO.Get_Line(Item => DecomposeTypName, Last => TypNameLength);

-- *************** import F_IN matrix  ***************
R_Index :=1;
C_Index :=1;
-- Ada.Integer_IO.Get(File => InData, Item => n_p, Width => 0);  -- Linux
Get(File => InData, Item => n_n, Width => 0); -- Windows
-- Ada.Integer_IO.Get(File => InData, Item => n_p, Width => 0); --Linux, A_IN is square mat
Get(File => InData, Item => n_test, Width => 0); --Windows, F_IN is square mat
If (n_test /= n_n) then
Ada.Text_IO.Put("Error, F_IN must be a square matrix.");
Ada.Text_IO.New_Line;
--        exit;  -- exit not possible, try goto in future
end if;

loop
exit when (R_Index > n_n);
C_Index :=1;
loop
--	exit when Ada.Text_IO.End_Of_Line(InData);
exit when (C_Index > n_n);
--	Ada.Float_IO.Get(File => InData, Item => Number, Width => 0);	-- Linux
Get(File => InData, Item => Number, Width => 0);  -- Windows

F_IN(R_Index, C_Index) := Number;
C_Index :=C_Index+1;
end loop;
R_Index :=R_Index+1;
end loop;

-- *************** import Q_IN matrix  ***************
Get(File => InData, Item => n_test, Width => 0);  -- Windows
Get(File => InData, Item => n_test2, Width => 0);  -- Windows
-- Ada.Integer_IO.Get(File => InData, Item => n_test, Width => 0);  -- Linux
If (n_test /= n_p) then
Ada.Text_IO.Put("Error, H_IN and Q_IN must have same number of rows.");
Ada.Text_IO.New_Line;
--        exit;  -- exit not possible, try goto in future
end if;
If (n_test /= n_test2) then
Ada.Text_IO.Put("Error, Q_IN must be square matrix.");
Ada.Text_IO.New_Line;
--        exit;  -- exit not possible, try goto in future
end if;
R_Index :=1;
C_Index :=1;
loop
exit when (R_Index > n_p);
C_Index :=1;
loop
exit when (C_Index > n_p);
Get(File => InData, Item => Number, Width => 0); --Windows
Q_IN(R_Index, C_Index) :=Number;
C_Index :=C_Index+1;
end loop;
R_Index :=R_Index+1;
end loop;

---------------------------------
-- Step 3: iterative algorithm
---------------------------------
DP_norm :=2.0 * Max_DP_norm;
DPSym_norm := 0.0;
i_iter :=1;
Kal_iter :=(others => (others => Zero));
P_Next :=(others => (others => Zero));
for Row in 1..n_n loop
P_Next(Row, Row) := One;  -- Initialization has to be positive-definite
end loop;
loop
exit when (DP_norm < Max_DP_norm) or (i_iter> 1000);

Put(OutData, "Number of iterations: ");
Put(File=> OutData,
Item => i_iter);
Ada.Text_IO.New_Line(OutData);
Ada.Text_IO.Put(OutData, "Norm of the Difference of the Matrix P(i+1) and P(i): ");
Put(File=> OutData,
Item => DP_norm,
Fore => Default_Fore,
Aft => Default_Aft,
Exp => Default_Exp);
Ada.Text_IO.New_Line(OutData);
Ada.Text_IO.Put(OutData, "degree of symmetricness of matrix P(i+1)/ ||P-P'||/||P||: ");
Put(File=> OutData,
Item => DPSym_norm,
Fore => Default_Fore,
Aft => Default_Aft,
Exp => Default_Exp);
Ada.Text_IO.New_Line(OutData);
-- Writes Kal_Iter in Output File
Put(File => OutData, Item => n_n);  -- Windows
Put(File => OutData, Item => n_p);  -- Windows
Ada.Text_IO.New_Line(OutData);
R_Index :=1;
C_Index :=1;
loop
exit when (R_Index > n_n);
C_Index :=1;
loop
exit when (C_Index > n_p);
Number :=Kal_Iter(R_Index, C_Index);
--		Ada.Float_IO.Put(File => OutData, Item => Number,
--			 Fore => Default_Fore,
--			 Aft => Default_Aft,
--			 Exp => Default_Exp);  -- Linux
Put(File => OutData, Item => Number,
Fore => Default_Fore,
Aft => Default_Aft,
Exp => Default_Exp);  -- Windows
C_Index :=C_Index+1;
end loop;
Ada.Text_IO.New_Line(OutData);
R_Index :=R_Index+1;
end loop;


for Row in 1..n_n loop
for Col in 1..n_n loop
P_Iter(Row, Col) :=P_Next(Row, Col);
end loop;
end loop;
Eps_cov :=(others => (others => Zero));
Result_1 := for_mat.MultiplicationXA(X => H_IN,
A => P_iter,
X_row => n_p,
A_row => n_n,
A_col => n_n);   -- Result_1 := H_IN*P_Iter
for Row in 1..n_p loop
for Col in 1..n_n loop
Result_2(Row, Col) :=H_IN(Row, Col);
end loop;
end loop;
A_transpose(Result_2, n_p, n_n);              -- Result_2 := H_IN'
Eps_cov := for_mat.MultiplicationXA(X => Result_1,
A => Result_2,
X_row => n_p,
A_row => n_n,
A_col => n_p);   -- Eps_cov := H_IN*P_Iter*H_IN

Ada.Text_IO.Put("Number of iterations: ");
Put(Item => i_iter);
Ada.Text_IO.New_Line;
end loop;  -- i_iter


---------------------------------
--Step 4: write results
---------------------------------
-- Writes P_Next in Output File
Put(File => OutData, Item => n_n);  -- Windows
Put(File => OutData, Item => n_n);  -- Windows
Ada.Text_IO.New_Line(OutData);
R_Index :=1;
C_Index :=1;
loop
exit when (R_Index > n_n);
C_Index :=1;
loop
exit when (C_Index > n_n);
Number :=P_Next(R_Index, C_Index);
--		Ada.Float_IO.Put(File => OutData, Item => Number,
--			 Fore => Default_Fore,
--			 Aft => Default_Aft,
--			 Exp => Default_Exp);  -- Linux
Put(File => OutData, Item => Number,
Fore => Default_Fore,
Aft => Default_Aft,
Exp => Default_Exp);  -- Windows
C_Index :=C_Index+1;
end loop;
Ada.Text_IO.New_Line(OutData);
R_Index :=R_Index+1;
end loop;
Ada.Text_IO.Close(File => OutData);

Ada.Text_IO.Put("Number of iterations: ");
Put(Item => i_iter);
Ada.Text_IO.New_Line;
Ada.Text_IO.Put("Norm of the Difference of the Matrix P(i+1) and P(i): ");
Put(Item => DP_norm,
Fore => Default_Fore,
Aft => Default_Aft,
Exp => Default_Exp);
Ada.Text_IO.New_Line;


end Kalman_Dig2;

