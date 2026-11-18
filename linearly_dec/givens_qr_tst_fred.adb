-- simple test: read of A matrix from a text file, QR decomposition and export results matrix to a texfile
with Ada.Text_IO; use Ada.Text_IO;
with Givens_QR;
with Ada.Numerics;
with Ada.Numerics.Generic_Elementary_Functions;

procedure Givens_QR_Tst_Fred is
   type Real is digits 15;

   subtype Index is Integer range 1..191;
   
   subtype Row_Index is Index;
   subtype Col_Index is Index;

   Starting_Row : constant Row_Index := Index'First + 0;
   Starting_Col : constant Col_Index := Index'First + 0;
   Final_Row : constant Row_Index := Index'Last- 0;
   Final_Col : constant Col_Index := Index'Last- 0;

   type Matrix is array(Row_Index, Col_Index) of Real;

   --pragma Convention (Fortran, Matrix); --No! This QR prefers Ada convention.

   package math is new Ada.Numerics.Generic_Elementary_Functions (Real);
   use math;

   package QR is new Givens_QR
     (Real     => Real, 
      R_Index  => Index, 
      C_Index  => Index, 
      A_Matrix => Matrix);
   use QR;

   package rio is new Float_IO(Real);
   use rio;

   package iio is new Integer_IO(Integer);
   use iio;

   subtype Real_Extended  is Real;     -- general case, and for best speed
 --type Real_Extended  is digits 18;   -- 18 ok on intel

   Zero : constant Real := +0.0;
   One  : constant Real := +1.0;
   Two  : constant Real := +2.0;
   
  MaxName      : CONSTANT Positive := 80;
  SUBTYPE NameRange IS Positive RANGE 1..MaxName;   
  
  InFileName   : String(NameRange):= (others => '#');
  OutFileName  : String(NameRange):= (others => '#');  
  InNameLength : NameRange;
  OutNameLength: NameRange;
  InData       : Ada.Text_IO.File_Type;
  OutData      : Ada.Text_IO.File_Type;
  
  NextCh       : Character;
  Number       : Real;
  A_IN         : Matrix;
  R_Index, C_Index : Integer;
    
begin
   -- get input file name and open it
  Ada.Text_IO.Put(Item => "Please enter name of file to copy >");
  Ada.Text_IO.Get_Line(Item => InFileName, Last => InNameLength);
--   Ada.Text_IO.Open(File => InData, Mode => Ada.Text_IO.InFile, 
--		   DataName => InFileName(1..InNameLength)); -- Linux
  Ada.Text_IO.Open(File => InData, Mode => Ada.Text_IO.In_File, 
		   Name => InFileName(1..InNameLength));  -- Windows
   -- get output file name and create it
  Ada.Text_IO.Put(Item => "Please enter name of the new file >");
  Ada.Text_IO.Get_Line(Item => OutFileName, Last => OutNameLength);
  Ada.Text_IO.Create(File=>OutData, Mode=>Ada.Text_IO.Out_File, 
                     Name=>OutFileName(1..OutNameLength));
  R_Index:=1;
  C_Index:=1;
  loop
     exit when Ada.Text_IO.End_Of_File(InData);  
     loop 
	exit when Ada.Text_IO.End_Of_Line(InData);
--	Ada.Float_IO.Get(File => InData, Item => Number, Width => 0);	-- Linux
	Get(File => InData, Item => Number, Width => 0);  -- Windows
--	Ada.Float_IO.Put(File => OutData, Item => Number,
--			 Fore => Default_Fore,			 
--			 Aft => Default_Aft,			 
--			 Exp => Default_Exp);  -- Linux
	Put(File => OutData, Item => Number,
			 Fore => Default_Fore,			 
			 Aft => Default_Aft,			 
			 Exp => Default_Exp);	-- Windows
	A_IN(R_Index, C_Index) := Number;	
	C_Index :=C_Index+1;
     end loop;
      Put(Integer'Image(R_Index));
	Put(Item => Number,
			 Fore => Default_Fore,			 
			 Aft => Default_Aft,			 
			 Exp => Default_Exp);	-- Windows
     R_Index :=R_Index+1;
  end loop;
 
  Ada.Text_IO.Close(File => InData);
  Ada.Text_IO.Close(File => OutData);
  
end Givens_QR_Tst_Fred;

  
