
-----------------------------------------------------------------------
-- package body Jacobi_Eigen, Jacobi iterative eigen-decomposition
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

with Ada.numerics.Generic_Elementary_Functions;
package body Jacobi_Eigen is

  package Maths is new Ada.numerics.Generic_Elementary_Functions(Real);
  use Maths;

  -------------------------------------------
  -- Neg_1_plus_Reciprocal_Sqrt_1_plus_Arg --
  -------------------------------------------

  -- Useful when x is near 0. Doesn't matter much
  -- in IEEE floating pt.
  --
  -- -1 + Sqrt(1/(1+x)) = -x/(1+x+Sqrt(1+x))

  function Neg_1_plus_Reciprocal_Sqrt_1_plus_Arg (X : Real)
     return Real
  is
  begin
     return -X / (One + X + Sqrt(One + X));
  end Neg_1_plus_Reciprocal_Sqrt_1_plus_Arg;

  -----------------------------------
  -- Neg_1_plus_Sqrt_of_1_plus_Arg --
  -----------------------------------

  -- Useful when x is near 0. Doesn't matter much
  -- in IEEE foating pt.
  --
  -- -1 + Sqrt(1+x) = x/(1+Sqrt(1+x))

  function Neg_1_plus_Sqrt_of_1_plus_Arg (X : Real)
     return Real
  is
  begin
     return X / (One + Sqrt(One + X));
  end Neg_1_plus_Sqrt_of_1_plus_Arg;

  pragma Inline (Neg_1_plus_Sqrt_of_1_plus_Arg);

  ---------------------------------
  -- Get_Jacobi_Rotation_Factors --
  ---------------------------------

  --  all underflows are OK here.
  --  no   overflows are OK here.

  procedure Get_Jacobi_Rotation_Factors
    (P, Q    : in    Real;
     s       :    out Real;
     tau     :    out Real;
     Delta_D :    out Real)
  is
     t, Gamma, Alpha, A, B : Real;          -- t is Q / P
  begin
     s       := Zero;
     tau     := Zero;
     Delta_D := Zero;

     if  Abs (P) < Min_Allowed_Real then
       return; -- the above vals of s, tau, ... are as good as any.
     end if;

     if  Abs (Q) > Abs (P) then

        -- Abs (P) > 0 (tested before arrival also), which implies Abs (Q) > 0.

        t     := P / Q;
      --Gamma := t / (One + Sqrt (One + t*t));
        --  We use this below, with:
	--     1 + Sqrt (One + t*t) = 2 + (-1 + Sqrt (One + t*t)).

        Alpha := Half * Neg_1_plus_Sqrt_of_1_plus_Arg (t*t);
        A     := Half * t;
        B     := One + Alpha;
        Gamma := A / B;
        --  Underflow OK; overflow not.

     else       -- if Abs (P) >= Abs (Q) then

        t     := Q / P;

      --Gamma := One / (Abs (t) + Sqrt (One + t*t));
      --Gamma := One / (One + (Abs (t) + Neg_1_plus_Sqrt_of_1_plus_Arg (t*t)));
        --  Used below. Sums small terms 1st. Small but perceptable benefit.

	Alpha := Abs (t) + Neg_1_plus_Sqrt_of_1_plus_Arg (t*t);
	A     := One;
	B     := One + Alpha;
        Gamma := A / B;
        if t < Zero then Gamma := -Gamma; end if;
        --  Underflow OK; overflow not.

     end if;

     declare
        c     : Real;
     begin
      --c       := Sqrt((B*B) / (B*B + A*A));                 -- Cosine
      --s       := Sqrt((A*A) / (B*B + A*A));                 -- Sine
      --c       := Sqrt (One      / (One + Gamma**2));        -- Cosine (vgd)
      --s       := Sqrt (Gamma**2 / (One + Gamma**2));        -- Sine   (vgd)

        c       := Sqrt (B / (One + (Alpha + Abs(A*Gamma)))); -- Cosine (vgd)
        s       := c * Gamma;                                 -- Sine   (vgd)

        tau     := s / (One + c);                       -- -cos_minus_1_over_sin
        Delta_D := P * Gamma;
     end;

  end Get_Jacobi_Rotation_Factors;

  ---------------------
  -- Eigen_Decompose --
  ---------------------

  procedure Eigen_Decompose
    (A                      : in out Matrix;
     Q_tr                   :    out Matrix;
     Eigenvals              :    out Col_Vector;
     No_of_Sweeps_Performed :    out Natural;
     Total_No_of_Rotations  :    out Natural;
     Start_Col              : in     Index   := Index'First;
     Final_Col              : in     Index   := Index'Last;
     Eigenvectors_Desired   : in     Boolean := False)
  is
     D  : Col_Vector renames Eigenvals;
     Z, B  : Col_Vector;

     Max_Allowed_No_of_Sweeps : constant Positive := 256; -- badly scaled need lots
     No_of_Preliminary_Sweeps : constant Positive := 14;  -- use 14; don't change.

     subtype Sweep_Range is Positive range 1 .. Max_Allowed_No_of_Sweeps;

     Reciprocal_Epsilon  : constant Real := One / (Real'Epsilon * Two**(-3));
     -- Bst stnd setting for accuracy seems to be about:  Real'Epsilon * Two**(-3).
     -- Matrices with clustered eigvals seem to need the more accurate setting (3).
     -- Usually, Real'Epsilon := 2.0**(-50) for 15 digit Reals.

     Matrix_Size : constant Real := Real (Final_Col) - Real (Start_Col) + One;
     No_of_Off_Diag_Elements : constant Real := Half*Matrix_Size*(Matrix_Size-One);
     Exp : Integer;
     Factor : Real;

     s, g, h, tau : Real;   -- Rutishauser variable names.
     Q, Delta_D   : Real;
     Sum, Mean_Off_Diagonal_Element_Size, Threshold : Real;
     Pivot : Real;

  begin

     -- Initialize all out parameters. D renames Eigenvals.
     -- Q_tr starts as Identity; is rotated into set of Eigenvectors of A.

     Q_tr := (others => (others => Zero));
     for j in Index loop
        Q_tr(j,j) := One;
     end loop;

     Z := (others => Zero);
     B := (others => Zero);
     D := (others => Zero);
     for j in Start_Col .. Final_Col loop  -- assume A not all init
       D(j) := A(j,j);
       B(j) := A(j,j);
     end loop;

     No_of_Sweeps_Performed := 0;
     Total_No_of_Rotations  := 0;

     if Matrix_Size <= One then  return;  end if; -- right answer for Size=1.


     Sweep_Upper_Triangle:
     for Sweep_id in Sweep_Range loop

        No_of_Sweeps_Performed := Sweep_id - Sweep_Range'First;

        Sum := Zero;
        for N in Start_Col .. Final_Col-1 loop    --sum off-diagonal elements
        for I in N+1 .. Final_Col loop
           Sum := Sum + Abs (A(N,I));
        end loop;
        end loop;
        Mean_Off_Diagonal_Element_Size := Sum / No_of_Off_Diag_Elements;


        exit Sweep_Upper_Triangle when Mean_Off_Diagonal_Element_Size < Min_Allowed_Real;


        --  Program does Threshold pivoting.
        --
        --  If a Pivot (an off-diagonal matrix element) satisfies
        --  Abs (Pivot) > Threshold, then do a Jacobi rotation to zero it out.
        --
        --  Next calculate size of Threshold:

        if Sweep_id > No_of_Preliminary_Sweeps then
           Threshold := Zero;
        elsif Standard_Threshold_Policy then
           Threshold := One * Mean_Off_Diagonal_Element_Size;
           --  On average, fewer overall rotations done here, at slight
           --  expense of accuracy.
        else
           Exp       := 11 - Sweep_id;
           Factor    := One + (+1.666)**Exp;
           Threshold := Factor * Mean_Off_Diagonal_Element_Size;
           --  The big Threshold here helps with badly scaled matrices.
           --  May improve accuracy a bit if scaling is bad. Policy
           --  here is closer to that of the original Jacobi, which
           --  always rotates away the largest Pivots 1st.
        end if;

        Pivots_Row_id: for N in Start_Col .. Final_Col-1 loop
        Pivots_Col_id: for I in       N+1 .. Final_Col   loop

           Pivot := A(N,I);

           --  Have to zero-out sufficiently small A(I,N) to get convergence,
           --  ie, to get  Mean_Off_Diagonal_Element_Size -> 0.0. The test is:
           --
           --  A(I,N) / Epsilon <= Abs D(I) and A(I,N) / Epsilon <= Abs D(N).

           if (Sweep_id          > No_of_Preliminary_Sweeps) and then
              (Abs (Pivot) * Reciprocal_Epsilon <= Abs D(N)) and then
              (Abs (Pivot) * Reciprocal_Epsilon <= Abs D(I))     then

              A(N,I) := Zero;

           elsif Abs (Pivot) > Threshold then

              Q := Half * (D(I) - D(N));

              Get_Jacobi_Rotation_Factors (Pivot, Q, s, tau, Delta_D);

              D(N) := D(N) - Delta_D;  -- Locally D is only used for threshold test.
              D(I) := D(I) + Delta_D;
              Z(N) := Z(N) - Delta_D;  -- Z is reinitialized to 0 each sweep, so
              Z(I) := Z(I) + Delta_D;  -- it sums the small d's 1st. Helps a tad.

              A(N,I) := Zero;

              for j in Start_Col .. N-1 loop
                 g := A(j,N);
                 h := A(j,I);
                 A(j,N) := g-s*(h+g*tau);
                 A(j,I) := h+s*(g-h*tau);
              end loop;
              for j in N+1 .. I-1 loop
                 g := A(N,j);
                 h := A(j,I);
                 A(N,j) := g-s*(h+g*tau);
                 A(j,I) := h+s*(g-h*tau);
              end loop;
              for j in I+1 .. Final_Col loop
                 g := A(N,j);
                 h := A(I,j);
                 A(N,j) := g-s*(h+g*tau);
                 A(I,j) := h+s*(g-h*tau);
              end loop;

              if Eigenvectors_Desired then
              for j in Start_Col .. Final_Col loop
                 g := Q_tr(N,j);
                 h := Q_tr(I,j);
                 Q_tr(N,j) := g-s*(h+g*tau);
                 Q_tr(I,j) := h+s*(g-h*tau);
              end loop;
              end if;

              Total_No_of_Rotations := Total_No_of_Rotations + 1;

           end if; -- if (Sweep_id > No_of_Preliminary_Sweeps)

        end loop Pivots_Col_id;
        end loop Pivots_Row_id;

        for j in Start_Col .. Final_Col loop  -- assume A not all initialized
           B(j) := B(j) + Z(j);
           D(j) := B(j);
           Z(j) := Zero;
        end loop;

     end loop Sweep_Upper_Triangle;

  end Eigen_Decompose;

  ---------------
  -- Sort_Eigs --
  ---------------

  procedure Sort_Eigs
    (Eigenvals         : in out Col_Vector;
     Q_tr              : in out Matrix;             -- rows  are the eigvectors
     Start_Col         : in     Index   := Index'First;
     Final_Col         : in     Index   := Index'Last;
     Sort_Eigvecs_Also : in     Boolean := False)
  is
     Max_Eig, tmp : Real;
     Max_id  : Index;
  begin
     if Start_Col < Final_Col then
     for i in Start_Col .. Final_Col-1 loop

        Max_Eig := Eigenvals(i);   Max_id := i;

        for j in i+1 .. Final_Col loop
           if Eigenvals(j) > Max_Eig then
              Max_Eig := Eigenvals(j);   Max_id := j;
           end if;
        end loop;

        tmp               := Eigenvals(i);
        Eigenvals(i)      := Max_Eig;
        Eigenvals(Max_id) := tmp;

        -- swap rows of Q_tr:

        if Sort_Eigvecs_Also then
        for k in Start_Col .. Final_Col loop
           tmp            := Q_tr(i,k);
           Q_tr(i,k)      := Q_tr(Max_id,k);
           Q_tr(Max_id,k) := tmp;
        end loop;
        end if;

     end loop;
     end if;

  end Sort_Eigs;

end Jacobi_Eigen;

