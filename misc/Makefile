#tip
CC=g++
CANSI=gcc
CXXFLAGS= -g -std=c++11 -Wall -O2
CANSIFLAGS= -Wall -O2
LOADER=g++
LOADOPTS= -g 

#library downloaded from netlib.org: one must link ALL of them
#INCLAPACKE=../../lapack-3.8.0/LAPACKE/include
##TMGLIB=/home/Utilisateur/lapack_inst/libtmglib.a
#LAPACKLIB=../../lapack_inst/liblapack.a
#BLASLIB=../../lapack_inst/librefblas.a
#LAPACKELIB=../../lapack_inst/liblapacke.a

# std C++11 thus
#CINCLUDE=../include/ 
CINCLUDE=./
#../../../Ipopt-3.12.6/include/coin/
LIBS=-lm

OBJ=./Matrix.o \
    ./Id05TestData.o \
    ./idtestdata.o \
    ./TestMatrix.o

Matrix: Matrix.cpp 
	${CC} ${CXXFLAGS} -o Matrix.o -c $< -I${CINCLUDE}
	
TestMatrix: TestMatrix.cpp 
	${CC} ${CXXFLAGS} -o TestMatrix.o -c $< -I${CINCLUDE}

Id05TestData: Id05TestData.cpp
	${CC} ${CXXFLAGS} -o Id05TestData.o -c $< -I${CINCLUDE}

idtestdata: identestdata.cpp
	${CANSI} ${CFLAGS} -o idtestdata -c $< -I${CINCLUDE}

#main no ref to std=c++11 !
main: ${OBJ}
	${LOADER} ${LOADOPTS} -o test_matrix -I${CINCLUDE} ${OBJ} ${LIBS}

clean:
	rm -rf ../tutorial_cpp_first/*.o test_relsq.exe
