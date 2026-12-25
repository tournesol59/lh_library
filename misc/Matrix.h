#include <iostream>
#include <vector>
#include <sstream>
#include <cassert>
#include <iterator>

using namespace std;

class MatrixA {
    public:
        MatrixA(int nc, int nr, vector<double> values);
	MatrixA(const MatrixA & src);
	MatrixA &operator=(const MatrixA & src);
	~MatrixA();
	virtual void entrevalues();
        double calc_frobenius()
    protected:
        int nc,nr;
	double m_values[4][3];
};

// a derived class with a single modification: the method entrevalues reads a textfile
class MatrixB : MatrixA {
    public:
        MatrixB(int nc, int nr, vector<double> values);
	MatrixB(const MatrixB & src);
	MatrixB &operator=(const MatrixB & src);
	~MatrixB();
	virtual void entrevalues();
	double calc_frobenius();
};
