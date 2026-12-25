#include <iostream>
#include <vector>

extern "C" {
#include "idtestdata.h"
    int import_frombat(const char* filename, int sizemx, IDTestData_C *dataref_s);
}

using namespace std;

class Id05TestData {
    public:
        Id05TestData(int na, int dsize, double fvarian, string sfilename);
        Id05TestData(const & src);
        Id05TestData operator &=(const & src);
	~Id05TestData();
        void import();
        void calc();
   
    protected:
	string filename;
        int size;
        int na;
	double varian;
        vector<double> m_data; 
        vector<double> m_values;
};
