#include "Matrix.h"

using namespace std;

int main() {

    vector<double> arrvec3;
    for (int i=0; i<4; i++) {
        for (int j=0; j<3; j++) {
            arrvec3.push_back(0.0);
        }
    }
    MatrixA matA(4,3,arrvec3);

    arrvec3.at(0)=1.0; arrvec3.at(3)=1.0; arrvec3.at(6)=1.0;
    MatrixB matB(4,3,arrvec3);

    matA.entrevalues(); // input from user command

    matB.entrevalues(); // input from file
    return 0;
}
