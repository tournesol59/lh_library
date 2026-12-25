#include "Id05TestData.h"

using namespace std;
int main(int argc, char **argv) {

    string filename = "input.bat";
    Id05TestData cnTestData(3, 50, filename);
    cnTestData.import();    

    return 0;
}


