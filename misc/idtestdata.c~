#include "idtestdata.h"

    int import_frombat(const char* filename, int sizemx, IDTestData_C *dataref_s)
{
    int is_ok=0;
    IDTestData_C datarec = (IDTestData_C *) malloc(1*sizeof(IDTestData_C));
    datarec.id=1; //default, not managed yet
    datarec.size = sizemx;
    datarec.na = 3;  //default
    datarec.data = (double*) malloc(sizemx*sizeof(double));
    datarec.values = (double*) malloc(3*sizeof(double)); //default
    double field0[2];
   
    int count=0;
    
    FILE *fp = FOPEN(filename, "r");

    char buf[256];
    while (count <sizemx) || (fgets(buf, sizeof buf, fp) != NULL) {
        sscanf("%f %f \n", buf, field0[0], field0[1]);
        count++;
    }
    if (count==sizemx) {
       printf("record limit number of lines reached\n");
       is_ok=1;
    }
    if (feof(fp)) {
       printf("End of file reached");
       is_ok=1;
    }
   return is_ok;
}
