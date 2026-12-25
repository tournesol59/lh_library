#include "Id05TestData.h"

Id05TestData :: Id05TestData(int na, int dsize, double fvarian, string sfilename) : na(na), size(dsize), varian(fvarian), filename(sfilename)
{
}								    

Id05TestData :: Id05TestData(const &src) : na(src.na), size(src.size), varian(fvarian), filename(src.filename)
{
}

Id05TestData& Id05TestData :: operator=(const &src)
{
}

Id05TestData:: ~Id05TestData()
{
}
