#include "Matrix.h"

/**** class MatrixA ****/
MatrixA::MatrixA(int nc, int nr, vector<double> values) : nc(nc), nr(nr)
{
    ///m_values = new double[4][3];
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            m_values[i][j]=values.at(i*nc+j);
	}
    }
}

MatrixA::MatrixA(const MatrixA src) : nc(src.nc), nr(src.nr)
{
    ///m_values = new double[4][3];
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            m_values[i][j]=src.m_values[i][j];
	}
    }
}

MatrixA& MatrixA:: operator=(const MatrixA src) 
{
    nc=src.nc;
    nr=src.nr;
    ///m_values = new double[4][3];
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            m_values[i][j]=src.m_values[i][j];
	}
    }
}
//destructor
MatrixA::~MatrixA() {}

void MatrixA::entrevalues()
{   
    int j=0;
    std::string srow;
    std::stringstream sts;
    std::string its;
    //code snippet args
    char input[];
    const char* delimiter ",";
    cha *token;
    cout << "Enter the number of lines\n";
    cin >> nr;
    cout << "Enter the number of columns\n";
    cin >> nc;
    for (int i=0; i<nr; i++) {
	cout << "Entrez chaque valeur de la ligne un par un\n";
	cin >> srow;
        sts=stringstream(srow);
	// here we copied the code snippet from cppreference, exact
	/*
	j=0;
    	token = std::strtok(input,delimiter);
	while (token) {
           std::cout << std::quoted(token) << "";
	   token = std::strtok(nullptr, delimiter);
	   // add here
	   m_values[i][j]=std::atof(token);
	   j++;
	}
	assert(j == nc);
	cout << std::endl;
	*/
	// here shortcut with sscanf
	j=sccanf("%f %f %f \n", srow, m_values[i][0], m_values[i][1], m_values[i][2]);
	assert(j == nc);
    }
    //display for verification
    cout << "\n Content of the matrix row from input token string\n";
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            cout << m_values[i][j];
	}
	cout << "\n";
    }
}

double MatrixA::calc_frobenius()
{
    entrevalues(); // only to test the virtual methods, btw there is no interest to call entrevalues in frobenius
    double sum=0.0;
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            sum += m_values[i][j]*m_values[i][j];
	}
    }
}

/**** class MatrixB ****/
MatrixB::MatrixB(int nc, int nr, vector<double> values) : MatrixA(nc, nr, values) {
}

MatrixB::MatrixB(const MatrixB & src) : MatrixA(src)
{
}

MatrixB& MatrixB:: operator=(const MatrixB src) 
{
}

//destructor
MatrixB::~MatrixB() {}

void MatrixB::entrevalues() //(int nr, int nc) 
{
   int nr;
   double val; // TBRD
   string Filename("matriceA.txt");
  
   std::ifstream Inpfile(Filename);
   Infile >> nr;
   cout << nr << " lines to read (default 3 columns)" << std::endl;
   std::istream_iterator<double> my_it(Inpfile);
   
   int i=0*nc; int j=0;
   for (; my_it != std::istream_iterator<double>(); my_it++)
   {
	   val=(*my_it);
	   m_values[i][j]=val;
	   j++;
	   if (j==nc) {
	      j=0;
              i++;
	   }
           std::cout << "index: ("<<i<<","<<j<<") " value << "\n"; 
	   // DEBUG
   }
}

double MatrixA::calc_frobenius()
{
    entrevalues(); // only to test the virtual methods, btw there is no interest to call entrevalues in frobenius
    double sum=0.0;
    for (int i=0; i<nr; i++) {
        for (int j=0; j<nc; j++) {
            sum += m_values[i][j]*m_values[i][j];
	}
    }
}

