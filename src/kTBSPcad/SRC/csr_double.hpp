#ifndef _CSR_DOUBLE_HPP_
#define _CSR_DOUBLE_HPP_

#include <stdio.h>

#ifdef USE_MPI
#include <mpi.h>
#endif

class CSRDouble
{
public:
    CSRDouble(unsigned int*, unsigned int*, double*, int, int, int, int);
    ~CSRDouble();

    void dumpCSR(char *);

    int globalSize;
    int localSize;
    int localfirstrow;
    int Nnnz;
    unsigned int *index_i;
    unsigned int *index_j;
    double* nnz;
    int findx;

private:

};
#endif
