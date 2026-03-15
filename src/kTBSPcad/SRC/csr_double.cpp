#include "csr_double.hpp"
/************************************************************************************************/

CSRDouble::CSRDouble(unsigned int *CSR_rowPtr, unsigned int *CSR_colIndex, double* CSR_nnz, int CSR_globalNgrid, int CSR_localNgrid, int CSR_Nnonzero, int CSR_localFirstrow)
{
    globalSize    = CSR_globalNgrid;
    localSize     = CSR_localNgrid; 
    Nnnz          = CSR_Nnonzero;
    localfirstrow = CSR_localFirstrow; 
    index_i       = CSR_rowPtr;
    index_j       = CSR_colIndex;
    nnz           = CSR_nnz;
    findx         = 1;
}

/************************************************************************************************/

/************************************************************************************************/

CSRDouble::~CSRDouble()
{
    //delete [] index_i;
    //delete [] index_j;
    //delete [] nnz;
}

void CSRDouble::dumpCSR(char *filename) 
{
    FILE *CSR_file;
    //char dump_csr_filename[255];
    int i, j, rowIndex, colIndex;
    
    //sprintf(dump_csr_filename,"%s_CSR_%d.dat",filename,mpi_my_id);
    //printf("[CSR:%d] Dumping CSR data to %s ...\n",mpi_my_id,dump_csr_filename);
    //CSR_file=fopen(dump_csr_filename,"w");
    CSR_file=fopen(filename,"w");
    //int count = 0;
    for(i=0;i<localSize;i++) 
    {
        rowIndex = localfirstrow + i;
        int startIndex = index_i[i] - 1;
        int endIndex = index_i[i+1] - 1;

        //count = count + (endIndex-startIndex);
        //printf("[DEBUG] startIndex = %d, endIndex = %d, rowIndex = %d\n", startIndex, endIndex, rowIndex);
        for (j=startIndex; j<endIndex; j++) 
        {
            colIndex = index_j[j];
            fprintf(CSR_file,"%d %d %.1f\n", rowIndex, colIndex, nnz[j]);
        }
    }

    //printf("[CSR:%d] total NNZ = %d\n", mpi_my_id, count);
    fclose(CSR_file);
}
/************************************************************************************************/

