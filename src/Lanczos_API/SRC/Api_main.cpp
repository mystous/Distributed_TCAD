#include "Global.h"
#include "Utility.h"
//#include "TBMS_Solver.h"
#include "MPIManager.h"
#include "LanczosLaunching.h"
#include "MatrixOperation.h"
#include <mpi.h>
#include "csr_double.hpp"

#include <stdlib.h>

#include "XeonPhi_header.h"

#ifdef _ENABLE_PAPI
int papi_event_set;
#endif

int phi_tid = 0;

bool getBoolean(char *pszString)
{
	if( !strcmp(pszString, "true") )
		return true;
	else
		return false;
}

int main(int argc, char *argv[])
{
#ifdef _ENABLE_PAPI
	PAPI_library_init(PAPI_VER_CURRENT);
	papi_event_set = PAPI_NULL;
	PAPI_create_eventset(&papi_event_set);
	PAPI_add_event(papi_event_set, PAPI_L2_TCA);
	PAPI_add_event(papi_event_set, PAPI_L2_TCM);
	PAPI_add_event(papi_event_set, PAPI_L3_TCA);
	PAPI_add_event(papi_event_set, PAPI_L3_TCM);
#endif

	try{
		
		
		///// For API Test code
		int DIM = 100; 		//glbal size
		int nnz = 0;
		unsigned int *row_ptr, *col_ind;
		int localfirst, mysize, count;
		int localend, globalsize, globalnnz, row_ptr_ind;
		int globalrank, globalncpus, groupid;
		int localrank, localncpus;
		double *nzero;	
		CSRDouble *matrix;
		char *myfilename;

		/// For API - Start
		CMatrixOperation::CCSR					AMatrix;
		CLanczosLaunching::LANCZOS_PARAM		param;
		CLanczosMethod::LPEIGENVALUE_RESULT		lpResult = NULL;
		/// For API - End

		param.bCalculateEigenVectors = false;
		param.bCalculateWaveFunction = false;
		param.bDoSelectiveReorthogonalization = false;
		param.bSaveResultToFile = true;
		param.fConvergeceCriteria = 1e-8;
		param.fevMax = 1.2;
		param.fevMin = 0.7;
		param.nCheckEigenvalueInterval = 100;
		param.nMPILevel = 1;
		param.nFindingDegeneratedEVCount = 1;
		param.nFindingEigenValueCount = 5;
		param.nLanczosIterationCount = 2000;
		param.load_in_MIC = 0;

		MPI_Init(NULL, NULL);
		MPI_Comm_rank(MPI_COMM_WORLD, &globalrank);
		MPI_Comm_size(MPI_COMM_WORLD, &globalncpus);

		localncpus = globalncpus/param.nFindingDegeneratedEVCount;
		localrank = globalrank%localncpus;
		groupid = globalrank/localncpus;

		localfirst = DIM * localrank/localncpus + 1;
		localend = DIM * (localrank+1)/localncpus;

		nnz = 0;
		mysize = localend - localfirst + 1; // rowÀÇ °³¼ö
		MPI_Allreduce(&mysize, &globalsize, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

		row_ptr = new unsigned int[mysize+1];
		for(int myrowindex=localfirst; myrowindex<localfirst+mysize; myrowindex++)
		{
			if(myrowindex==1 || myrowindex==DIM) 
				nnz = nnz+2;
			else
				nnz = nnz+3;
		}


		col_ind = new unsigned int[nnz];
		nzero = new double[nnz]; 		 
		count = 0;
		row_ptr_ind = 0;

		for(int myrowindex=localfirst; myrowindex<localfirst+mysize; myrowindex++)
		{
			row_ptr[row_ptr_ind++] = count+1;

			if(myrowindex==1)
			{
				nzero[count] = 2.0; col_ind[count++] = myrowindex;
				nzero[count] = -1.0; col_ind[count++] = myrowindex+1;
			}
			else if(myrowindex==DIM)
			{
				nzero[count] = -1.0; col_ind[count++] = myrowindex-1;
				nzero[count] = 2.0; col_ind[count++] = myrowindex;
			}
			else
			{
				nzero[count] = -1.0; col_ind[count++] = myrowindex-1;
				nzero[count] = 2.0; col_ind[count++] = myrowindex;
				nzero[count] = -1.0; col_ind[count++] = myrowindex+1;
			}
		}

		row_ptr[row_ptr_ind] = count+1; 

		

		AMatrix.ConvertDoubleArray(row_ptr, col_ind, nzero, NULL, nnz, mysize, globalsize, localfirst, false);

		/// For API - Start
		CMPIManager::SetMPIEnviroment(globalrank, globalncpus);
		CMPIManager::LoadBlancing(mysize);

		

		/*//- For fast check condition with
		For DIM: 100
		fevMax: 1.2, fevMin: 0.7, Interval: 100, FindingEV: 5, Max Iteration: 2,000

		For DIM: 1,000
		fevMax: 1.1, fevMin: 0.89, Interval: 100, FindingEV: 5, Max Iteration: 2,000

		For DIM: 10,000
		fevMax: 1.1, fevMin: 0.89, Interval: 5000, FindingEV: 5, Max Iteration: 10,000
		//*/

		lpResult = CLanczosLaunching::LaunchingLanczos(&AMatrix, true, &param, true);

		/// For saving memory make comment from this comment to 'delete matrix;'
		if( 0 == groupid )
		{
			
			matrix = new CSRDouble(row_ptr, col_ind, nzero, globalsize, mysize, nnz, localfirst);
			char filename[256];
			sprintf(filename,"./result/D%06d_mymatrix_rank%03d.dat", DIM, localrank);
			matrix->dumpCSR(filename);
			delete matrix;
		}
		/// For saving memory make comment from 'matrix = new ...' to this line


		delete [] row_ptr;
		delete [] col_ind;
		delete [] nzero;

		CLanczosMethod::ReleaseResult(lpResult, true);
		AMatrix.Finalize();
		/// For API - End


		MPI_Finalize();
	}
	catch (unsigned long dwError)
	{
		switch (dwError)
		{
		case ERROR_MALLOC:
			if( CMPIManager::IsRootRank() )
				CUtility::ShowMsg("Can't alloc memory!\n");
			break;
		case ERROR_OUT_OF_RANGE:
			if( CMPIManager::IsRootRank() )
				CUtility::ShowMsg("Row or Column index going out of range!\n");
			break;
		}
	}
	catch (...)
	{
	}

	return 0;
}
