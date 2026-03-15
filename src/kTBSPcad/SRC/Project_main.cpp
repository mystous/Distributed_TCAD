#include "Global.h"
#include "Utility.h"
#include "TBMS_Solver.h"
#include "MPIManager.h"
#include "LanczosLaunching.h"
#include "MatrixOperation.h"
#include <mpi.h>
#include "csr_double.hpp"
#include "Solver.h"
#include "SPLoop.h"
#include "GlobalFunction.h"

#include <stdlib.h>

#include "XeonPhi_header.h"

#ifdef _ENABLE_PAPI
int papi_event_set;
#endif

bool getBoolean(char *pszString)
{
	if( !strcmp(pszString, "true") )
		return true;
	else
		return false;
}

unsigned int SPLoopMain(char *pszCommandFileName)
{
	CSPLoop										SP;
	CCommandFileParser::LPINPUT_CMD_PARAM		lpParam = NULL;
	unsigned int								nRtnCode = CALCULATION_SUCCESS;
	bool										bMPI = true, bRemovePrevResult = true;
	char										szMsg[1024];

	lpParam = InitEnvironment(pszCommandFileName, true, true, nRtnCode);
	if( CALCULATION_SUCCESS != nRtnCode )
	{
		FREE_MEM(lpParam);
		return nRtnCode;
	}

	SP.SetParam(lpParam);
	SP.Prepare();
	nRtnCode = SP.ConstructionGeometric();
	if( CALCULATION_SUCCESS != nRtnCode )
	{
		FREE_MEM(lpParam);
		return nRtnCode;
	}

	SP.BuildHamiltonian();
	SP.executeSPLoop();
	SP.Finalize();

	FREE_MEM(lpParam);
	if (bMPI)
	{
		CMPIManager::FinalizeManager();
		MPI_Finalize();
	}

	return nRtnCode;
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
		/// For TBMS Solver Only one line is needed
		if( argc > 2 )
		{
			if(!strcmp("elec", argv[1]))
				CTBMS_Solver::Launching_TBMS_Solver(argv[2], true, true);
			else if(!strcmp("SP", argv[1]))
				SPLoopMain(argv[2]);
			else if(!strcmp("poisson", argv[1]))
				Solver::Launching_PE_Solver(argv[2], true, true);
		}
		else
			SPLoopMain(argv[1]);
		//PE_Solver::Launching_PE_Solver(argv[1], true, true);
		
		
		///// For API Test code
		//int DIM = 100; 		//glbal size
		//int nnz = 0;
		//unsigned int *row_ptr, *col_ind;
		//int localfirst, mysize, count;
		//int localend, globalsize, globalnnz, row_ptr_ind;
		//int myrank, ncpus;
		//double *nzero;	
		//CSRDouble *matrix;
		//char *myfilename;

		///// For API - Start
		//CMatrixOperation::CCSR				AMatrix;
		//CLanczosLaunching::LANCZOS_PARAM		param;
		//CLanczosMethod::LPEIGENVALUE_RESULT	lpResult = NULL;
		///// For API - End


		//MPI_Init(NULL, NULL);
		//MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
		//MPI_Comm_size(MPI_COMM_WORLD, &ncpus);

		//localfirst = DIM * myrank/ncpus + 1;
		//localend = DIM * (myrank+1)/ncpus;

		//nnz = 0;
		//mysize = localend - localfirst + 1; // rowÀÇ °³¼ö
		//MPI_Allreduce(&mysize, &globalsize, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

		//row_ptr = new unsigned int[mysize+1];
		//for(int myrowindex=localfirst; myrowindex<localfirst+mysize; myrowindex++)
		//{
		//	if(myrowindex==1 || myrowindex==DIM) 
		//		nnz = nnz+2;
		//	else
		//		nnz = nnz+3;
		//}


		//col_ind = new unsigned int[nnz];
		//nzero = new double[nnz]; 		 
		//count = 0;
		//row_ptr_ind = 0;

		//for(int myrowindex=localfirst; myrowindex<localfirst+mysize; myrowindex++)
		//{
		//	row_ptr[row_ptr_ind++] = count+1;

		//	if(myrowindex==1)
		//	{
		//		nzero[count] = 2.0; col_ind[count++] = myrowindex;
		//		nzero[count] = -1.0; col_ind[count++] = myrowindex+1;
		//	}
		//	else if(myrowindex==DIM)
		//	{
		//		nzero[count] = -1.0; col_ind[count++] = myrowindex-1;
		//		nzero[count] = 2.0; col_ind[count++] = myrowindex;
		//	}
		//	else
		//	{
		//		nzero[count] = -1.0; col_ind[count++] = myrowindex-1;
		//		nzero[count] = 2.0; col_ind[count++] = myrowindex;
		//		nzero[count] = -1.0; col_ind[count++] = myrowindex+1;
		//	}
		//}

		//row_ptr[row_ptr_ind] = count+1; 

		///// For saving memory make comment from this comment to 'delete matrix;'
		//matrix = new CSRDouble(row_ptr, col_ind, nzero, globalsize, mysize, nnz, localfirst);
		//char filename[256];
		//sprintf(filename,"./D%06d_mymatrix_rank%03d.dat", DIM, myrank);
		//matrix->dumpCSR(filename);
		//delete matrix;
		///// For saving memory make comment from 'matrix = new ...' to this line

		//AMatrix.ConvertDoubleArray(row_ptr, col_ind, nzero, NULL, nnz, mysize, globalsize, localfirst, false);

		//delete [] row_ptr;
		//delete [] col_ind;
		//delete [] nzero;

		///// For API - Start
		//CMPIManager::SetMPIEnviroment(myrank, ncpus);
		//CMPIManager::LoadBlancing(mysize);

		//param.bCalculateEigenVectors = false;
		//param.bCalculateWaveFunction = false;
		//param.bDoSelectiveReorthogonalization = false;
		//param.bSaveResultToFile = true;
		//param.fConvergeceCriteria = 1e-8;
		//param.fevMax = 1.2;
		//param.fevMin = 0.7;
		//param.nCheckEigenvalueInterval = 100;
		//param.nMPILevel = 1;
		//param.nFindingDegeneratedEVCount = 1;
		//param.nFindingEigenValueCount = 5;
		//param.nLanczosIterationCount = 2000;

		///*//- For fast check condition with
		//For DIM: 100
		//fevMax: 1.2, fevMin: 0.7, Interval: 100, FindingEV: 5, Max Iteration: 2,000

		//For DIM: 1,000
		//fevMax: 1.1, fevMin: 0.89, Interval: 100, FindingEV: 5, Max Iteration: 2,000

		//For DIM: 10,000
		//fevMax: 1.1, fevMin: 0.89, Interval: 5000, FindingEV: 5, Max Iteration: 10,000
		////*/

		//lpResult = CLanczosLaunching::LaunchingLanczos(&AMatrix, true, &param, true);

		//CLanczosMethod::ReleaseResult(lpResult, true);
		//AMatrix.Finalize();
		///// For API - End


		//MPI_Finalize();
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
