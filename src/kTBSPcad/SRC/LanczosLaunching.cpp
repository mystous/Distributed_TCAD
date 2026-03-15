/**
	@file		LanczosLaunching.cpp
	@date		10/July/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for matrix debugging
*/
#include "stdafx.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "Global.h"
#include "LanczosLaunching.h"
#include "LanczosMethod.h"
#include "Utility.h"
#include "MPIManager.h"
#include "TimeMeasurement.h"
#include "LanczosResultAudit.h"
#include <algorithm>
#include <mpi.h>
#include "CommandFileParser.h"
#include <omp.h>
#include "XeonPhi_header.h"

extern int phi_tid;

CLanczosLaunching::CLanczosLaunching()
{
}

CLanczosLaunching::~CLanczosLaunching()
{
}

/**
	@param pA: CSR matrix for eigenvalue solving
	@param bShowMsg: Flag for display message
	@param lpParam: Several parameters for Lanczos method setting
	@param bMPI: Applying MPI environment or not
*/
CLanczosMethod::LPEIGENVALUE_RESULT CLanczosLaunching::LaunchingLanczos(CMatrixOperation::CCSR *pA, bool bShowMsg, LPLANCZOS_PARAM lpParam, bool bMPI)
{
	CMatrixOperation::CCSR						*pHamiltonian = pA;
	CMatrixOperation::CCSR						*plocalH = NULL;
	CMatrixOperation::CCSR						*plocalHm1 = NULL;
	CMatrixOperation::CCSR						*plocalHp1 = NULL;
	unsigned int								nRtnCode = CALCULATION_SUCCESS;
	unsigned int								nRepeatCount = 1;
	CLanczosMethod::LPEIGENVALUE_RESULT			lpResult = NULL;
	CLanczosMethod								lanczos;
	char										szMsg[1024];
	double										*pKValue[3] = {NULL, NULL, NULL};
	int											nLBIndex = 0;

	if (bShowMsg)
		CUtility::SetShow(true);

	int							rank;
	int							world_size;

	if (bMPI)
	{
		MPI_Comm_size(MPI_COMM_WORLD, &world_size);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);

		CMPIManager::SetMPIEnviroment(rank, world_size);
		if (!CMPIManager::InitLevel(lpParam->nMPILevel, lpParam->nFindingDegeneratedEVCount))
		{
			SHOW_SIMPLE_MSG("Adjusting MPI level and node count first!\n");
			return lpResult;
		}
		nLBIndex = CMPIManager::InitCommunicationBufferMetric();
		lanczos.SetLBIndex(nLBIndex);
	}

		
	if (CMPIManager::IsRootRank())
	{
#ifdef _WIN32 ///< Remove output directory first
			system("rmdir /s /q result");
#else //WIN32
			system("rm -rf result");
#endif //WIN32

#pragma omp parallel
{
		if(omp_get_num_threads() > 1)
		{
			if(omp_get_thread_num() == 0)
			{
				sprintf(szMsg, "-Run with MPI (%d cores) and OpenMP (%d threads)\n", CMPIManager::GetTotalNodeCount(), omp_get_num_threads());
				CUtility::ShowMsg(szMsg);
			}
		}
		else
		{
			sprintf(szMsg, "-Run with MPI only (%d cores)\n", CMPIManager::GetTotalNodeCount());
			CUtility::ShowMsg(szMsg);
		}
}
	}
			
	if (CMPIManager::GetTotalNodeCount() > 2)
		CMatrixOperation::AllocateLocalCSR(&plocalH, &plocalHm1, &plocalHp1, nLBIndex);
	

#ifndef DISABLE_MPI_ROUTINE
	phi_tid = CMPIManager::GetCurrentRank() % 2;
// FIXME test code
#ifndef _WIN32
	char host_name[256];
	gethostname(host_name, 256);
	printf("-[Host:%s] (MPI:%03d) mapped to (MIC:%03d)\n", host_name, CMPIManager::GetCurrentRank(), phi_tid);
#endif //_WIN32
#else
	phi_tid = 0;
#endif


#ifdef USE_XEONPHI

	double *local_real = NULL;
	double *local_imaginary = NULL;
	unsigned int *local_row = NULL;
	unsigned int *local_col = NULL;
	unsigned int local_size = 0;
	unsigned int local_row_size = 0;
	unsigned int local_col_size = 0;

	local_real = pHamiltonian->m_vectValueRealBuffer.data();
	local_imaginary = pHamiltonian->m_vectValueImaginaryBuffer.data();
	local_row = pHamiltonian->m_vectRow.data();
	local_col = pHamiltonian->m_vectColumn.data();
	local_size = pHamiltonian->GetNoneZeroCount();
	local_row_size = pHamiltonian->m_vectRow.size();
	local_col_size = pHamiltonian->m_vectColumn.size();
#pragma offload_transfer target(mic:phi_tid) \
	nocopy(local_real[0:local_size]      : ALLOC) \
	nocopy(local_imaginary[0:local_size] : ALLOC) \
	nocopy(local_row[0:local_row_size]   : ALLOC) \
	nocopy(local_col[0:local_col_size]   : ALLOC)

#endif // USE_XEONPHI

#ifdef USE_XEONPHI

#pragma offload_transfer target(mic:phi_tid) \
	in(local_real[0:local_size]      : REUSE) \
	in(local_imaginary[0:local_size] : REUSE) \
	in(local_row[0:local_row_size]   : REUSE) \
	in(local_col[0:local_col_size]   : REUSE)

#endif // USE_XEONPHI

	CTimeMeasurement::InitTimer();
	CTimeMeasurement::TotalMeasurementStart();
	///< Launching lanczos method
	lpResult = lanczos.DoLanczosMethod(pHamiltonian,
		lpParam->nLanczosIterationCount,
		lpParam->nCheckEigenvalueInterval,
		lpParam->nFindingEigenValueCount,
		lpParam->fevMin,
		lpParam->fevMax,
		lpParam->fConvergeceCriteria,
		lpParam->bDoSelectiveReorthogonalization,
		lpParam->bCalculateEigenVectors,
		lpParam->bCalculateWaveFunction,
		lpParam->load_in_MIC,
		plocalH,   // ADDED
		plocalHm1, // ADDED
		plocalHp1);// ADDED

	if (CMPIManager::IsMultiLevelMPI())
	{
		lanczos.MergeDegeneratedEigenvalues(lpResult, lpParam->nFindingDegeneratedEVCount, pHamiltonian, plocalH, plocalHm1, plocalHp1);
		if( lpParam->bCalculateWaveFunction )
			lanczos.RecalcuWaveFunction(lpResult);
	}
		
	if( lpParam->bSaveResultToFile )
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("\n-Save result into file\n");
		
		CLanczosMethod::SaveLanczosResult(lpResult, lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, NULL, 0);
	}

	CTimeMeasurement::TotalMeasurementEnd();

	CLanczosMethod::ShowLanczosResult(lpResult, lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, NULL, 0);
	CLanczosMethod::ShowLanczosWorkingTime();

	if (CMPIManager::IsRootRank())
		SHOW_SIMPLE_MSG("\n-Finished Lanczos eigenvalue solver.\n\n");

#ifdef USE_XEONPHI

#pragma offload_transfer target(mic:phi_tid) \
	nocopy(local_real      : FREE) \
	nocopy(local_imaginary : FREE) \
	nocopy(local_row       : FREE) \
	nocopy(local_col       : FREE)

#endif // USE_XEONPHI

	return lpResult;
}
