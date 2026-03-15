///< For Solution
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <mpi.h>
#include <omp.h>

#include "Global.h"
#include "Utility.h"
#include "MPIManager.h"
#include "CommandFileParser.h"
#include "MPIManager.h"

CCommandFileParser::LPINPUT_CMD_PARAM InitEnvironment(char *pszCommandFileName, bool bMPI, bool bRemovePrevResult, unsigned int &nRtnCode)
{
	CCommandFileParser::LPINPUT_CMD_PARAM					lpParam = NULL;
	char													szMsg[1024];
	
	
	CUtility::SetShow(true);
	lpParam = CCommandFileParser::ParsingInputCommand(pszCommandFileName); ///< Parsing command file
	if (NULL == lpParam)
	{
		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "Terminated program. '%s' file doesn't existed\n", pszCommandFileName);
			CUtility::ShowMsg(szMsg);
		}
		nRtnCode = CAN_NOT_FIND_COMMAND_FILE;
		return lpParam;
	}
	if (!CLanczosMethod::CheckingCalculationCondition(lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, lpParam->nFindingDegeneratedEVCount))
	{
		SHOW_SIMPLE_MSG("Adjusting input parameter first!\n");
		nRtnCode = NEED_TO_ADJUST_MPI_CONFIG;
		return lpParam;
	}

	if( !CMPIManager::InitMPIEnv(bMPI, lpParam)) ///< Initialization of MPI environment
	{
		SHOW_SIMPLE_MSG("Adjusting MPI level and node count first!\n");
		nRtnCode = NEED_TO_ADJUST_MPI_CONFIG;
		return lpParam;
	}

	if (CMPIManager::IsRootRank())
	{
		if (bRemovePrevResult)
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

		sprintf(szMsg, "-Command file: %s\n-Direction: [%03d], Periodic condition [%d %d %d]\n", pszCommandFileName, lpParam->nDirectionSingle, lpParam->bConsiderBoundaryCondition[0] ? 1 : 0, lpParam->bConsiderBoundaryCondition[1] ? 1 : 0, lpParam->bConsiderBoundaryCondition[2] ? 1 : 0);
		CUtility::ShowMsg(szMsg);
		CUtility::ShowMsg("-Start Building Geometric construction\n");
	}

	nRtnCode = CALCULATION_SUCCESS;
	return lpParam;
}