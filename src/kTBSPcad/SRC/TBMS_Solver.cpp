/**
	@file		TBMS_Solaver.cpp
	@date		10/Jan/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Launching calculation module
*/
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <mpi.h>
#include <omp.h>

#include "Global.h"
#include "LanczosMethod.h"
#include "Utility.h"
#include "MPIManager.h"
#include "TimeMeasurement.h"
#include "LanczosResultAudit.h"
#include "CommandFileParser.h"
#include "GeometricAtom.h"
#include "GeometricAtomFactory.h"
#include "MPIManager.h"
#include "TBMS_Solver.h"
#include "HamiltonianBuilder.h"

#include "XeonPhi_header.h"
#ifndef _WIN32
#include <unistd.h>
#endif // _WIN32
int phi_tid = 0;



/**
	@param lpResult: CSR class that include Hamiltonian:
	@param lpParam: Strcuture that include options parameter for program launching
	@param pKValue: K values
	@param lpMapInfo: Structure that include atom map 
	@param pGeometricShape: Class that include shape information
	@param bMPI: Running with MPI enviroment or not
*/
void CTBMS_Solver::FinalEvn(CMatrixOperation::CCSR *lpResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, double *pKValue[3], NEIGHBOR_MAP_INFO *lpMapInfo, CGeometricShape *pGeometricShape, bool bMPI)
{
	int						i;

	if (NULL != lpResult)
		CMatrixOperation::FreeCSR(lpResult);

	CGeometricShape::FreeMapInfo(lpMapInfo);
	FREE_MEM(lpParam);
	for (i = 0; i < 3; ++i)
		FREE_MEM(pKValue[i]);

	if (bMPI)
	{
		CMPIManager::FinalizeManager();
		MPI_Finalize();
	}
}

/**
	@param nRtn[out]: Operation result
	@param lpMapInfo: Structure that include atom map 
	@param lpParam: Strcuture that include options parameter for program launching
	@param pGeometricShape: Class that include shape information
	@param bMPI: Running with MPI enviroment or not
*/
CMatrixOperation::CCSR* CTBMS_Solver::AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI, int &nLBIndex)
{
	unsigned int					nRowCount, nColumnCount;
	CMatrixOperation::CCSR			*pResult = NULL;

	pResult = new CMatrixOperation::CCSR();
	if (NULL == pResult)
		throw ERROR_MALLOC;

	nRowCount = (unsigned int)lpMapInfo->fItemCount * 10;
	nColumnCount = (unsigned int)lpMapInfo->fItemCount * 10;
	
	if (bMPI)
	{
		nColumnCount = (unsigned int)pGeometricShape->GetTotalAtomCount() * 10;
		CMPIManager::LoadBlancing(nRowCount);
		nLBIndex = CMPIManager::InitCommunicationBufferMetric();
	}

	lpParam->nMatrixDemension = nColumnCount;
		
	pResult->SetRowCount(nRowCount);
	pResult->SetColumnCount(nColumnCount);
	pResult->BuildDataBuffer();
	pResult->SetFirstRowIndex(pGeometricShape->GetAtomStartID()*10);

	return pResult;
}

/**
	@param pszInputCommnadFileName: Input file that include program parameters
	@param bMPI: Running with MPI enviroment or not
	@param bShowMsg: Showing message on console or not
	@param bRemovePrevResult: Remove previous calculating results or not
*/
unsigned int CTBMS_Solver::Launching_TBMS_Solver(char *pszInputCommnadFileName, bool bMPI, bool bShowMsg, bool bRemovePrevResult)
{

	CGeometricShape								GeometricShape;
	CMatrixOperation::CCSR						*pHamiltonian = NULL;
	CMatrixOperation::CCSR						*plocalH = NULL;
	CMatrixOperation::CCSR						*plocalHm1 = NULL;
	CMatrixOperation::CCSR						*plocalHp1 = NULL;
	CCommandFileParser::LPINPUT_CMD_PARAM		lpParam = NULL;
	NEIGHBOR_MAP_INFO							mapInfo;
	unsigned int								nRtnCode = CALCULATION_SUCCESS;
	unsigned int								i, nRepeatCount = 1;
	CLanczosMethod::LPEIGENVALUE_RESULT			lpResult = NULL;
	CLanczosMethod								lanczos;
	char										szMsg[1024];
	double										*pKValue[3] = {NULL, NULL, NULL};
	int											nLBIndex = 0;

	if (bShowMsg)
		CUtility::SetShow(true);

	lpParam = CCommandFileParser::ParsingInputCommand(pszInputCommnadFileName); ///< Parsing command file
	if (NULL == lpParam)
	{
		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "Terminated program. '%s' file doesn't existed\n", pszInputCommnadFileName);
			CUtility::ShowMsg(szMsg);
		}
		return CAN_NOT_FIND_COMMAND_FILE;
	}
	if (!CLanczosMethod::CheckingCalculationCondition(lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, lpParam->nFindingDegeneratedEVCount))
	{
		SHOW_SIMPLE_MSG("Adjusting input parameter first!\n");
		return NEED_TO_ADJUST_MPI_CONFIG;
	}
	
	if( !CMPIManager::InitMPIEnv(bMPI, lpParam)) ///< Initialization of MPI environment
	{
		SHOW_SIMPLE_MSG("Adjusting MPI level and node count first!\n");
		return NEED_TO_ADJUST_MPI_CONFIG;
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

		sprintf(szMsg, "-Command file: %s\n-Direction: [%03d], Periodic condition [%d %d %d]\n", pszInputCommnadFileName, lpParam->nDirectionSingle, lpParam->bConsiderBoundaryCondition[0] ? 1 : 0, lpParam->bConsiderBoundaryCondition[1] ? 1 : 0, lpParam->bConsiderBoundaryCondition[2] ? 1 : 0);
		CUtility::ShowMsg(szMsg);
		CUtility::ShowMsg("-Start Building Geometric construction\n");
	}

	GeometricShape.SetShapeInformation(lpParam); ///< Setting shape parameters
	if (!CGeometricShape::SetAtomAndNeighborInformation(lpParam)) ///< Setting unitcell parameters
	{
		SHOW_SIMPLE_MSG("Terminated program. Direction information doesn't existed.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}
	if(!GeometricShape.FillUnitcell(lpParam)) ///< Arranging unitcell
	{
		SHOW_SIMPLE_MSG("Terminated program. Node counts should be smaller than assigend unitcell count with X axis.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}

	GeometricShape.PeriodicUnitCellNumbering(); ///< Numbering unitcell in periodic bonding layer
	if (bMPI)
	{
		GeometricShape.ExchangeAtomInfoBetweenNode(); ///< Exchanging front and back side layer information between node
		GeometricShape.PeriodicUnitCellNumbering(true); ///< Numbering unitcell in periodic bonding layer for exchanging layer
	}
	GeometricShape.BuildNeighborInformation(); ///< Find Neighbor of each atom
	GeometricShape.ConstructMapInfo(&mapInfo, lpParam); ///< Make mapinfo runtime strcuture and writting into file

	double		fSurfaceCount = (double)GeometricShape.GetSurfaceAtomList()->size();
	double		fTotalSurfaceCount = CMPIManager::AllReduceDouble(fSurfaceCount);

	if (CMPIManager::IsRootRank())
	{
		sprintf(szMsg, "-Surface atom counts: %d\n", (int)fTotalSurfaceCount);
		CUtility::ShowMsg(szMsg);
	}
	
	if (!strcmp(lpParam->szStructureType, CUBIC))
	{
		SHOW_SIMPLE_MSG("\n-Geometry construction completed!\n\n");

		GeometricShape.FinalShape();
		FinalEvn(pHamiltonian, lpParam, pKValue, &mapInfo, &GeometricShape, bMPI);

		return nRtnCode;
	}

	pHamiltonian = AllocateCSR(nRtnCode, &mapInfo, lpParam, &GeometricShape, bMPI, nLBIndex); ///< Creating CSR class obeject
	lanczos.SetLBIndex(nLBIndex);
	
		
	SHOW_SIMPLE_MSG("-Building Hamiltonian Matrix\n");
	if (!CHamiltonianBuilder::BuildHamiltonian(lpParam, &mapInfo, pHamiltonian, GeometricShape.GetAtomStartID())) ///< Building Hamiltonian matrix
	{
		SHOW_SIMPLE_MSG("Terminated program. Can't load meterial param information.\n");
		nRtnCode = CAN_NOT_LOAD_METERIAL_PARAM;
		FinalEvn(pHamiltonian, lpParam, pKValue, &mapInfo, &GeometricShape, bMPI);
		return nRtnCode;
	}

	pHamiltonian->nComponentsFirstUnitCell = GeometricShape.m_nAtomFirstLayer*ORBITALS;
	pHamiltonian->nComponentsLastUnitCell = GeometricShape.m_nAtomLastLayer*ORBITALS;


	if( lpParam->bSaveHamiltonian )
	{
		SHOW_SIMPLE_MSG("-Save Hamiltonian matrix to file\n");
		CUtility::DumpCSR(pHamiltonian, "Hamiltonian.dat", GeometricShape.GetAtomStartID());
	}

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

	double impurity_position[3];
	int tempnCell;
	tempnCell = floor(lpParam->fShapeLength[0][0] / lpParam->fUnitcellLength[0]);
	impurity_position[0] = (double)tempnCell / 2.0 * lpParam->fUnitcellLength[0];
	tempnCell = floor(lpParam->fShapeLength[0][1] / lpParam->fUnitcellLength[1]);
	impurity_position[1] = (double)tempnCell / 2.0 * lpParam->fUnitcellLength[1];
	tempnCell = floor(lpParam->fShapeLength[0][2] / lpParam->fUnitcellLength[2]);
	impurity_position[2] = (double)tempnCell / 2.0 * lpParam->fUnitcellLength[2];
	//ApplyPhPotential(impurity_position, pHamiltonian, mapInfo, true);
	
	
	CUtility::GetKValues(lpParam, pKValue); ///< Calculating k points
	for (i = 0; i < (unsigned int)lpParam->fKPoints ; i++)
	{
		double				fKValue[3] = { 0., 0., 0. };
	
		fKValue[0] = pKValue[0][i]; fKValue[1] = pKValue[1][i]; fKValue[2] = pKValue[2][i];
		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "[%d] -Start Lanczos eigenvalue solver for Hamiltonian. (k = %f, %f, %f)\n", i, fKValue[0], fKValue[1], fKValue[2]);
			CUtility::ShowMsg(szMsg);
		}

		if (false == GeometricShape.RefillPeriodicBinding(pHamiltonian, lpParam, &mapInfo, i, fKValue)) ///< Calculating phase
			continue;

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
			if (CMPIManager::IsRootRank())
				CUtility::ShowMsg("-Calculating degenerated eigenvalues\n");
			lanczos.MergeDegeneratedEigenvalues(lpResult, lpParam->nFindingDegeneratedEVCount, pHamiltonian, plocalH, plocalHm1, plocalHp1);
			if( lpParam->bCalculateWaveFunction )
				lanczos.RecalcuWaveFunction(lpResult);
		}

		if (CMPIManager::IsDeflationRoot())
			lanczos.SortSolution(lpResult);
		
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("\n-Save result into file\n");

		CLanczosMethod::SaveLanczosResult(lpResult, lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, fKValue, i);
		CTimeMeasurement::TotalMeasurementEnd();

		CLanczosMethod::ShowLanczosResult(lpResult, lpParam->bCalculateEigenVectors, lpParam->bCalculateWaveFunction, fKValue, i);
		CLanczosMethod::ShowLanczosWorkingTime();


		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "\n[%d] -Finished Lanczos eigenvalue solver for Hamiltonian. (k = %f, %f, %f)\n\n", i, fKValue[0], fKValue[1], fKValue[2]);
			CUtility::ShowMsg(szMsg);
		}
				
		CLanczosMethod::ReleaseResult(lpResult, true); ///< Release memery for lanczos result
		CHamiltonianBuilder::ResetPeriodicBinding(pHamiltonian, &mapInfo); ///< Reset hamlitonian before calculating phase
	}
	CHamiltonianBuilder::FinalizeMatrixBuffer();

	SHOW_SIMPLE_MSG("- TBMS Solver completed!\n\n");

#ifdef USE_XEONPHI

#pragma offload_transfer target(mic:phi_tid) \
	nocopy(local_real      : FREE) \
	nocopy(local_imaginary : FREE) \
	nocopy(local_row       : FREE) \
	nocopy(local_col       : FREE)

#endif // USE_XEONPHI

	FinalEvn(pHamiltonian, lpParam, pKValue, &mapInfo, &GeometricShape, bMPI);

	return nRtnCode;
}

/**
	@param impurity_position: Impurity position with double buffer
	@param matrix: Target matrix
	@param mapInfo: Atom map information
	@param bUseSplitVector: Operation in MPI environment or not
*/
void CTBMS_Solver::ApplyPhPotential(double *impurity_position, CMatrixOperation::CCSR *matrix, NEIGHBOR_MAP_INFO mapInfo, bool bUseSplitVector)
{
	CMatrixOperation::CVector potential;
	CComplex curval;
	potential.SetSize((unsigned int)mapInfo.fItemCount);
	double inveps = 1.0 / 11.9;
	double esqr = 1.4399766;
	double myx, myy, myz, distance;

	for (unsigned int i = 0; i < (unsigned int)mapInfo.fItemCount; i++)
	{
			myx = (mapInfo.pfX_Coordination[i] - impurity_position[0]);
			myy = (mapInfo.pfY_Coordination[i] - impurity_position[1]);
			myz = (mapInfo.pfZ_Coordination[i] - impurity_position[2]);
			
			distance = sqrt(myx*myx + myy*myy + myz*myz);
			
			if (distance < 1.0e-5)
					curval.SetRealNumber(-3.782);
			else
					curval.SetRealNumber(-inveps*esqr / distance);
			potential.SetAt(i, curval);
	}

	matrix->DiagonalOperation(&potential, CMatrixOperation::CCSR::PLUS, bUseSplitVector);

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("-Phospher potential plungged\n");
}


