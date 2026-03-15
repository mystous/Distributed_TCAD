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
#include "Solver.h"

int Solver::m_nLBIndex = 0;

/*
void Solver::getCurrentTime(char *pszBuffer)
{
	time_t			timer;
	struct tm		*t;

	timer = time(NULL);
	t = localtime(&timer);

	sprintf(pszBuffer, "%d:%d:%d", t->tm_hour, t->tm_min, t->tm_sec);
}
*/

// Same with CTBMS_Solver::InitMPIEnv

// Same with CTBMS_Solver::FinalEvn
void Solver::FinalEvn(CMatrixOperation::CCSR *lpResult,
								CCommandFileParser::LPINPUT_CMD_PARAM lpParam,
								double *pKValue[3],
								NEIGHBOR_MAP_INFO *lpMapInfo,
								CGeometricShape *pGeometricShape,
								bool bMPI)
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
CMatrixOperation::CCSR* Solver::AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI)
{
	unsigned int					nRowCount, nColumnCount;
	CMatrixOperation::CCSR		*pResult = NULL;

	pResult = new CMatrixOperation::CCSR();
	if (NULL == pResult)
		throw ERROR_MALLOC;

	nRowCount = (unsigned int)lpMapInfo->fItemCount;
	nColumnCount = (unsigned int)lpMapInfo->fItemCount;

	if (bMPI)
	{
		nColumnCount = (unsigned int)pGeometricShape->GetTotalAtomCount();
		CMPIManager::LoadBlancing(nRowCount);
		m_nLBIndex = CMPIManager::InitCommunicationBufferMetric();
	}

	lpParam->nMatrixDemension = nColumnCount;

	pResult->SetRowCount(nRowCount);
	pResult->SetColumnCount(nColumnCount);
	pResult->BuildDataBuffer();
	pResult->SetFirstRowIndex(pGeometricShape->GetAtomStartID());

	return pResult;
}

LP_CONTACT_GROUP_INFO* Solver::AllocateContactGrp(unsigned int &nRtn, CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{

    unsigned int                    i;
	CONTACT_GROUP_INFO              **pContactGroup = NULL;

	pContactGroup = new LP_CONTACT_GROUP_INFO[lpParam->nContactNumber];
	if (NULL == pContactGroup)
		throw ERROR_MALLOC;

	for (i = 0; i < lpParam->nContactNumber; i++)
	{
        pContactGroup[i] = new CONTACT_GROUP_INFO;
	}

	return pContactGroup;
}

unsigned int Solver::Launching_PE_Solver(char *pszInputCommnadFileName, bool bMPI, bool bShowMsg)
{
	CGeometricShape								PE_GeometricShape;
	CCommandFileParser::LPINPUT_CMD_PARAM		lpParam = NULL;

	CMatrixOperation::CCSR						*pHamiltonian = NULL;
	CMatrixOperation::CCSR						*plocalH = NULL;
	CMatrixOperation::CCSR						*plocalHm1 = NULL;
	CMatrixOperation::CCSR						*plocalHp1 = NULL;
	CMatrixOperation::CVector				    *pRHS = new CMatrixOperation::CVector();
	CMatrixOperation::CVector				    *pWaveVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector                   *pBiasVector = new CMatrixOperation::CVector();

	NEIGHBOR_MAP_INFO							PE_mapInfo;
	CONTACT_GROUP_INFO                          **pContactGrp = NULL;
	unsigned int								nRtnCode = CALCULATION_SUCCESS;
	unsigned int								i, nRepeatCount = 1, nCount = 0;
	CLanczosMethod::LPEIGENVALUE_RESULT			lpResult = NULL;
	CLanczosMethod								lanczos;
	double										*pKValue[3] = {NULL, NULL, NULL};

	char				                        szMsg[1024];

	if (bShowMsg)
		CUtility::SetShow(true);

	lpParam = CCommandFileParser::ParsingInputCommand(pszInputCommnadFileName); ///< Parsing command file

	if (NULL == lpParam)
		return nRtnCode;

	CMPIManager::InitMPIEnv(bMPI, lpParam); ///< Initialization of MPI environment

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
				sprintf(szMsg, "[PE] Run with MPI (%d cores) and OpenMP (%d threads)\n", CMPIManager::GetTotalNodeCount(), omp_get_num_threads());
				CUtility::ShowMsg(szMsg);
			}
		}
		else
		{
			sprintf(szMsg, "[PE] Run with MPI only (%d cores)\n", CMPIManager::GetTotalNodeCount());
			CUtility::ShowMsg(szMsg);
		}
}

		CUtility::ShowMsg("[PE] Start Building Geometric construction\n");
	}

	PE_GeometricShape.SetShapeInformation(lpParam); ///< Setting shape parameters
	if (!CGeometricShape::SetAtomAndNeighborInformation(lpParam)) ///< Setting unitcell parameters
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Terminated program. Direction information doesn't exist.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}
	if(!PE_GeometricShape.FillUnitcell(lpParam)) ///< Arranging unitcell
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Terminated program. Node counts should be smaller than assigend unitcell count with X axis.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}

	PE_GeometricShape.PeriodicUnitCellNumbering(); ///< Numbering unitcell in periodic bonding layer
	if (bMPI)
	{
		PE_GeometricShape.ExchangeAtomInfoBetweenNode(); ///< Exchanging front and back side layer information between node
		PE_GeometricShape.PeriodicUnitCellNumbering(true); ///< Numbering unitcell in periodic bonding layer for exchanging layer
	}
	PE_GeometricShape.BuildNeighborInformation(); ///< Find Neighbor of each atom
	PE_GeometricShape.ConstructMapInfo(&PE_mapInfo, lpParam); ///< Make mapinfo runtime strcuture and writting into file

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Geometry construction completed!\n");

	if(lpParam->nContactNumber > 0)
    {
        pContactGrp = AllocateContactGrp(nRtnCode, lpParam); ///< Creating contact group object
        PE_GeometricShape.ConstructContactRegionOnPoissonGrid(lpParam, &PE_mapInfo, pContactGrp);
        PE_GeometricShape.BuildPEBiasVector(lpParam, &PE_mapInfo, pContactGrp, pBiasVector);

		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Contact and bias vector construction completed!\n");
    }

    PE_GeometricShape.SetupPEBoundaryCondition(lpParam, pContactGrp);

	pHamiltonian = AllocateCSR(nRtnCode, &PE_mapInfo, lpParam, &PE_GeometricShape, bMPI); ///< Creating CSR class obeject
	

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Building Hamiltonian Matrix for PE\n");
	if (!PE_GeometricShape.BuildPEHamiltonian(lpParam, &PE_mapInfo, pHamiltonian)) ///< Building Hamiltonian matrix
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Terminated program. Can't load meterial param information.\n");
		nRtnCode = CAN_NOT_LOAD_METERIAL_PARAM;
		FinalEvn(pHamiltonian, lpParam, pKValue, &PE_mapInfo, &PE_GeometricShape, bMPI);
		return nRtnCode;
	}

	if( lpParam->bSaveHamiltonian )
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Save Hamiltonian matrix to file\n");
		CUtility::DumpCSR(pHamiltonian, "HamiltonianCubic.dat", PE_GeometricShape.GetAtomStartID(), 1);
	}

    if( lpParam->bMappingZBtoCB )
    {
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Read electronic atom map from file\n");
        PE_GeometricShape.MapElecAtomOnPoissonGrid(lpParam, &PE_mapInfo);

		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Read wavefunction data from file\n");
        PE_GeometricShape.BuildPEWaveVector(lpParam, &PE_mapInfo, pWaveVector);
    }

    pRHS->SetSize((unsigned int)PE_mapInfo.fItemCount);

    for(i = 0; i < PE_mapInfo.fItemCount; i++)
    {
        pRHS->SetAt(i, 0.0, 0.0);
    }

	if(lpParam->nContactNumber > 0)
    {
        for(i = 0; i < PE_mapInfo.fItemCount; i++)
        {
            pRHS->SetAt(i, pBiasVector->GetAt(i) + pRHS->GetAt(i));
        }
    }
    if(lpParam->bMappingZBtoCB)
    {
        for(i = 0; i < PE_mapInfo.fItemCount; i++)
        {
            pRHS->SetAt(i, pWaveVector->GetAt(i) + pRHS->GetAt(i));
        }
    }

	CMatrixOperation::CVector  			      			ConvergedSolution;
	ConjugateGradientMethod								cg;

    double fErrorNorm, fNorm;

	cg.SetLBIndex(m_nLBIndex);
	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Conjugate gradient method \n");

    cg.DoCongugateGradientMethod(pHamiltonian,pRHS,&ConvergedSolution, lpParam,bMPI);

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Conjugate gradient iteration ended \n");

    DumpSolution(&PE_mapInfo, &ConvergedSolution);

    fErrorNorm = TestSolution(pHamiltonian, &ConvergedSolution, pRHS);
    fNorm = pRHS->GetNorm(bMPI);

	if (CMPIManager::IsRootRank())
        printf("[PE] Error norm = %15.10e, Vector norm = %15.10e \n",fErrorNorm, fNorm);
	PE_GeometricShape.FinalShape();
	FinalEvn(pHamiltonian, lpParam, pKValue, &PE_mapInfo, &PE_GeometricShape, bMPI);
	pRHS->Finalize();
	pBiasVector->Finalize();
	pWaveVector->Finalize();

    delete [] pContactGrp;
    return 1;
}

void    Solver::DumpSolution(NEIGHBOR_MAP_INFO *lpMapInfo, CMatrixOperation::CVector *pSolution)
{
	FILE				                        *out = NULL;
	char				                        szOutFileName[1024], szMsg[1024], szTemp[1024];

#ifndef DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1.0;
#endif //DISABLE_MPI_ROUTINE

    strcpy(szTemp,"solution.dat");
#ifdef _WIN32
		sprintf(szOutFileName, "result\\%s", szTemp);
#else
    sprintf(szOutFileName, "result/%s", szTemp);
#endif

#ifdef DISABLE_MPI_ROUTINE
	out = fopen(szOutFileName, "wt");
#else //DISABLE_MPI_ROUTINE

	if( CMPIManager::IsRootRank())
	{
		CUtility::ShowMsg("[PE] Dump solution...\n");
		out = fopen(szOutFileName, "wt");
	}
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank()-1, &fTemp, 1, &req);
		out = fopen(szOutFileName, "at");
	}
#endif //DISABLE_MPI_ROUTINE

    if (NULL != out)
    {
        for (int i = 0; i < lpMapInfo->fItemCount; i++)
        {
            sprintf(szMsg,"%6d %12.8f %12.8f%12.8f %18.12f\n",(int)lpMapInfo->pfID[i],lpMapInfo->pfX_Coordination[i], lpMapInfo->pfY_Coordination[i], lpMapInfo->pfZ_Coordination[i],
                pSolution->GetAt(i).GetRealNumber());
            fputs(szMsg, out);
        }

		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if( CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank()+1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}
}
double  Solver::TestSolution(CMatrixOperation::CCSR *pAMatrix, CMatrixOperation::CVector *pXVector, CMatrixOperation::CVector *pBVector)
{
	CMatrixOperation::CVector               *pAXVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector               *pResVector = new CMatrixOperation::CVector();

    unsigned int nSize, i, nMergeSize = 0;
    double fResidual = 0.0, fTolerance =1.0e-8;
	CComplex  temp1, temp2;
    double alpha, beta, norm;

    nSize = pBVector->GetSize();
	pAXVector->SetSize(nSize);
	pResVector->SetSize(nSize);

	for (i = 0; i < CMPIManager::GetTotalNodeCount(); i++)
		nMergeSize += CMPIManager::GetLoadBalanceCount(i, m_nLBIndex);

	CMPIManager::MergeVector(pXVector, nMergeSize, m_nLBIndex);
	CMatrixOperation::MVMul(pAMatrix, pXVector, pAXVector, m_nLBIndex);

#ifdef SHOW_DEBUG_STRING
    for(i = 0; i < nSize; i++)
    {
        printf("i= %5d : AX = %13.9f B = %13.9f\n",i,pAXVector->GetAt(i).GetRealNumber(),pBVector->GetAt(i).GetRealNumber());
    }
#endif

	CMatrixOperation::SubstractVectors(pAXVector, pBVector, pResVector);
    norm = pResVector->GetNorm(true);

	pAXVector->Finalize();
	pResVector->Finalize();

    delete pAXVector;
    delete pResVector;

    return norm;

}
