#include "stdafx.h"
#include "SPLoop.h"
#include "Global.h"
#include "MPIManager.h"
#include "Utility.h"
#include "HamiltonianBuilder.h"
#include "MatrixOperation.h"
#include "XeonPhi_header.h"

extern int phi_tid;

CSPLoop::CSPLoop(void)
{
	Initialize();
}


CSPLoop::CSPLoop(bool bMPI)
{
	Initialize();
	m_bMPI = bMPI;
}


CSPLoop::~CSPLoop(void)
{
//	Finalize();
}

void CSPLoop::Initialize()
{	
	m_lpParam = NULL;
	m_bMPI = true;
	m_fTotalSurfaceCount = 0.0;
	m_pHamiltonian = NULL;
	m_pFDMPoisson = NULL;
	m_pMap = NULL;
}


unsigned int CSPLoop::ConstructionGeometric()
{
	unsigned int										nResultCode;
	bool												bRtn = false;
	char												szMsg[1024];
	double												fSurfaceCount;
	char												szStruct[1024];
	CONTACT_GROUP_INFO									**pContactGrp = NULL;

	///< Building Schroedinger Geometric - Start
	nResultCode = m_SchroedingerGeometric.ConstructBasicGeometric(m_lpParam, &m_SchroedingerMapInfo, m_bMPI);
	if( CALCULATION_SUCCESS != nResultCode )
		return false;
	SHOW_SIMPLE_MSG("-Schroedinger Geometry construction completed!\n");
	m_pMap = (double*)malloc(sizeof(double)*m_SchroedingerMapInfo.fItemCount);

	fSurfaceCount = (double)m_SchroedingerGeometric.GetSurfaceAtomList()->size();
	m_fTotalSurfaceCount = CMPIManager::AllReduceDouble(fSurfaceCount);

	if (CMPIManager::IsRootRank())
	{
		sprintf(szMsg, "-Surface atom counts: %d\n", (int)m_fTotalSurfaceCount);
		CUtility::ShowMsg(szMsg);
	}
	///< Building Schroedinger Geometric - End

	///< Building Poisson Geometric - Start
	strcpy(szStruct, m_lpParam->szStructureType);
	strcpy(m_lpParam->szStructureType, CUBIC);
	switch(m_lpParam->nDirectionSingle)
	{
	case 100:
		m_PossionGeometric.SetMatchingUnitcellCount(4);
		break;
	case 110:
		break;
	case 111:
		break;
	}
	nResultCode = m_PossionGeometric.ConstructBasicGeometric(m_lpParam, &m_PossionMapInfo, m_bMPI);
	if( CALCULATION_SUCCESS != nResultCode )
		return false;

	SHOW_SIMPLE_MSG("[PE] Geometry construction completed!\n");

	strcpy(m_lpParam->szStructureType, szStruct);

	if(m_lpParam->nContactNumber > 0)
    {
        pContactGrp = AllocateContactGrp(nResultCode); ///< Creating contact group object
        m_PossionGeometric.ConstructContactRegionOnPoissonGrid(m_lpParam, &m_PossionMapInfo, pContactGrp);
        m_PossionGeometric.BuildPEBiasVector(m_lpParam, &m_PossionMapInfo, pContactGrp, &m_BiasVector);

		SHOW_SIMPLE_MSG("[PE] Contact and bias vector construction completed!\n");
    }

    m_PossionGeometric.SetupPEBoundaryCondition(m_lpParam, pContactGrp);

	if( NULL != pContactGrp )
		delete[] pContactGrp;
	///< Building Poisson Geometric - End

	if( !MapZBandCB() )
	{
		SHOW_SIMPLE_MSG("Terminated program. ZB grid doesn't map with CB grid.\n");
		nResultCode = CAN_MAPPING_ZB_TO_CB;
	}
	
	return nResultCode;
}

bool CSPLoop::MapZBandCB()
{
	unsigned int					i, j;
	unsigned int					nMatchCase = 0;
	bool							*pChecked = (bool*)malloc(sizeof(bool)*(unsigned int)m_PossionMapInfo.fItemCount);
	bool							bRtn = false;

	memset(pChecked, false, sizeof(bool)*(unsigned int)m_PossionMapInfo.fItemCount);

	if( CMPIManager::IsRootRank() )
		i = 0;

	for( i = 0 ; i < (unsigned int)m_SchroedingerMapInfo.fItemCount ; ++ i )
	{
		for( j = 0 ; j < (unsigned int)m_PossionMapInfo.fItemCount ; ++ j )
		{
			if( pChecked[j] )
				continue;

			if( CMatrixOperation::IsSame(m_SchroedingerMapInfo.pfX_Coordination[i], m_PossionMapInfo.pfX_Coordination[j], GENERAL_TOLERANCE))
			{
				if( CMatrixOperation::IsSame(m_SchroedingerMapInfo.pfY_Coordination[i], m_PossionMapInfo.pfY_Coordination[j], GENERAL_TOLERANCE))
				{
					if( CMatrixOperation::IsSame(m_SchroedingerMapInfo.pfZ_Coordination[i], m_PossionMapInfo.pfZ_Coordination[j], GENERAL_TOLERANCE))
					{
						m_pMap[i] = j;
						pChecked[j] = true;
						nMatchCase++;
						break;
					}
				}
			}
		}
	}

	if( nMatchCase == (unsigned int)m_SchroedingerMapInfo.fItemCount )
		bRtn = true;

	FREE_MEM(pChecked);

	return bRtn;
}

unsigned int CSPLoop::BuildHamiltonian()
{
	unsigned int		nRtnCode;
	int					nLBIndex[2];

	///< Building Schroedinger Hamiltonian
	m_pHamiltonian = AllocateCSR(nRtnCode, &m_SchroedingerMapInfo, m_lpParam, &m_SchroedingerGeometric, m_bMPI, nLBIndex[0], 10);
	m_Lanczos.SetLBIndex(nLBIndex[0]);
	
	SHOW_SIMPLE_MSG("-Building Hamiltonian Matrix\n");
	if (!CHamiltonianBuilder::BuildHamiltonian(m_lpParam, &m_SchroedingerMapInfo, m_pHamiltonian, m_SchroedingerGeometric.GetAtomStartID())) ///< Building Hamiltonian matrix
	{
		SHOW_SIMPLE_MSG("Terminated program. Can't load meterial param information.\n");
		nRtnCode = CAN_NOT_LOAD_METERIAL_PARAM;
		//FinalEvn(pHamiltonian, lpParam, pKValue, &mapInfo, &GeometricShape, bMPI);
		return nRtnCode;
	}

	m_pHamiltonian->nComponentsFirstUnitCell = m_SchroedingerGeometric.m_nAtomFirstLayer*ORBITALS;
	m_pHamiltonian->nComponentsLastUnitCell = m_SchroedingerGeometric.m_nAtomLastLayer*ORBITALS;


	if( m_lpParam->bSaveHamiltonian )
	{
		SHOW_SIMPLE_MSG("-Save Hamiltonian matrix to file\n");
		CUtility::DumpCSR(m_pHamiltonian, "Hamiltonian.dat", m_SchroedingerGeometric.GetAtomStartID());
	}


	///< Building Poisson Matrix
	m_pFDMPoisson = AllocateCSR(nRtnCode, &m_PossionMapInfo, m_lpParam, &m_PossionGeometric, m_bMPI, nLBIndex[1], 1);
	m_CG.SetLBIndex(nLBIndex[1]);

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Building Hamiltonian Matrix for PE\n");
	if (!m_PossionGeometric.BuildPEHamiltonian(m_lpParam, &m_PossionMapInfo, m_pFDMPoisson)) ///< Building Hamiltonian matrix
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("[PE] Terminated program. Can't load meterial param information.\n");
		nRtnCode = CAN_NOT_LOAD_METERIAL_PARAM;
		//FinalEvn(pHamiltonian, lpParam, pKValue, &PE_mapInfo, &PE_GeometricShape, bMPI);
		return nRtnCode;
	}

	if( m_lpParam->bSaveHamiltonian )
	{
		if (CMPIManager::IsRootRank())
			CUtility::ShowMsg("-Save Poisson matrix to file\n");
		CUtility::DumpCSR(m_pFDMPoisson, "PoissonAmatrix.dat", m_PossionGeometric.GetAtomStartID(), 1);
	}

	
	return nRtnCode;
}

bool CSPLoop::executeSPLoop()
{
/*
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
*/
	double										*pVnow = NULL, *pVold = NULL;
	//CMatrixOperation::CVector							WF;
	double										*pEV = NULL;
	double										**pWF = NULL;
	double										Efold, Efnow;
	double										*fPUnitLength = m_PossionGeometric.GetUnitCellLength();
	double										RHSscaler = Qo/fPUnitLength[0]/fPUnitLength[1]/fPUnitLength[2]/NM/NM/NM;
	double                                                                          spMSE = 0.0;
	char										szMsg[1024];
	
	CMatrixOperation::CVector							charge, poissonRHS, poissonSolution;
	unsigned int									i, j;

#ifdef USE_XEONPHI

	double *phi_local_real = NULL;
	double *phi_local_imaginary = NULL;
	unsigned int *phi_local_row = NULL;
	unsigned int *phi_local_col = NULL;
	unsigned int phi_local_size = 0;
	unsigned int phi_local_row_size = 0;
	unsigned int phi_local_col_size = 0;

        CMPIManager::SetPhiTid(&phi_tid);

        phi_local_real = m_pHamiltonian->m_vectValueRealBuffer.data();
        phi_local_imaginary = m_pHamiltonian->m_vectValueImaginaryBuffer.data();
        phi_local_row = m_pHamiltonian->m_vectRow.data();
        phi_local_col = m_pHamiltonian->m_vectColumn.data();
        phi_local_size = m_pHamiltonian->GetNoneZeroCount();
        phi_local_row_size = m_pHamiltonian->m_vectRow.size();
        phi_local_col_size = m_pHamiltonian->m_vectColumn.size();
#pragma offload_transfer target(mic:phi_tid) \
        nocopy(phi_local_real[0:phi_local_size]      : ALLOC) \
        nocopy(phi_local_imaginary[0:phi_local_size] : ALLOC) \
        nocopy(phi_local_row[0:phi_local_row_size]   : ALLOC) \
        nocopy(phi_local_col[0:phi_local_col_size]   : ALLOC)

#endif // USE_XEONPHI

	pVnow = new double[(unsigned int)m_SchroedingerMapInfo.fItemCount];
	pVold = new double[(unsigned int)m_SchroedingerMapInfo.fItemCount];
	Efold = 0.0;
	Efnow = 0.0;

	pEV = new double[m_lpParam->nFindingEigenValueCount*(unsigned int)m_lpParam->fKPoints];
	pWF = new double*[m_lpParam->nFindingEigenValueCount];
	for( i = 0 ; i < m_lpParam->nFindingEigenValueCount ; ++ i )
		pWF[i] = new double[CMPIManager::GetCurrentLoadBalanceCount(m_Lanczos.GetLBIndex())];

	//VA.SetSize(m_PossionMapInfo.fItemCount);
	//WF.SetSize(m_SchroedingerMapInfo.fItemCount);

	CTimeMeasurement::InitTimer();
	CTimeMeasurement::TotalMeasurementStart();

	double impurity_position[3];
	int tempnCell;
	tempnCell = floor(m_lpParam->fShapeLength[0][0] / m_lpParam->fUnitcellLength[0]);
	impurity_position[0] = (double)tempnCell / 2.0 * m_lpParam->fUnitcellLength[0];
	tempnCell = floor(m_lpParam->fShapeLength[0][1] / m_lpParam->fUnitcellLength[1]);
	impurity_position[1] = (double)tempnCell / 2.0 * m_lpParam->fUnitcellLength[1];
	tempnCell = floor(m_lpParam->fShapeLength[0][2] / m_lpParam->fUnitcellLength[2]);
	impurity_position[2] = (double)tempnCell / 2.0 * m_lpParam->fUnitcellLength[2];

	SetInitialPotential(pVnow, impurity_position, true);
	charge.SetSize((unsigned int)m_SchroedingerMapInfo.fItemCount);
	poissonRHS.SetSize((unsigned int)m_PossionMapInfo.fItemCount);
	poissonSolution.SetSize((unsigned int)m_PossionMapInfo.fItemCount);

	int nIteration = 0;

	while(1)
	{
		nIteration++;

		SolveSchroedinger(pVnow, pEV, pWF);
		Efnow = pEV[0];
		GetChargeProfile(impurity_position, pWF, &charge);
		
		for( i = 0 ; i < (unsigned int)m_SchroedingerMapInfo.fItemCount ; ++ i )
				poissonRHS.SetAt(m_pMap[i], charge.GetAt(i).GetRealNumber() * RHSscaler, 0.0);

		if(m_lpParam->nContactNumber > 0)
			poissonRHS.PlusVector(&m_BiasVector);

		SolvePoisson(&poissonRHS, &poissonSolution);

		spMSE = fabs(Efnow-Efold);

		Efold = Efnow;

		for( i = 0 ; i < (unsigned int)m_SchroedingerMapInfo.fItemCount ; ++ i )
		{
			pVold[i] = pVnow[i];
			pVnow[i] = poissonSolution.GetAt(m_pMap[i]).GetRealNumber();
		}

		if(spMSE < 1e-5 || nIteration > 500)
		{
			if (CMPIManager::IsRootRank())
			{
				if(spMSE < 1e-5)
					sprintf(szMsg, "Met convergence criteria at iteration %d with MSE = %.6e. Dumping solution..\n", nIteration, spMSE);
				else if(nIteration > 500)
					sprintf(szMsg, "No convergence within 500 iterations. Dumping solution..\n");
				CUtility::ShowMsg(szMsg);
			}
			
			for( i = 0 ; i < (unsigned int)m_SchroedingerMapInfo.fItemCount ; ++ i )
				pVnow[i] = 0.5*pVnow[i] + 0.5*pVold[i];

			DumpSolution(pVnow, charge.m_vectValueRealBuffer.data(), &m_SchroedingerMapInfo);
			break;
		}
		else
		{
			if( CMPIManager::IsRootRank() )
			{
				sprintf(szMsg, "MSE = %.6e at Iteration %d\n", spMSE, nIteration);
				CUtility::ShowMsg(szMsg);
			}

			for( i = 0 ; i < (unsigned int)m_SchroedingerMapInfo.fItemCount ; ++ i )
				pVnow[i] = 0.5*pVnow[i] + 0.5*pVold[i];
		}
	}

	CHamiltonianBuilder::FinalizeMatrixBuffer();

	CTimeMeasurement::TotalMeasurementEnd();
	CLanczosMethod::ShowLanczosWorkingTime();

#ifdef USE_XEONPHI
	
#pragma offload_transfer target(mic:phi_tid) \
	nocopy(phi_local_real      : FREE) \
	nocopy(phi_local_imaginary : FREE) \
	nocopy(phi_local_row       : FREE) \
	nocopy(phi_local_col       : FREE)

#endif // USE_XEONPHI

	delete [] pEV;
	for( i = 0 ; i < m_lpParam->nFindingEigenValueCount ; ++ i )
		delete [] pWF[i];
	delete [] pWF;

	return true;
}

void CSPLoop::DumpSolution(double *pVsol, double *pQsol, NEIGHBOR_MAP_INFO *nbrmap)
{
	unsigned int				nSize = (unsigned int)nbrmap->fItemCount;
	char					szOpt[1024], szFileName[1024];
	int						i, k;
	FILE					*out;

	if( CMPIManager::IsRootRank() )
		strcpy(szOpt, "wt");
	else
		strcpy(szOpt, "at");

	if (CMPIManager::IsDeflationRoot())
	{

#ifdef _WIN32
		strcpy(szFileName, "result\\solution.dat");
#else
		strcpy(szFileName, "result/solution.dat");
#endif //_WIN32
		for (k = 0; k < CMPIManager::GetTotalNodeCount(); ++k)
		{
			if (k == CMPIManager::GetCurrentRank())
			{
				if (NULL != (out = fopen(szFileName, szOpt)))
				{
					for (i = 0; i < nSize; i++)
						fprintf(out,"%13.6e %13.6e %13.6e %13.6e %13.6e\n", nbrmap->pfX_Coordination[i], nbrmap->pfY_Coordination[i], nbrmap->pfZ_Coordination[i], pVsol[i], pQsol[i]);
					fclose(out);
				}
			}
			CMPIManager::Barrier();
		}
	}
}

void CSPLoop::GetChargeProfile(double *impurity_position, double **WF, CMatrixOperation::CVector *charge)
{
	double myx, myy, myz, distance;

	for (unsigned int i = 0; i < (unsigned int)m_SchroedingerMapInfo.fItemCount; i++)
	{
			myx = (m_SchroedingerMapInfo.pfX_Coordination[i] - impurity_position[0]);
			myy = (m_SchroedingerMapInfo.pfY_Coordination[i] - impurity_position[1]);
			myz = (m_SchroedingerMapInfo.pfZ_Coordination[i] - impurity_position[2]);
			
			distance = sqrt(myx*myx + myy*myy + myz*myz);
			
			if (distance < 1.0e-5)
					charge->SetAt(i, WF[0][i]-1.0, 0.0);
			else
					charge->SetAt(i, WF[0][i], 0.0);
	}

}

void CSPLoop::SetInitialPotential(double *potential, double *impurity_position, bool bUseSplitVector)
{
	double myx, myy, myz, distance;

	for (unsigned int i = 0; i < (unsigned int)m_SchroedingerMapInfo.fItemCount; i++)
	{
			myx = (m_SchroedingerMapInfo.pfX_Coordination[i] - impurity_position[0]);
			myy = (m_SchroedingerMapInfo.pfY_Coordination[i] - impurity_position[1]);
			myz = (m_SchroedingerMapInfo.pfZ_Coordination[i] - impurity_position[2]);
			
			distance = sqrt(myx*myx + myy*myy + myz*myz);
			
			if (distance < 1.0e-5)
					potential[i] = -3.782;
			else
					potential[i] = 0.0;
	}

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("-Phospher potential plungged\n");
}

/**
	@param nRtn[out]: Operation result
	@param lpMapInfo: Structure that include atom map 
	@param lpParam: Strcuture that include options parameter for program launching
	@param pGeometricShape: Class that include shape information
	@param bMPI: Running with MPI enviroment or not
*/
CMatrixOperation::CCSR* CSPLoop::AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI, int &nLBIndex, int nMultipleSize)
{
	unsigned int					nRowCount, nColumnCount;
	CMatrixOperation::CCSR			*pResult = NULL;

	pResult = new CMatrixOperation::CCSR();
	if (NULL == pResult)
		throw ERROR_MALLOC;

	nRowCount = (unsigned int)lpMapInfo->fItemCount * nMultipleSize;
	nColumnCount = (unsigned int)lpMapInfo->fItemCount * nMultipleSize;
	
	if (bMPI)
	{
		nColumnCount = (unsigned int)pGeometricShape->GetTotalAtomCount() * nMultipleSize;
		CMPIManager::LoadBlancing(nRowCount);
		nLBIndex = CMPIManager::InitCommunicationBufferMetric();
	}

	lpParam->nMatrixDemension = nColumnCount;
		
	pResult->SetRowCount(nRowCount);
	pResult->SetColumnCount(nColumnCount);
	pResult->BuildDataBuffer();
	pResult->SetFirstRowIndex(pGeometricShape->GetAtomStartID()*nMultipleSize);

	return pResult;
}

bool CSPLoop::IsSatisfyCriteria()
{
	bool				bRtn = false;

	bRtn = true;
	return bRtn;
}

void CSPLoop::SolvePoisson(CMatrixOperation::CVector *pRHS, CMatrixOperation::CVector *pSolution)
{
	ConjugateGradientMethod								cg;

    double fErrorNorm, fNorm;

	cg.SetLBIndex(m_CG.GetLBIndex());
	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Conjugate gradient method \n");

	cg.DoCongugateGradientMethod(m_pFDMPoisson,pRHS,pSolution, m_lpParam,m_bMPI);

	if (CMPIManager::IsRootRank())
		CUtility::ShowMsg("[PE] Conjugate gradient iteration ended \n");

    //DumpSolution(&PE_mapInfo, pConvergedSolution);

    fErrorNorm = m_CG.TestCGSolution(m_pFDMPoisson, pSolution, pRHS);
    fNorm = pRHS->GetNorm(m_bMPI);

	if (CMPIManager::IsRootRank())
        printf("[PE] Error norm = %15.10e, Vector norm = %15.10e \n",fErrorNorm, fNorm);
}


void CSPLoop::Fermi_Dirac(CMatrixOperation::CVector *pWF, CLanczosMethod::LPEIGENVALUE_RESULT lpResult)
{
	*pWF = lpResult->pWaveFunctions[0];
}

void CSPLoop::SolveSchroedinger(double *pVA, double *pEval, double **pWF)
{
	CMatrixOperation::CCSR						*plocalH = NULL;
	CMatrixOperation::CCSR						*plocalHm1 = NULL;
	CMatrixOperation::CCSR						*plocalHp1 = NULL;
	double										*pKValue[3] = {NULL, NULL, NULL};
	unsigned int								i, j;
	char										szMsg[1024];
	CLanczosMethod::LPEIGENVALUE_RESULT			lpResult = NULL;
	int											NumK = 1;
	int											nSolIndex = 0;
	int											nLoopCount = 0;

#ifdef USE_XEONPHI

	double *phi_local_real = NULL;
	double *phi_local_imaginary = NULL;
	unsigned int *phi_local_row = NULL;
	unsigned int *phi_local_col = NULL;
	unsigned int phi_local_size = 0;
	unsigned int phi_local_row_size = 0;
	unsigned int phi_local_col_size = 0;
        
	phi_local_real = m_pHamiltonian->m_vectValueRealBuffer.data();
	phi_local_imaginary = m_pHamiltonian->m_vectValueImaginaryBuffer.data();
	phi_local_row = m_pHamiltonian->m_vectRow.data();
	phi_local_col = m_pHamiltonian->m_vectColumn.data();
	phi_local_size = m_pHamiltonian->GetNoneZeroCount();
	phi_local_row_size = m_pHamiltonian->m_vectRow.size();
	phi_local_col_size = m_pHamiltonian->m_vectColumn.size();

#endif

	m_pHamiltonian->DiagonalOperation(pVA, (unsigned int)m_SchroedingerMapInfo.fItemCount, CMatrixOperation::CCSR::PLUS, true);

	CUtility::GetKValues(m_lpParam, pKValue); ///< Calculating k points
	for (i = 0; i < (unsigned int)m_lpParam->fKPoints ; i++)
	{
		double				fKValue[3] = { 0., 0., 0. };
	
		fKValue[0] = pKValue[0][i]; fKValue[1] = pKValue[1][i]; fKValue[2] = pKValue[2][i];

		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "[%d] -Start Lanczos eigenvalue solver for Hamiltonian. (k = %f, %f, %f)\n", i, fKValue[0], fKValue[1], fKValue[2]);
			CUtility::ShowMsg(szMsg);
		}

		if (false == m_SchroedingerGeometric.RefillPeriodicBinding(m_pHamiltonian, m_lpParam, &m_SchroedingerMapInfo, i, fKValue)) ///< Calculating phase
			continue;


#ifdef USE_XEONPHI

#pragma offload_transfer target(mic:phi_tid) \
	in(phi_local_real[0:phi_local_size]      : REUSE) \
	in(phi_local_imaginary[0:phi_local_size] : REUSE) \
	in(phi_local_row[0:phi_local_row_size]   : REUSE) \
	in(phi_local_col[0:phi_local_col_size]   : REUSE)

#endif
		///< Launching lanczos method
		lpResult = m_Lanczos.DoLanczosMethod(m_pHamiltonian,
											m_lpParam->nLanczosIterationCount,
											m_lpParam->nCheckEigenvalueInterval,
											m_lpParam->nFindingEigenValueCount,
											m_lpParam->fevMin,
											m_lpParam->fevMax,
											m_lpParam->fConvergeceCriteria,
											m_lpParam->bDoSelectiveReorthogonalization,
											m_lpParam->bCalculateEigenVectors,
											m_lpParam->bCalculateWaveFunction,
											m_lpParam->load_in_MIC,
											plocalH,   // ADDED
											plocalHm1, // ADDED
											plocalHp1);// ADDED

		if (CMPIManager::IsMultiLevelMPI())
		{
			if (CMPIManager::IsRootRank())
				CUtility::ShowMsg("-Calculating degenerated eigenvalues\n");
			m_Lanczos.MergeDegeneratedEigenvalues(lpResult, m_lpParam->nFindingDegeneratedEVCount, m_pHamiltonian, plocalH, plocalHm1, plocalHp1);
			if( m_lpParam->bCalculateWaveFunction )
				m_Lanczos.RecalcuWaveFunction(lpResult);
		}

		if (CMPIManager::IsDeflationRoot())
			m_Lanczos.SortSolution(lpResult);
		
		CLanczosMethod::ShowLanczosResult(lpResult, m_lpParam->bCalculateEigenVectors, m_lpParam->bCalculateWaveFunction, fKValue, i);
		
		if (CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "\n[%d] -Finished Lanczos eigenvalue solver for Hamiltonian. (k = %f, %f, %f)\n\n", i, fKValue[0], fKValue[1], fKValue[2]);
			CUtility::ShowMsg(szMsg);
		}
		else
			lpResult->pEigenValues = (double*)malloc(sizeof(double)*lpResult->nEigenValueCount);

		CMPIManager::BroadcastDouble(lpResult->pEigenValues, lpResult->nEigenValueCount);

#ifdef _WIN32
		nLoopCount = min((int)m_lpParam->nFindingEigenValueCount, (int)lpResult->nEigenValueCount);
#else
		nLoopCount = std::min((int)m_lpParam->nFindingEigenValueCount, (int)lpResult->nEigenValueCount);
#endif

		for( j = 0 ; j < nLoopCount ; ++ j )
		{
			memcpy(pWF[nSolIndex], lpResult->pWaveFunctions[j].m_vectValueRealBuffer.data(), lpResult->pWaveFunctions[j].GetSize()*sizeof(double));
			pEval[nSolIndex++] = lpResult->pEigenValues[j];
			//pEval[nSolIndex++] = 0.1;
		}

		CLanczosMethod::ReleaseResult(lpResult, true); ///< Release memery for lanczos result

		CHamiltonianBuilder::ResetPeriodicBinding(m_pHamiltonian, &m_SchroedingerMapInfo); ///< Reset hamlitonian before calculating phase
	}

	m_pHamiltonian->DiagonalOperation(pVA, (unsigned int)m_SchroedingerMapInfo.fItemCount, CMatrixOperation::CCSR::MINUS, true);

}



LP_CONTACT_GROUP_INFO* CSPLoop::AllocateContactGrp(unsigned int &nRtn)
{

    unsigned int                    i;
	CONTACT_GROUP_INFO              **pContactGroup = NULL;

	pContactGroup = new LP_CONTACT_GROUP_INFO[m_lpParam->nContactNumber];
	if (NULL == pContactGroup)
		throw ERROR_MALLOC;

	for (i = 0; i < m_lpParam->nContactNumber; i++)
	{
        pContactGroup[i] = new CONTACT_GROUP_INFO;
	}

	return pContactGroup;
}

void CSPLoop::Prepare()
{
}

void CSPLoop::Finalize()
{
	CGeometricShape::FreeMapInfo(&m_SchroedingerMapInfo);
	CGeometricShape::FreeMapInfo(&m_PossionMapInfo);

	FREE_MEM(m_pMap);

	m_BiasVector.Finalize();
	CMatrixOperation::FreeCSR(m_pHamiltonian);
	CMatrixOperation::FreeCSR(m_pFDMPoisson);
	//Initialize();
}
