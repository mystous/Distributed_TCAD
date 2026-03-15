/**
    @file       KNLanczosMethod.cpp
    @date       27/May/2014
    @author     Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
    @brief      Lanczos method implementation class
*/

#include "stdafx.h"
#include <math.h>
#include <string.h>
#include <algorithm>
#include "Global.h"
#include "Utility.h"
#include "MPIManager.h"
#include "ConjugateGradientMethod.h"
#include "MatrixOperation.h"
#include "CommandFileParser.h"
#include "mkl.h"

using namespace std;

ConjugateGradientMethod::ConjugateGradientMethod()
{
	m_nLBIndex = 0;
}

ConjugateGradientMethod::~ConjugateGradientMethod()
{
}


void ConjugateGradientMethod::DoCongugateGradientMethod(CMatrixOperation::CCSR *pAMatrix,
														CMatrixOperation::CVector *pBVector,
														CMatrixOperation::CVector *pXVector,
													    CCommandFileParser::LPINPUT_CMD_PARAM lpParam,
                                                        bool bMPI)
{
	CMatrixOperation::CVector                   *pAXVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector                   *pResVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector                   *pPVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector                   *pAPVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector                   *pTemp = new CMatrixOperation::CVector();

    unsigned int                                nSize, i;
    double                                      fResidual = 0.0, fNormB;
    double                                      alpha, beta;
	CComplex	                                temp1, temp2, temp3;
    char		                                szMsg[1024];

    nSize = pBVector->GetSize();

	pAXVector->SetSize(nSize);
	pResVector->SetSize(nSize);
	pPVector->SetSize(nSize);
	pAPVector->SetSize(nSize);
	pTemp->SetSize(nSize);

	fNormB = pBVector->GetNorm(bMPI);

    for(i = 0; i < nSize; i++) pXVector->SetAt(i, 0.0, 0.0);

	CMatrixOperation::MVMulOptimal_Nooffload(pAMatrix, pXVector, pAXVector, m_nLBIndex);
		
	CMatrixOperation::SubstractVectors(pBVector, pAXVector, pResVector);

	for(i = 0; i < nSize; i++) pPVector->SetAt(i, pResVector->GetAt(i));

	CMatrixOperation::VVDot(pResVector, pResVector, &temp1);

	for (i = 0; i < lpParam->nCGIterationCount; i++)
	{
		CMatrixOperation::MVMulOptimal_Nooffload(pAMatrix, pPVector, pAPVector, m_nLBIndex);
		CMatrixOperation::VVDot(pAPVector, pPVector, &temp2);

		alpha = temp1.GetRealNumber() / temp2.GetRealNumber();
	
		CMatrixOperation::ScalarMulVectors(alpha, pPVector, pTemp);
		//CMatrixOperation::AddVectors(pXVector, pTemp, pXVector);
		pXVector->PlusVector(pTemp);
		
		CMatrixOperation::ScalarMulVectors(alpha, pAPVector, pTemp);
		CMatrixOperation::SubstractVectors(pResVector, pTemp, pResVector);

		CMatrixOperation::VVDot(pResVector, pResVector, &temp2);

		fResidual = sqrt(temp2.GetRealNumber()) / fNormB;
		if (CMPIManager::IsRootRank() && i % lpParam->nCheckCGInterval == 0)
        {
			sprintf(szMsg, "[#%8d] CG iteration going on. Residual = %15.9e\n",i,fResidual);
			CUtility::ShowMsg(szMsg);
        }

	
		if(fResidual < lpParam->fCGConvergenceCriteria) break;

		beta = temp2.GetRealNumber() / temp1.GetRealNumber();

		CMatrixOperation::ScalarMulVectors(beta, pPVector, pTemp);
		CMatrixOperation::AddVectors(pResVector, pTemp, pPVector);
		temp1 = temp2;
	}
	if (CMPIManager::IsRootRank())
    {
        sprintf(szMsg, "[#%8d] CG iteration converged. Residual = %15.9e\n",i,fResidual);
		CUtility::ShowMsg(szMsg);
    }

	delete pAXVector;
	delete pResVector;
	delete pPVector;
	delete pAPVector;
	delete pTemp;
}

double  ConjugateGradientMethod::TestCGSolution(CMatrixOperation::CCSR *pAMatrix, CMatrixOperation::CVector *pXVector, CMatrixOperation::CVector *pBVector)
{
	CMatrixOperation::CVector               *pAXVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector               *pResVector = new CMatrixOperation::CVector();
	CMatrixOperation::CVector               XVector;

    unsigned int nSize, i, nMergeSize = 0;
    double fResidual = 0.0, fTolerance =1.0e-8;
	CComplex  temp1, temp2;
    double alpha, beta, norm;

    nSize = pBVector->GetSize();
	pAXVector->SetSize(nSize);
	pResVector->SetSize(nSize);
	XVector.SetSize(nSize);

	for (i = 0; i < CMPIManager::GetTotalNodeCount(); i++)
		nMergeSize += CMPIManager::GetLoadBalanceCount(i, m_nLBIndex);
	XVector = *pXVector;
	//CMPIManager::MergeVector(pXVector, nMergeSize, m_nLBIndex);
	
	//CMatrixOperation::MVMul(pAMatrix, pXVector, pAXVector, m_nLBIndex);
	//CMPIManager::MergeVector(&XVector, nMergeSize, m_nLBIndex);
	//CMatrixOperation::MVMul(pAMatrix, &XVector, pAXVector, m_nLBIndex);
	CMatrixOperation::MVMul(pAMatrix, pXVector, pAXVector, m_nLBIndex);

#ifdef SHOW_DEBUG_STRING
    /*for(i = 0; i < nSize; i++)
    {
		if( CMPIManager::IsRootRank() )
			printf("i= %5d : AX = %13.9f B = %13.9f\n",i,pAXVector->GetAt(i).GetRealNumber(),pBVector->GetAt(i).GetRealNumber());
    }*/
#endif

	CMatrixOperation::SubstractVectors(pAXVector, pBVector, pResVector);
    norm = pResVector->GetNorm(true);

	pAXVector->Finalize();
	pResVector->Finalize();

    delete pAXVector;
    delete pResVector;

    return norm;

}
