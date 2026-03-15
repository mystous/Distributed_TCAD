/**
	@file		LanczosResultAudit.cpp
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Lanczos method result audit class
*/

#include "LanczosResultAudit.h"
#include "LanczosMethod.h"
#include "Utility.h"
#include "MPIManager.h"
#include "TimeMeasurement.h"

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif


CLanczosResultAudit::CLanczosResultAudit()
{
}


CLanczosResultAudit::~CLanczosResultAudit()
{
}

/**
	@param pCSR: CSR Matrix
	@param lpResult: Lanczos method result
	@param fTolerance: Tolerance for error
*/
void CLanczosResultAudit::AuditResult_EV(CMatrixOperation::CCSR *pCSR, CLanczosMethod::LPEIGENVALUE_RESULT lpResult, double fTolerance, int nLBIndex)
{
	unsigned int			i;
	char					szBuffer[1024];
	bool					bPass;

	if (NULL == lpResult || NULL == lpResult->pEigenVectorsForAMatrix)
		return;

	CUtility::ShowMsg("\n----------------------------------------\nEV Result\n\n");

	for (i = 0; i < lpResult->nEigenValueCount; i++)
	{
		bPass = false;
		CMatrixOperation::CVector	VAX, VRamdaX;

		VAX.SetSize(pCSR->GetColumnCount());
		VRamdaX.SetSize(pCSR->GetColumnCount());
		CMatrixOperation::MVMul(pCSR, &lpResult->pEigenVectorsForAMatrix[i], &VAX, nLBIndex);
		VRamdaX = lpResult->pEigenVectorsForAMatrix[i];
		VRamdaX.ScalarMultiple(lpResult->pEigenValues[i]);

		VAX.MinusVector(&VRamdaX);
		double fResult = VAX.GetNorm();
		if (fabs(fResult) < fTolerance)
			bPass = true;

		sprintf(szBuffer, "EV[%2d] [AX - ramdaX: %20.20f] %s \n", i, fResult, bPass ? "OK" : "NG");
		CUtility::ShowMsg(szBuffer);

		VAX.Finalize();
		VRamdaX.Finalize();
	}
	CUtility::ShowMsg("----------------------------------------\n");
}

/**
	@param lpResult: Lanczos method result
	@param fTolerance: Tolerance for error
	@param nWaveFunctionSize: Wave function counts
*/
void CLanczosResultAudit::AuditResult_WF(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, double fTolerance, unsigned int nWaveFunctionSize)
{
	unsigned int			i, j;
	char					szBuffer[1024];
	bool					bPass;
	CComplex				tempResult;

	if (NULL == lpResult || NULL == lpResult->pWaveFunctions)
		return;

	CUtility::ShowMsg("\n----------------------------------------\nWavefunction Result\n\n");

	for (i = 0; i < lpResult->nEigenValueCount; i++)
	{
		bPass = false;

		tempResult.SetComplexNumber(0, 0);
		for (j = 0; j < nWaveFunctionSize; j++)
		{
			tempResult = tempResult + lpResult->pWaveFunctions[i].GetAt(j);
		}

		if (fabs(1 - tempResult.GetNorm()) < fTolerance)
			bPass = true;

		sprintf(szBuffer, "WF[%2d] sum: [ %20.20f ] %s\n", i, tempResult.GetNorm(), bPass ? "OK" : "NG");
		CUtility::ShowMsg(szBuffer);
	}
	CUtility::ShowMsg("----------------------------------------\n");
}

