/**
	@file		LanczosResultAudit.h
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Lanczos method result audit class
*/
#pragma once

#include "MatrixOperation.h"
#include "LanczosMethod.h"
#include "CommandFileParser.h"

/**
	@class		CLanczosResultAudit
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Lanczos method result audit class
*/
class CLanczosResultAudit
{
public:
	CLanczosResultAudit();
	~CLanczosResultAudit();

	static void AuditResult_EV(CMatrixOperation::CCSR *pCSR, CLanczosMethod::LPEIGENVALUE_RESULT lpResult, double fTolerance, int nLBIndex); ///< Audit eigen vector
	static void AuditResult_WF(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, double fTolerance, unsigned int nWaveFunctionSize); ///< Audit wave function
	static void SaveResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, bool bCalcuEigenvalue, bool bWaveFunction, double *pKValue, int nRepeatCount); ///< Save eigen values and eigen vector to file
};

