/**
	@file		Utility.h
	@date		10/July/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for matrix debugging 
*/
#pragma once

#include "MatrixOperation.h"
#include "LanczosMethod.h"
#include "CommandFileParser.h"
/**
	@class		CUtility
	@date		10/July/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for matrix debugging
*/
class CUtility
{
public:
	CUtility();
	~CUtility();

	static void								ShowDoubleMatrix(double *pMatrix, int m, int n, int startm, int endm, int startn, int endn, char *pszDebugMsg); ///< Show matrix in output debugging windows - Visual studio and Windows DebugView only
	static void								ShowDoubleArray(double *vector, char *pszDebugMsg, int due); ///< Show double array
	static void								ShowDoubleVector(CMatrixOperation::CVector vector, char *pszDebugMsg, int due = -1); /// Show vector class
	static void								ShowComplex(CComplex number, char *pszDebugMsg); ///< Show complex class
	static void								ShowDouble(double number, char *pszDebugMsg); ///< Show one double data
	static void								ShowMsg(char *pszBuffer); ///< Show message
	static void								SaveResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, int nIndex); ///< Show lanczos method result
	static void								SetShow(bool bShow){ m_bShowMsg = bShow; }; ///< Set show message or not
	static void								ShowCSR(CMatrixOperation::CCSR *pCSR, char *pszDebugMsg); ///< Show CSR matrix partialy
	static void								ShowCSR(CMatrixOperation::CCSR *pCSR, int startm, int endm, int startn, int endn, char *pszDebugMsg); ///< Show CSR matrix partialy
	static void								ShowDenseMatrix(CMatrixOperation::CDMatrix *pMatrix, int startm, int endm, int startn, int endn, char *pszDebugMsg, bool bLineFeed = false, bool bShowImaginary = false); ///< Show matrix partialy
	static void								DumpCSR(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex); ///< Dump CSR to text file
/// <Added by jhkang>
	static void								DumpCSR(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex, int nRowPerAtom); ///< Dump CSR to text file
/// <Added by jhkang end>
	static void								DumpCSRBinary(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex); ///< Dump CSR to binary file
	static void								ConvertLower(char *pszBuffer); ///< Convert string to lower case
	static void								getCurrentTime(char *pszBuffer); ///< Get Current time from system
	static void								GetKValues(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, double *pKValue[3]); ///< Calculate K value with K points

private:
	static bool m_bShowMsg; ///< Flag for display message 
};

