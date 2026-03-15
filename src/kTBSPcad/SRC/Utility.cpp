/**
	@file		Utility.cpp
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Show message and debugging variable
*/
#include "stdafx.h"
#include "Utility.h"
#include <algorithm>
#include "MPIManager.h"

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

#define DUMY_STRING_FOR_COMPLEX_SHOWING "\t\t\t"

using namespace std;
bool CUtility::m_bShowMsg = false;

CUtility::CUtility()
{
}

CUtility::~CUtility()
{
}

/**
	@param pszBuffer: Showing message
*/
void CUtility::ShowMsg(char *pszBuffer)
{
	if (false == m_bShowMsg)
		return;
#ifdef _WIN32
#if _MFC_VER == 0x0C00
	OutputDebugStringA(pszBuffer);
#else// _MFC_VER == 0x0C00
	printf("%s", pszBuffer);
#endif //_MFC_VER == 0x0C00
#else
	printf("%s", pszBuffer);
#endif
}

/**
	@param pMatrix: The matrix that was wanted to show
	@param m: Numbers of row
	@param n: Numbers of column
	@param startm: Start row index that was wanted to show
	@param endm: End row index that was wanted to show
	@param startn: Start column index that was wanted to show
	@param endn: End column index that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
*/
void CUtility::ShowDoubleMatrix(double *pMatrix, int m, int n, int startm, int endm, int startn, int endn, char *pszDebugMsg)
{
	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg("\n");

	for (int i = startm; i < endm; i++)
	{
		char szRow[1024] = "";
		for (int j = startn; j < endn; j++)
		{
			char		szCol[1024];

			sprintf(szCol, "%20.20f ", pMatrix[i*m + j]);
			strcat(szRow, szCol);
		}
		strcat(szRow, "\n");
		ShowMsg(szRow);
	}
}
/**
	@param pMatrix: The matrix that was wanted to show
	@param startm: Start row index that was wanted to show
	@param endm: End row index that was wanted to show
	@param startn: Start column index that was wanted to show
	@param endn: End column index that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
	@param bLineFeed: Has linefeed between row or not
	@param bShowImaginary: Determine show imaginary part or not
*/
void CUtility::ShowDenseMatrix(CMatrixOperation::CDMatrix *pMatrix, int startm, int endm, int startn, int endn, char *pszDebugMsg, bool bLineFeed, bool bShowImaginary)
{
	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg("\n");

	for (int i = startm; i <= endm; i++)
	{
		char szRow[1024] = "";
		for (int j = startn; j <= endn; j++)
		{
			char			szCol[1024];
			CComplex		temppNumber = pMatrix->GetElement(i, j);

			sprintf(szCol, "%10.10f ", temppNumber.GetRealNumber());
			strcat(szRow, szCol);
			if (bShowImaginary)
			{
				sprintf(szCol, "+ %10.10f i ", temppNumber.GetImaginaryNumber());
				strcat(szRow, szCol);
			}
			strcat(szRow, "\t");
		}
		if (bLineFeed)
			strcat(szRow, "\n");
		strcat(szRow, "\n");
		ShowMsg(szRow);
	}
}

/**
	@param pCSR: The matrix that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
	@param startm: Start row index that was wanted to show
	@param endm: End row index that was wanted to show
	@param startn: Start column index that was wanted to show
	@param endn: End column index that was wanted to show
*/
void CUtility::ShowCSR(CMatrixOperation::CCSR *pCSR, int startm, int endm, int startn, int endn, char *pszDebugMsg)
{
	bool						bExisted;
	
	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg("\n");

	for (unsigned int i = startm; i <= (unsigned int)endm; i++)
	{
		char szRow[1024] = "";
		for (unsigned int j = startn; j <= (unsigned int)endn; j++)
		{
			char		szCol[1024];
			CComplex	element = pCSR->GetElement(i, j, bExisted);

			if (bExisted)
				sprintf(szCol, "%3.3f:%3.3f |\t\t", element.GetRealNumber(), element.GetImaginaryNumber());
			else
				sprintf(szCol, "%s |\t\t", DUMY_STRING_FOR_COMPLEX_SHOWING);
			strcat(szRow, szCol);
		}
		strcat(szRow, "\n");
		ShowMsg(szRow);
	}
}

/**
	@param pCSR: The matrix that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
*/
void CUtility::ShowCSR(CMatrixOperation::CCSR *pCSR, char *pszDebugMsg)
{
	bool						bExisted;
	unsigned int				iMax, jMax;

#ifdef _WIN32
	iMax = min(10, pCSR->GetRowCount());
	jMax = min(10, pCSR->GetColumnCount());
#else
	iMax = std::min(10, (int)pCSR->GetRowCount());
	jMax = std::min(10, (int)pCSR->GetColumnCount());
#endif

	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg("\n");

	for (unsigned int i = 0; i < iMax; i++)
	{
		char szRow[1024] = "";
		for (unsigned int j = 0; j < jMax; j++)
		{
			char		szCol[1024];
			CComplex	element = pCSR->GetElement(i, j, bExisted);

			if (bExisted)
				sprintf(szCol, "%3.3f:%3.3f |\t\t", element.GetRealNumber(), element.GetImaginaryNumber());
			else
				sprintf(szCol, "%s |\t\t", DUMY_STRING_FOR_COMPLEX_SHOWING);
			strcat(szRow, szCol);
		}
		strcat(szRow, "\n");
		ShowMsg(szRow);
	}
}

/**
	@param vector: The vector that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
	@param due: Debugger show vector element unti this index
*/
void CUtility::ShowDoubleArray(double *vector, char *pszDebugMsg, int due)
{
	char		szDebug[1024] = "";
	int			i;

	ShowMsg(pszDebugMsg);
	ShowMsg("\n");

	for (i = 0; i < due; i++)
	{
		sprintf(szDebug, "%5d: %20.20f\n", i, vector[i]);
		ShowMsg(szDebug);
	}
}

/**
	@param vector: The vector that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
	@param due: Debugger show vector element unti this index
*/
void CUtility::ShowDoubleVector(CMatrixOperation::CVector vector, char *pszDebugMsg, int due)
{
	char		szDebug[1024] = "";
	int			i, nSize;

	if (-1 == due)
		nSize = vector.GetSize();
	else
		nSize = due;

	ShowMsg(pszDebugMsg);
	ShowMsg("\n");

	for (i = 0; i < nSize; i++)
	{
		sprintf(szDebug, "%5d: %20.20f   + %20.20f i\n", i, vector.GetAt(i).GetRealNumber(), vector.GetAt(i).GetImaginaryNumber());
		ShowMsg(szDebug);
	}
}

/**
	@param number: The complex number that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
*/
void CUtility::ShowComplex(CComplex number, char *pszDebugMsg)
{
	char			szDebug[1024];

	sprintf(szDebug, "       %20.20f   + %20.20f i\n", number.GetRealNumber(), number.GetImaginaryNumber());

	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg(szDebug);
}

/**
	@param number: The number that was wanted to show
	@param pszDebugMsg: Text that was show first at matrix display
*/
void CUtility::ShowDouble(double number, char *pszDebugMsg)
{
	char			szDebug[1024];

	sprintf(szDebug, "       %20.20f \n", number);

	ShowMsg(pszDebugMsg);
	ShowMsg("\n");
	ShowMsg(szDebug);
}

/**
	@param lpResult: Calculated eigenvalue result
	@param nIndex: The index that want to save result
*/
void CUtility::SaveResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, int nIndex)
{
	char			szBuffer[1024];
	FILE			*fpResult;
	unsigned int	i;

	sprintf(szBuffer, "lanczosresult_%d.txt", nIndex);
	if (NULL != (fpResult = fopen(szBuffer, "wt")))
	{
		for (i = 0; i < lpResult->nEigenValueCount; i++)
		{
			sprintf(szBuffer, "%f\n", lpResult->pEigenValues[i]);
			fputs(szBuffer, fpResult);
		}
		fclose(fpResult);
	}
}

/**
	@param pCSR: CSR matrix
	@param pszFileName: Save file name
	@param fAtomIDStartIndex: Start index in shape
*/
void CUtility::DumpCSRBinary(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex)
{
	unsigned int		i, j, nSize;
	FILE				*out;

#ifdef DISABLE_MPI_ROUTINE
	out = fopen(pszFileName, "wb");
#else //DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;

	if (CMPIManager::IsRootRank())
		out = fopen(pszFileName, "wb");
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
		out = fopen(pszFileName, "ab");
	}
#endif //DISABLE_MPI_ROUTINE

	if (NULL == out)
		return;

	nSize = pCSR->GetRowCount();
	for (i = 0; i < nSize; ++i)
	{
		unsigned int	nSubStart = pCSR->m_vectRow[i], nSubEnd = pCSR->m_vectRow[i + 1];

		for (j = nSubStart; j < nSubEnd; ++j)
		{
			double	fTemp;
			int		nTemp = i + (int)(fAtomIDStartIndex * 10);
			fwrite(&nTemp, sizeof(int), 1, out);
			fwrite(&pCSR->m_vectColumn[j], sizeof(int), 1, out);
			fTemp = pCSR->m_vectValueRealBuffer[j];
			fwrite(&fTemp, sizeof(double), 1, out);
			fTemp = pCSR->m_vectValueImaginaryBuffer[j];
			fwrite(&fTemp, sizeof(double), 1, out);
		}
	}
	fclose(out);

#ifndef DISABLE_MPI_ROUTINE
	if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
}

/**
	@param pCSR: CSR matrix
	@param pszFileName: Save file name
	@param fAtomIDStartIndex: Start index in shape
*/
void CUtility::DumpCSR(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex)
{
	unsigned int		i, j, nSize;
	FILE				*out;
	char				szMsg[1024];
	char				szFileName[1024];

	if (false == CMPIManager::IsDeflationRoot())
		return;

#ifdef _WIN32
	_mkdir("result");
	sprintf(szFileName, "result\\%s", pszFileName);
#else
	mkdir("result", 0777);
	sprintf(szFileName, "result/%s", pszFileName);
#endif

#ifdef DISABLE_MPI_ROUTINE
	out = fopen(szFileName, "wt");
#else //DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;

	if( CMPIManager::IsRootRank())
		out = fopen(szFileName, "wt");
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank()-1, &fTemp, 1, &req);
		out = fopen(szFileName, "at");
	}
#endif //DISABLE_MPI_ROUTINE

	if( NULL == out )
		return;

	nSize = pCSR->GetRowCount();
	for(i = 0; i < nSize ; ++ i)
	{
		unsigned int	nSubStart = pCSR->m_vectRow[i], nSubEnd = pCSR->m_vectRow[i + 1];

		for (j = nSubStart; j < nSubEnd; ++ j)
		{
			sprintf(szMsg, "%05d\t%05d\t%40.30f\t%40.30f\n", i + (int)(fAtomIDStartIndex) + 1, 
															pCSR->m_vectColumn[j] + 1, 
															pCSR->m_vectValueRealBuffer[j], 
															pCSR->m_vectValueImaginaryBuffer[j]);
			fputs(szMsg, out);
		}
	}
	fclose(out);

#ifndef DISABLE_MPI_ROUTINE
	if( CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank()+1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
}

/// <Added by jhkang end>
void CUtility::DumpCSR(CMatrixOperation::CCSR *pCSR, char *pszFileName, double fAtomIDStartIndex, int nRowPerAtom)
{
	unsigned int		i, j, nSize;
	FILE				*out;
	char				szMsg[1024];
	char				szFileName[1024];

#ifdef _WIN32
	_mkdir("result");
	sprintf(szFileName, "result\\%s", pszFileName);
#else
	mkdir("result", 0777);
	sprintf(szFileName, "result/%s", pszFileName);
#endif

#ifdef DISABLE_MPI_ROUTINE
	out = fopen(szFileName, "wt");
#else //DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;

	if( CMPIManager::IsRootRank())
		out = fopen(szFileName, "wt");
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank()-1, &fTemp, 1, &req);
		out = fopen(szFileName, "at");
	}
#endif //DISABLE_MPI_ROUTINE

	if( NULL == out )
		return;

	nSize = pCSR->GetRowCount();
	for(i = 0; i < nSize ; ++ i)
	{
		unsigned int	nSubStart = pCSR->m_vectRow[i], nSubEnd = pCSR->m_vectRow[i + 1];

		for (j = nSubStart; j < nSubEnd; ++ j)
		{
			sprintf(szMsg, "%05d\t%05d\t%40.30f\t%40.30f\n", i + (int)(fAtomIDStartIndex*nRowPerAtom) + 1,
															pCSR->m_vectColumn[j] + 1,
															pCSR->m_vectValueRealBuffer[j],
															pCSR->m_vectValueImaginaryBuffer[j]);
			fputs(szMsg, out);
		}
	}
	fclose(out);

#ifndef DISABLE_MPI_ROUTINE
	if( CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank()+1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
}
/// <Added by jhkang end>


/**
	@param pszBuffer[in/out]: Target string to convert to lower case
*/
void CUtility::ConvertLower(char *pszBuffer)
{
	int					i, nLen;

	nLen = strlen(pszBuffer);
	for (i = 0; i < nLen; ++i)
	{
		if (pszBuffer[i] < 'Z')
			pszBuffer[i] += 32;
	}
}

/**
	@param pszBuffer[out]: Charater buffer that want to save string that include time information
*/
void CUtility::getCurrentTime(char *pszBuffer)
{
	time_t			timer;
	struct tm		*t;

	timer = time(NULL);
	t = localtime(&timer);

	sprintf(pszBuffer, "%d:%d:%d", t->tm_hour, t->tm_min, t->tm_sec);
}

/**
	@param lpParam: Option parameters for program launching
	@param pKValue[out]: Buffer for saving k values
*/
void CUtility::GetKValues(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, double *pKValue[3])
{
	double					fInterval[3];
	unsigned int			i, j;

	for( i = 0; i < 3; ++i)
	{
		double				*pfKValueUnit = NULL;
		pKValue[i] = (double*)malloc(sizeof(double)*(unsigned int)lpParam->fKPoints);
		pfKValueUnit = pKValue[i];
		fInterval[i] = (lpParam->fKValueFinal[i] - lpParam->fKValueInit[i]) / (lpParam->fKPoints - 1);
		pfKValueUnit[0] = lpParam->fKValueInit[i];
		if (lpParam->fKPoints > 1 )
			pfKValueUnit[(int)lpParam->fKPoints-1] = lpParam->fKValueFinal[i];
		for( j = 1; j < (unsigned int)lpParam->fKPoints-1 ; ++j )
			pfKValueUnit[j] = pfKValueUnit[j-1] + fInterval[i];
	}
}