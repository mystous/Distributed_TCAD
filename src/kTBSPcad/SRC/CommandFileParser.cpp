/**
	@file		CommandFileParser.cpp
	@date		20/Jun/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Common definition for Solver
*/
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include "CommandFileParser.h"
//#include "KNGeometricShape.h"

#define MAX_INPUTOPTION_HASH_NUMBER		20
#define HASH_SARP						'#'

///< Command file parameter names
char	*g_inputOption[27][MAX_INPUTOPTION_HASH_NUMBER] = {
	/*A*/{ "a_x", "a_y", "a_z", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< A
	/*B*/{ "Band_size", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< B
	/*C*/{ "ConvCriteriaTol", "Check_iteration_period", "CG_ConvCriteriaTol", "Check_CG_iteration_period", "Contact_Origin", "Contact_Size", "Contact_Material", "Contact_Bias", "Contact_Shape", "", "", "", "", "", "", "", "", "", "", "" }, ///< C
	/*D*/{ "Direction", "domain_mat(1)", "domain_orig(1)", "domain_size(1)", "domain_shape(1)", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< D
	/*E*/{ "evmin", "evmax", "Eigenvector_Flag", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< E
	/*F*/{ "Find_eigenvalue_number", "Find_degenerated_ev_number", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< F
	/*G*/{ "Geometry_Origin", "Geometry_Size", "Geometry_Shape", "Geometry_Material", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< G
	/*H*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< H
	/*I*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< I
	/*J*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< J
	/*K*/{ "k_points", "kx", "ky", "kz", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< K
	/*L*/{ "Load_in_MIC", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< L
	/*M*/{ "MatrixFileName", "Matrix_Dimension", "Max_iteration_Number", "MPI_Level", "Max_CG_iteration_Number", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< M
	/*N*/{ "Number_of_nonzero_entries", "neumann_bc_poisson", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< N
	/*O*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< O
	/*P*/{ "periodicity_elec", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< P
	/*Q*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< Q
	/*R*/{ "Reorthogonalization", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< R
	/*S*/{ "Sorting_before_CSR_building", "Save_atom_map", "Save_Hamiltonian", "Structure_type", "Save_contact_bias", "Save_wave_vector", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< S
	/*T*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< T
	/*U*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< U
	/*V*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< V
	/*W*/{ "Wave_Function_Flag", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< W
	/*X*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< X
	/*Y*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< Y
	/*Z*/{ "ZBtoCB_Flag", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }, ///< Z
	/*#1*/{ "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "" }  ///< #123454567890
};

CCommandFileParser::CCommandFileParser()
{
}

CCommandFileParser::~CCommandFileParser()
{
}

/**
	@param pszBuffer: String buffer that want to trim
*/
void CCommandFileParser::TrimString(char *pszBuffer)
{
	char		szTemp[1024], ch;
	int			i, nIndex, nLength = strlen(pszBuffer);

	nIndex = 0;
	for (i = 0; i < nLength; ++i)
	{
		ch = pszBuffer[i];
		if (' ' != ch && '\r' != ch && '\n' != ch && '\t' != ch && '[' != ch && ']' != ch)
			szTemp[nIndex++] = pszBuffer[i];
	}
	szTemp[nIndex] = NULL;
	strcpy(pszBuffer, szTemp);
}

/**
	@param pszBuffer: String buffer that want to trim
*/
void CCommandFileParser::TrimStringEx(char *pszBuffer)
{
	char		szTemp[1024], ch;
	int			i, nIndex, nLength = strlen(pszBuffer);
	
	nIndex = 0;
	for (i = 0; i < nLength; ++i)
	{
		ch = pszBuffer[i];
		if ('\r' != ch && '\n' != ch && '\t' != ch && '[' != ch && ']' != ch)
			szTemp[nIndex++] = pszBuffer[i];
	}
	szTemp[nIndex] = NULL;
	strcpy(pszBuffer, szTemp);
}

/**
	@param pszBuffer: String buffer that want to trim
*/
void CCommandFileParser::TrimSpaceEdge(char *pszBuffer)
{
	char		szTemp[1024], ch;
	int			i, nIndex, nLength = strlen(pszBuffer);

	nIndex = 0;
	for (i = 0; i < nLength; ++i)
	{
		ch = pszBuffer[i];
		if (' ' != ch)
			break;
	}

	for (; i < nLength; ++i)
	{
		ch = pszBuffer[i];
		szTemp[nIndex++] = pszBuffer[i];
	}

	szTemp[nIndex] = NULL;
	strcpy(pszBuffer, szTemp);
}

/**
	@param pszBuffer: String buffer that want to extract parameters
	@param [out] pParam: Buffer for saving parmeters
	@param nParamSize: Count that want to extract
*/
void CCommandFileParser::ExtractParam(char *pszBuffer, double *pParam, int nParamSize)
{
	char		*token = NULL;
	char		strSperate[] = " ";
	int			nCount = 0;

	token = strtok(pszBuffer, strSperate);

	while (token != NULL)
	{
		pParam[nCount++] = atof(token);

		if (nParamSize == nCount)
			break;

		token = strtok(NULL, strSperate);
	}
}

/**
	@param [out] lpParam: Result of parsing
	@param pszOption: String that including options
	@param nHash:  Hash index A to #
	@param nOptIndex: Sub index in save Hash
*/
void CCommandFileParser::SetOptionParam(LPINPUT_CMD_PARAM lpParam, char *pszOption, int nHash, int nOptIndex)
{
	char					szValue[1024] = "";

	GetValueAfterEqualString(pszOption, szValue);

	switch (nHash)
	{
	case 0: ///< A
		switch (nOptIndex)
		{
		case 0:
			lpParam->fUnitcellLength[_X] = atof(szValue);
			break;
		case 1:
			lpParam->fUnitcellLength[_Y] = atof(szValue);
			break;
		case 2:
			lpParam->fUnitcellLength[_Z] = atof(szValue);
			break;
		}
		break;
	case 1: ///< B
		switch(nOptIndex)
		{
		case 0:
			lpParam->nBandSize = atoi(szValue);
			break;
		}
	case 2: ///< C
		switch (nOptIndex)
		{
		case 0:
			lpParam->fConvergeceCriteria = atof(szValue);
			break;
		case 1:
			lpParam->nCheckEigenvalueInterval = atoi(szValue);
			break;
/// <Added by jhkang CG conv. criteria and check interval
        case 2:
            lpParam->fCGConvergenceCriteria = atof(szValue);
            break;
        case 3:
            lpParam->nCheckCGInterval = atoi(szValue);
            break;
		case 4:
			{
                double				param[3];
                unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

                TrimStringEx(szValue);
                TrimSpaceEdge(szValue);
                ExtractParam(szValue, param, 3);
                lpParam->fContactOrigin[nSubIndex - 1][_X] = param[0];
                lpParam->fContactOrigin[nSubIndex - 1][_Y] = param[1];
                lpParam->fContactOrigin[nSubIndex - 1][_Z] = param[2];
                lpParam->nContactNumber = nSubIndex;
			}
			break;
		case 5:
			{
                double				param[3];
                unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

                TrimStringEx(szValue);
                TrimSpaceEdge(szValue);
                ExtractParam(szValue, param, 3);
                lpParam->fContactLength[nSubIndex - 1][_X] = param[0];
                lpParam->fContactLength[nSubIndex - 1][_Y] = param[1];
                lpParam->fContactLength[nSubIndex - 1][_Z] = param[2];
			}
			break;
		case 6:
			{
				unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

				TrimString(szValue);
				strcpy(lpParam->szContactMaterial[nSubIndex - 1], szValue);
			}
			break;
		case 7:
			{
				unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

				lpParam->fContactBias[nSubIndex - 1] = atof(szValue);
			}
			break;
		case 8:
			{
				unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

				TrimString(szValue);
				strcpy(lpParam->szContactShape[nSubIndex - 1], szValue);

				if (!strcmp(lpParam->szContactShape[nSubIndex - 1], "Box"))
					lpParam->nContactShape[nSubIndex - 1] = BOX_CONTACT;
				else if (!strcmp(lpParam->szContactShape[nSubIndex - 1], "Circle"))
					lpParam->nContactShape[nSubIndex - 1] = CIRCLE_CONTACT;
			}
			break;

/// <Added by jhkang end>
		}
		break;
	case 3: ///< D
		switch (nOptIndex)
		{
		case 0:
			{
				  double	param[3];

				  TrimStringEx(szValue);
				  TrimSpaceEdge(szValue);
				  ExtractParam(szValue, param, 3);
				  lpParam->fDirection[_X] = param[0];
				  lpParam->fDirection[_Y] = param[1];
				  lpParam->fDirection[_Z] = param[2];
				  lpParam->nDirectionSingle = 100 * (int)param[0];
				  lpParam->nDirectionSingle += (10 * (int)param[1]);
				  lpParam->nDirectionSingle += (int)param[2];
				  if (100 != lpParam->nDirectionSingle)
					  lpParam->bNeedRotate = true;
				  else
					  lpParam->bNeedRotate = false;
			}
			break;
		case 1:
			/*TrimString(szValue);
			strcpy(lpParam->szDomainMat, szValue);*/
			break;
		case 2:
			break;
		case 3:
			break;
		}
	case 4:	 ///< E
		switch (nOptIndex)
		{
		case 0:
			lpParam->fevMin = atof(szValue);
			break;
		case 1:
			lpParam->fevMax = atof(szValue);
			break;
		case 2:
			lpParam->bCalculateEigenVectors = atoi(szValue) == 1 ? true : false;
			break;
		}
		break;
	case 5: ///< F
		switch (nOptIndex)
		{
		case 0:
			lpParam->nFindingEigenValueCount = atoi(szValue);
			break;
		case 1:
			lpParam->nFindingDegeneratedEVCount = atoi(szValue);
			break;
		}
		break;
	case 6: ///< G
		switch (nOptIndex)
		{
		case 0:
			{
				  double				param[3];
				  unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

				  TrimStringEx(szValue);
				  TrimSpaceEdge(szValue);
				  ExtractParam(szValue, param, 3);
				  lpParam->fOrigin[nSubIndex - 1][_X] = param[0];
				  lpParam->fOrigin[nSubIndex - 1][_Y] = param[1];
				  lpParam->fOrigin[nSubIndex - 1][_Z] = param[2];
			}
			break;
		case 1:
			{
				  double				param[3];
				  unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);

				  TrimStringEx(szValue);
				  TrimSpaceEdge(szValue);
				  ExtractParam(szValue, param, 3);
				  lpParam->fShapeLength[nSubIndex - 1][_X] = param[0];
				  lpParam->fShapeLength[nSubIndex - 1][_Y] = param[1];
				  lpParam->fShapeLength[nSubIndex - 1][_Z] = param[2];
				  lpParam->nSubDomainNumber = nSubIndex - 1;
			}
			break;
		case 2:
			{
				unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);
				  
				TrimString(szValue);
				strcpy(lpParam->szShape[nSubIndex - 1], szValue);
				if (!strcmp(lpParam->szShape[nSubIndex - 1], "Box"))
					lpParam->nShape[nSubIndex - 1] = BOX_SHAPE;
				else if (!strcmp(lpParam->szShape[nSubIndex - 1], "Cylinder"))
					lpParam->nShape[nSubIndex - 1] = CYLINDER_SHAPE;
				break;
			}
		case 3:
			{
				unsigned int			nSubIndex = ExtractOptionIndex(pszOption, nHash, nOptIndex);
				
				TrimString(szValue);
				strcpy(lpParam->szDomainMat[nSubIndex - 1], szValue);
				break;
			}
		}
		break;
	case 10: ///< K
		switch (nOptIndex)
		{
		case 0:
			lpParam->fKPoints = atoi(szValue);
			break;
			case 1:
			{
				double	param[2];
				TrimStringEx(szValue);
				TrimSpaceEdge(szValue);
				ExtractParam(szValue, param, 2);
				lpParam->fKValueInit[0] = param[0];
				lpParam->fKValueFinal[0] = param[1];
			}
			break;
			case 2:
			{
				double	param[2];
				TrimStringEx(szValue);
				TrimSpaceEdge(szValue);
				ExtractParam(szValue, param, 2);
				lpParam->fKValueInit[1] = param[0];
				lpParam->fKValueFinal[1] = param[1];
			}
			break;
			case 3:
			{
				double	param[2];
				TrimStringEx(szValue);
				TrimSpaceEdge(szValue);
				ExtractParam(szValue, param, 2);
				lpParam->fKValueInit[2] = param[0];
				lpParam->fKValueFinal[2] = param[1];
			}
			break;
		}
		break;
	case 11: ///< L
		switch (nOptIndex)
		{
		case 0:
			lpParam->load_in_MIC = atof(szValue);
			break;
		}
		break;
	case 12: ///< M
		switch (nOptIndex)
		{
		case 0:
			TrimString(szValue);
			strcpy(lpParam->szDataFileName, szValue);
			break;
		case 1:
			lpParam->nMatrixDemension = atoi(szValue);
			break;
		case 2:
			lpParam->nLanczosIterationCount = atoi(szValue);
			break;
		case 3:
			lpParam->nMPILevel = atoi(szValue);
			break;
/// <Added by jhkang>
        case 4:
            lpParam->nCGIterationCount = atoi(szValue);
            break;
/// <Added by jhkang end>
		}
		break;
	case 13: ///< N
		switch (nOptIndex)
		{
		case 0:
			lpParam->nMatrixNonzeroElementCount = atoi(szValue);
			break;
/// <Added by jhkang>
        case 1:
			{
				  double	param[3];

				  TrimStringEx(szValue);
				  TrimSpaceEdge(szValue);
				  ExtractParam(szValue, param, 3);
				  lpParam->bConsiderNeumannBoundaryCondition[_X] = param[0] == 1. ? true : false;
				  lpParam->bConsiderNeumannBoundaryCondition[_Y] = param[1] == 1. ? true : false;
				  lpParam->bConsiderNeumannBoundaryCondition[_Z] = param[2] == 1. ? true : false;
			}
			break;
/// <Added by jhkang end>
		}
		break;
	case 15: ///< P
		switch (nOptIndex)
		{
		case 0:
			{
				  double	param[3];

				  TrimStringEx(szValue);
				  TrimSpaceEdge(szValue);
				  ExtractParam(szValue, param, 3);
				  lpParam->bConsiderBoundaryCondition[_X] = param[0] == 1. ? true : false;
				  lpParam->bConsiderBoundaryCondition[_Y] = param[1] == 1. ? true : false;
				  lpParam->bConsiderBoundaryCondition[_Z] = param[2] == 1. ? true : false;
			}
			break;
		}
		break;
	case 17: ///< R
		switch (nOptIndex)
		{
		case 0:
			lpParam->bDoSelectiveReorthogonalization = atoi(szValue) == 1 ? true : false;
			break;
		}
		break;
	case 18: ///< S
		switch (nOptIndex)
		{
		case 0:
			lpParam->bSortBeforeCSRBuilding = atoi(szValue) == 1 ? true : false;
			break;
		case 1:
			lpParam->bSaveMapFile = atoi(szValue) == 1 ? true : false;
			break;
		case 2:
			lpParam->bSaveHamiltonian = atoi(szValue) == 1 ? true : false;
			break;
		case 3:
			TrimString(szValue);
			strcpy(lpParam->szStructureType, szValue);
			break;
		case 4:
			lpParam->bSaveContactBiasVector = atoi(szValue) == 1 ? true : false;
			break;
		case 5:
			lpParam->bSaveWaveVector = atoi(szValue) == 1 ? true : false;
			break;
		}
		break;
	case 20: ///< U
		switch (nOptIndex)
		{
		case 0:
			lpParam->bUsingCubeModel = atoi(szValue) == 1 ? true : false;
			if ( lpParam->bUsingCubeModel )
				lpParam->bNeedRotate = false;
			break;
		}
	case 22: ///< W
		switch (nOptIndex)
		{
		case 0:
			lpParam->bCalculateWaveFunction = atoi(szValue) == 1 ? true : false;
			break;
		}
		break;
	case 25: ///< Z
		switch (nOptIndex)
		{
		case 0:
			lpParam->bMappingZBtoCB = atoi(szValue) == 1 ? true : false;
			break;
		}
		break;
	}

}

/**
	@param pszOption: String that include parameter
	@param [out] pszValue: Data buffer for saving option value
*/
void CCommandFileParser::GetValueAfterEqualString(char *pszOption, char *pszValue)
{
	strcpy(pszValue, strrchr(pszOption, '=') + 1);;
}

/**
	@param pszInputCommnadFileName: Command file name
*/
CCommandFileParser::LPINPUT_CMD_PARAM CCommandFileParser::ParsingInputCommand(char *pszInputCommnadFileName)
{
	LPINPUT_CMD_PARAM				lpRtn = NULL;
	FILE							*opt = NULL;
	char							szBuffer[1024];
	int								nHash;
	int								i;

	int						k = 0;

	opt = fopen(pszInputCommnadFileName, "rt");
	if (NULL == opt)
		return lpRtn;


	lpRtn = (LPINPUT_CMD_PARAM)malloc(sizeof(INPUT_CMD_PARAM));
	memset(lpRtn, NULL, sizeof(INPUT_CMD_PARAM));
	strcpy(lpRtn->szDataFileName, pszInputCommnadFileName);
	InitData(lpRtn);

	while (fgets(szBuffer, 1024, opt))
	{
		nHash = (int)szBuffer[0];

		if (HASH_SARP == nHash)
			continue;

		if (nHash >= 48 && nHash <= 57)
		{
			nHash = 26;
		}
		else
		{
			nHash -= 65;
			if (nHash > 26)
				nHash -= 32;
		}

		if (nHash < 0 || nHash > 26)
			continue;

		for (i = 0; i < MAX_INPUTOPTION_HASH_NUMBER; i++)
		{
			if (0 == strlen(g_inputOption[nHash][i]))
				continue;

			if (!strncmp(g_inputOption[nHash][i], szBuffer, strlen(g_inputOption[nHash][i])))
			{
				SetOptionParam(lpRtn, szBuffer, nHash, i);
				break;
			}
		}
	}

	fclose(opt);

	return lpRtn;
}

/**
	@param lpParam: parameter structure for initialization
*/
void CCommandFileParser::InitData(LPINPUT_CMD_PARAM lpParam)
{
	lpParam->nMPILevel = 1;
	lpParam->nFindingDegeneratedEVCount = 1;
	lpParam->load_in_MIC = 0;
}

/**
	@param pszBuffer: Target string
	@param nHash: Hash value 
	@param nOptIndex: Option index
*/
unsigned int CCommandFileParser::ExtractOptionIndex(char *pszBuffer, int nHash, int nOptIndex)
{
	int						nStart = strlen(g_inputOption[nHash][nOptIndex]) + 1;
	char					szNumber[10];
	unsigned int			nLastIndex, i;

	nLastIndex = 99999;
	for (i = nStart; i < strlen(pszBuffer); ++i)
	{
		if (')' == pszBuffer[i])
		{
			nLastIndex = i;
			break;
		}
	}

	if (99999 == nLastIndex)
		return 0;
	
	strncpy(szNumber, pszBuffer + nStart,  nLastIndex - nStart);
	szNumber[nLastIndex - nStart] = NULL;
	if (0 == strlen(szNumber))
		return 0;
	else
		return atoi(szNumber);
}