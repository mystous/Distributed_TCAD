/**
	@file		TBMS_Solaver.h
	@date		10/Jan/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Launching calculation module
*/
#pragma once
#include "CommandFileParser.h"
#include "MatrixOperation.h"
#include "AtomMapInfo.h"
#include "GeometricShape.h"
#include "LanczosMethod.h"

/**
	@class		CTBMS_Solver
	@date		10/Jan/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class for launching calculation module
*/
class CTBMS_Solver
{
public:
	CTBMS_Solver();
	~CTBMS_Solver();

	static unsigned int						Launching_TBMS_Solver(char *pszInputCommnadFileName, bool bMPI, bool bShowMsg, bool bRemovePrevResult = true); ///< Launching Geomentric construction and Lancsoz method

private:
	static void								getCurrentTime(char *pszBuffer); ///< Get Current time from system
	static void								FinalEvn(CMatrixOperation::CCSR *lpResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, double *pKValue[3], NEIGHBOR_MAP_INFO *lpMapInfo, CGeometricShape *pGeometricShape, bool bMPI); ///< Finalization of enviroment and variables
	static CMatrixOperation::CCSR*			AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI, int &nLBIndex); ///< Allocating CSR memory sapce
	static void 							ApplyPhPotential(double *impurity_position, CMatrixOperation::CCSR *matrix, NEIGHBOR_MAP_INFO mapInfo, bool bUseSplitVector); ///< Applying impurity potential
	
};
