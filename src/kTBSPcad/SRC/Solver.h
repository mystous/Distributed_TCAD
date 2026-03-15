/**
    @class      Solver
    @date       03/Oct/2015
    @author     Ji-Hoon Kang(jhkang@kisti.re.kr), Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
    @brief      Class for PE Solver
*/

#pragma once
#include <string>
#include <vector>
#include "CommandFileParser.h"
#include "MatrixOperation.h"
#include "AtomMapInfo.h"
#include "GeometricShape.h"
#include "LanczosMethod.h"
#include "ConjugateGradientMethod.h"

/**
    @class      Solver
    @date       03/Oct/2015
    @author     Ji-Hoon Kang(jhkang@kisti.re.kr), Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
    @brief      Class for PE Solver
*/

class Solver
{
public:
	Solver();
	~Solver();

   	static unsigned int			    		Launching_PE_Solver(char *pszInputCommnadFileName, bool bMPI, bool bShowMsg); ///< Launching Geomentric construction and Poisson solver

private:
	static CMatrixOperation::CCSR*			AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI); ///< Allocating CSR memory sapce
	static LP_CONTACT_GROUP_INFO*		    AllocateContactGrp(unsigned int &nRtn, CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Allocating CSR memory sapce
	static void                             DumpSolution(NEIGHBOR_MAP_INFO *lpMapInfo, CMatrixOperation::CVector *pSolution);
	static double                           TestSolution(CMatrixOperation::CCSR *pAMatrix, CMatrixOperation::CVector *pXVector, CMatrixOperation::CVector *pBVector); // Return NORM (A*X - B);
	static void								FinalEvn(CMatrixOperation::CCSR *lpResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, double *pKValue[3], NEIGHBOR_MAP_INFO *lpMapInfo, CGeometricShape *pGeometricShape, bool bMPI); ///< Finalization of enviroment and variables
	static int								m_nLBIndex;
};
