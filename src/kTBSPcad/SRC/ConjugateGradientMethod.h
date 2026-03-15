/**
    @class      Solver
    @date       03/Oct/2015
    @author     Ji-Hoon Kang(jhkang@kisti.re.kr), Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
    @brief      Class for PE_Solver
*/

#pragma once
#include "MatrixOperation.h"
#include "CommandFileParser.h"
#ifndef DISABLE_MPI_ROUTINE
#include <mpi.h>
#endif

/**
    @class      ConjugateGradientMethod
    @date       03/Oct/2015
    @author     Ji-Hoon Kang(jhkang@kisti.re.kr), Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
    @brief      Class for PE_Solver
*/
class ConjugateGradientMethod
{
public:
	ConjugateGradientMethod(); ///< Constructor
	~ConjugateGradientMethod(); ///< Destructor

	void							DoCongugateGradientMethod(CMatrixOperation::CCSR *pAMatrix,
																	CMatrixOperation::CVector *pBVector,
																	CMatrixOperation::CVector *pXVector,
																  CCommandFileParser::LPINPUT_CMD_PARAM lpParam,
                                                                  bool bMPI);
	double							TestCGSolution(CMatrixOperation::CCSR *pAMatrix, CMatrixOperation::CVector *pXVector, CMatrixOperation::CVector *pBVector);
	CMatrixOperation::CVector		*pConvergedSolution;
	void							SetLBIndex(int nLBIndex){ m_nLBIndex = nLBIndex; };
	int								GetLBIndex(){ return m_nLBIndex; };
private:
	int								m_nLBIndex;
};


