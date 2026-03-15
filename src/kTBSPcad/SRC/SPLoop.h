/**
	@file		SPLoop.h
	@date		05/Jan/2016
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Schrodinger-Poisson solver
*/
#pragma once

#include "GeometricShape.h"
#include "ContactGroupInfo.h"
#include "MatrixOperation.h"
#include "LanczosMethod.h"
#include "ConjugateGradientMethod.h"

/**
	@class		CSPLoop
	@date		05/Jan/2016
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Schrodinger-Poisson solver
*/
class CSPLoop
{
public:
	CSPLoop(void);
	CSPLoop(bool bMPI);
	~CSPLoop(void);

	unsigned int								ConstructionGeometric();
	unsigned int								BuildHamiltonian();
	bool										executeSPLoop();
	void										SetParam(CCommandFileParser::LPINPUT_CMD_PARAM lpParam){ m_lpParam = lpParam; };
	void										Prepare();
	void										Finalize();

private:
	void										Initialize();
	bool										MapZBandCB();
	bool										IsSatisfyCriteria();
	void										SolveSchroedinger(double *pVA, double *pEval, double **pWF);
	void										SolvePoisson(CMatrixOperation::CVector *pRHS, CMatrixOperation::CVector *pSolution);
	void										DumpSolution(double *pVsol, double *pQsol, NEIGHBOR_MAP_INFO *nbrmap);
	void										Fermi_Dirac(CMatrixOperation::CVector *pWF, CLanczosMethod::LPEIGENVALUE_RESULT lpResult);
	void										ApplyingPotential(CMatrixOperation::CVector *pVA);
	void										SetInitialPotential(double *potential, double *impurity_position, bool bUseSplitVector);
	void										GetChargeProfile(double *impurity_position, double **WF, CMatrixOperation::CVector *charge);
	LP_CONTACT_GROUP_INFO*						AllocateContactGrp(unsigned int &nRtn);
	CMatrixOperation::CCSR*						AllocateCSR(unsigned int &nRtn, NEIGHBOR_MAP_INFO *lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, CGeometricShape *pGeometricShape, bool bMPI, int &nLBIndex, int nMultipleSize);
	CMatrixOperation::CCSR*						m_pHamiltonian;
	CMatrixOperation::CCSR*						m_pFDMPoisson;
	CGeometricShape								m_SchroedingerGeometric; ///< Geometric construction for Schroedinger
	CGeometricShape								m_PossionGeometric; ///< Geometric construction for Poisson
	bool										m_bMPI;
	CCommandFileParser::LPINPUT_CMD_PARAM		m_lpParam;
	double*										m_pMap;
	NEIGHBOR_MAP_INFO							m_SchroedingerMapInfo;
	NEIGHBOR_MAP_INFO							m_PossionMapInfo;
	double										m_fTotalSurfaceCount;
	CMatrixOperation::CVector                   m_BiasVector;
	ConjugateGradientMethod						m_CG;
	CLanczosMethod								m_Lanczos;
};

