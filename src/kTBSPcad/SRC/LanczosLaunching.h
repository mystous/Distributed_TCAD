/**
	@file		LanczosLaunching.h
	@date		10/July/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for matrix debugging
*/
#pragma once

#include "MatrixOperation.h"
#include "LanczosMethod.h"
#include "CommandFileParser.h"

/**
	@class		CLanczosLaunching
	@date		10/July/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for matrix debugging
*/
class CLanczosLaunching
{
public:

	/**
		@struct		LANCZOS_PARAM
		@brief		Structure for Lanczos parameters
	*/
	typedef struct{
		unsigned int					nLanczosIterationCount;
		unsigned int					nCheckEigenvalueInterval;
		unsigned int					nFindingEigenValueCount;
		unsigned int					nMPILevel; ///< MPI Grouping level
		unsigned int					nFindingDegeneratedEVCount; ///< Degenerated eigenvalue count for want to find
		double							fevMin;
		double							fevMax;
		double							fConvergeceCriteria;
		bool							bDoSelectiveReorthogonalization;
		bool							bCalculateEigenVectors;
		bool							bCalculateWaveFunction;
		bool							bSaveResultToFile;
		double							load_in_MIC;
	} LANCZOS_PARAM, *LPLANCZOS_PARAM;


	CLanczosLaunching();
	~CLanczosLaunching();

	static CLanczosMethod::LPEIGENVALUE_RESULT LaunchingLanczos(CMatrixOperation::CCSR *pA, bool bShowMsg, LPLANCZOS_PARAM lpParam, bool bMPI); ///< Lanczos API entry function
};

