/**
	@file		LanczosMethod.h
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Lanczos method implementation class
*/
#pragma once
#include "Global.h"
#include "MatrixOperation.h"
#ifndef DISABLE_MPI_ROUTINE
#include <mpi.h>
#endif

/**
	@class		CLanczosMethod
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class for doing Lanczos method
*/
class CLanczosMethod
{
public:
	CLanczosMethod(); ///< Constructor
	~CLanczosMethod(); ///< Destructor

	/**
		@struct		EIGENVALUE_RESULT
		@brief		Structure for engienvalue computing
	*/
	typedef struct{
		double								*pEigenValues;
		double								*pDegeneratedEigenValues;
		double								**pEigenVectors;
		unsigned int						nEigenVectorSize;
		CMatrixOperation::CVector	 		*pEigenVectorsForAMatrix;
		unsigned int						nEigenValueCount;
		unsigned int						nDegeneratedEigenValueCount;
		unsigned int						nMaxEigenValueFoundIteration;
		unsigned int						*pEigenValueFoundIteration;
		CMatrixOperation::CVector			*pWaveFunctions;
		unsigned int						nEigenValueCountForMemeory;
		int									*pDegeneratedIndex;
	} EIGENVALUE_RESULT, *LPEIGENVALUE_RESULT;

	/**
		@struct		RESULT_SORT_DATA
		@brief		Structure for eigenvalue result sorting
	*/
	typedef struct{
		double								fEigenValue;
		int									nEigenValueFoundIteration;
		unsigned int						nOriginalIndex;
		unsigned int						nSortIndex;
	} RESULT_SORT_DATA, *LPRESULT_SORT_DATA;

	LPEIGENVALUE_RESULT				DoLanczosMethod(CMatrixOperation::CCSR *pAMatrix, unsigned int nIterationCount, unsigned int nEigenValueCheckInterval, unsigned int nEigenValueCount, double fEigenvalueMin, double fEignevalueMax, double fConvergenceTolerance, bool bReorthogonalization, bool bCalcuEigVector, bool bWaveFunction, double load_in_MIC, CMatrixOperation::CCSR *pmylocalblock = NULL, CMatrixOperation::CCSR *leftlocalblock = NULL, CMatrixOperation::CCSR *rightlocalblock = NULL); ///< Doing lanczos method
	void							SetLBIndex(int nLBIndex){ m_nLBIndex = nLBIndex; };
	int								GetLBIndex(){ return m_nLBIndex; };
	void							SortSolution(LPEIGENVALUE_RESULT lpResult); ///< Sorting computing eigenvalue 
	void							MergeDegeneratedEigenvalues(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, unsigned int nFindingDegeneratedEVCount, CMatrixOperation::CCSR *pA, CMatrixOperation::CCSR *pLocalBlock, CMatrixOperation::CCSR *pLeftBlock, CMatrixOperation::CCSR *pRightBlock); ///< Merging eigenvalue into mater group
	void							RecalcuWaveFunction(CLanczosMethod::LPEIGENVALUE_RESULT lpResult); ///< Recalculating wavefunction after merging degenerated eigenvalues
	static void						SaveLanczosResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, bool bCalcuEigenvalue, bool bWaveFunction, double *pKValue, int nRepeatCount); ///< Saving Lanczos computation result into file
	static void						ShowLanczosResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, bool bCalculateEigenVectors, bool bCalculateWaveFunction, double *pKValue, int nRepeatCount); ///< Showing calculating result into screen
	static void						ShowLanczosWorkingTime(); ///< Showing operation time into screen
	static void						ReleaseResult(LPEIGENVALUE_RESULT lpResult, bool bReleaseStruct); ///< Release memory for lanczos method result
	static void						StopIteration(); ///< Stop lanczos iteration on going state
	static bool						IsAbort(){ return m_bStop; }; ///< Checking is aborting computation flag
	static void						AppendEigenValue(LPEIGENVALUE_RESULT lpResult, double fEigenValue, unsigned int nFindIteration = DEGENERATED_INDEX, bool bInsertFirst = false); ///< Appending eigenvalue into master group if degenerated eigenvalue is finded
	static void						AppendEigenVector(LPEIGENVALUE_RESULT lpResult, CMatrixOperation::CVector *pEigenVector, bool bInsertFirst = false); ///< Appending eigenvector into master group if degenerated eigenvalue is finded
	static bool						CheckingCalculationCondition(bool bCalcuEigenValue, bool bCalcuWaveFunction, unsigned int nDeflationGroup); ///< Checking pre conditions for Lanczos method operation
	static int						ResultCompare(const void *pA, const void *pB); ///< Comparing computing result function for quick sorting
	

private:
	void							InitLanczosVector(); ///< Init lanczos vectors
	void							FinalLanczosVector(); ///< Deallocating lanczos vectors
	void							InitLanczosIterationVariables(CComplex **pAlpha, double **pAlphaReal, double **pBeta, double **pWj, double **pWjm1, double **pWjp1, CMatrixOperation::CVector **pW); ///< Init omega, alpha, beta array
	void							FinalizeLanczosInterationVariable(CComplex *pAlpha, double *pAlphaReal, double *pBeta, double *pWj, double *pWjm1, double *pWjp1, CMatrixOperation::CVector *pW); ///< Deallocating omega, alpha, beta
	LPEIGENVALUE_RESULT				LanczosIteration(); ///< Doing lanczos basic iteration
	void							LanczosIterationLoop(LPEIGENVALUE_RESULT lpResult, CMatrixOperation::CVector *V1, unsigned int nIterationCount, CComplex *pAlpha, double *pAlphaReal, double *pBeta, double *pWj, double *pWjm1, double *pWjp1, bool bMakeEigvVector = false); ///< Doing lanczos basic iteration
	bool							CheckAndDoSelectiveReorthogonalization(int nIterationCount, double *pAlpha, double *pBeta, double *pWj, double *pWjm1, double *pWjp1, double fANorm); ///< Check current state need selective reorthogonalization and do it
	void							CalculateEigenVector(LPEIGENVALUE_RESULT lpResult, CMatrixOperation::CVector V, unsigned int nIterationIndex); ///< Calculate Eigen vector of A Matrix
	void							DoSelectiveReorthogonalization(unsigned int nIterationCount); ///< Do selective reorthogonalization
	bool							DoEigenValueSolving(int nIterationCount, double *pAlpha, double *pBeta, double fANorm, LPEIGENVALUE_RESULT lpResult, bool bFinal); ///< Every user set iteration count calculate eigenvalues
	int								EigenValueSolver(unsigned int nIterationCount, double *pAlpha, double *pBeta, double *pEigenValues, double *pEigenVectors); ///< EigenValue Solving
	int								ConvergenceChecking(int nEigenValueCount, double *pEigenValues, double *pEiegnVectors, double *pConvergedEigenValues, double *pConvergedEigenVectors, double fANorm, double *pBeta, int nIterationCount); ///< Checking convergence criteria
	int								ConvergenceCheckingEx(int nEigenValueCount, double *pEigenValues, double *pEiegnVectors, bool *pbValidEigenValue, double fANorm, double *pBeta, int nIterationCount); ///< Checking convergence criteria
	int								RangeChecking(int nEigenValueCount, double *pEigenValues, double *pEiegnVectors, double *pRangeCheckingEigenValues, double *pRangeCheckingVectors, int nIterationCount); ///< Checking eigenvalue range
	int								SpuriousRitzValueChecking(int nEigenValueCount, double *pEigenValues, double *pEigenVectors, double *pNonSpuriousValues, double *pNonSpuriousVectors, double fANorm, int nIterationCount); ///< Checking spurious values
	int								DistinguishClusterOfEigenvalue(int nEigenValueCount, double *pEigenValues, double *pEigenVectors, double *pNonClustersValues, double *pNonClustersVectors, int nIterationCount); ///< Distinguish clusters values
	int								DistinguishClusterOfEigenvalueEx(int nEigenValueCount, double *pEigenValues, double *pEigenVectors, bool *pbValidEigenValues, int nIterationCount); ///< Distinguish clusters values
	double*							BuildTMatrix(unsigned int nOrder, double *pAlpha, double *pBeta); ///< Building T matrix for solving eigenvalue
	void							InitVariables(); ///< Deallocating member variables
	void							ExtractDoubleValues(double *pTarget, double *pSource, unsigned int nSrcCount, int *pFilter, unsigned int nFilterCount, bool bExclusive); ///< Extract value by condition that described in filter
	void							ExtractDoubleVector(unsigned int nVectorsize, double *pTarget, double *pSource, unsigned int nSrcCount, int *pFilter, unsigned int nFilterCount, bool bExclusive); ///< Extract vectors by condition that described in filter
	bool							InitializeTemporaryArrayAndVector(int nIterationCount); ///< Initialize temporary eigenvalue arrays and vectors
	void							FinalizeTemporaryArrayAndVector(); ///< Finalize temporary eigenvalue arrays and vectors
	void							IntegrateEigenvalues(int nIterationCount, LPEIGENVALUE_RESULT lpResult, unsigned int nCalculatedEigenValueCount, double *pCalcuResult_Value, double *pCalcuResult_Vector); ///< Integrating computing solution during Lanczos method operation
	void							IntegrateEigenvaluesEx(int nIterationCount, LPEIGENVALUE_RESULT lpResult, unsigned int nCalculatedEigenValueCount, unsigned int nCalculatedEigenValueCountBeforeConvergenceCheck, double *pCalcuResult_Value, double *pCalcuResult_Vector, bool *pbValidEigenValue); ///< Integrating computing solution during Lanczos method operation
	void							BuildWaveFunction(LPEIGENVALUE_RESULT lpResult); ///< Building wavefunction
	void							DoResidualCheck(CMatrixOperation::CCSR *pAMatrix, LPEIGENVALUE_RESULT lpResult); ///< Residual checking

	CMatrixOperation::CVector		*m_pV; ///< A member variable for saveing lanczos vectors
	CMatrixOperation::CCSR			*m_pAMatrix; ///< A member variable for reference Hemiltonian matrix
	CMatrixOperation::CCSR			*m_pAMyLocalBlock; ///< A member variable for reference Hemiltonian matrix
	CMatrixOperation::CCSR			*m_pALeftBlock; ///< A member variable for reference Hemiltonian matrix
	CMatrixOperation::CCSR			*m_pARightBoloc; ///< A member variable for reference Hemiltonian matrix
	unsigned int					m_nMatrixSize; ///< A size of Hemiltonian matrix
	unsigned int					m_nIterationCount; ///< A counts of lanczos interation
	unsigned int					m_nEigenValueCheckInterval; ///< A interval for checking T matrix eigenvlaue
	unsigned int					m_nEigenValueCount; ///< A numbers of eigenvlaue that want to calculation
	double							m_fEigenvalueMin; ///< Minimum range of eigenvalue
	double							m_fEignevalueMax; ///< Maxinum range of eigenvalue
	bool							m_bReorthogonalization; ///< Option for doing or not re-orthogonalization
	bool							m_bCalcuEigenvector; ///< Option for doing or not calculating eigen vector
	double							m_fConvergenceTolerance; ///< Convergence checking tolerance
	double							*m_pEigenValues; ///< A temporary eigenvalue array for eig solver
	double							*m_pEigenVectors; ///< A temporary eigenvector array for eig solver
	double							*m_pConvergedEigenValues; ///< A temporary eigenvalue array for converged check function
	double							*m_pConvergedEigenVectors; ///< A temporary eigenvector array for converged check function
	double							*m_pRangeCheckedEigenValues; ///< A temporary eigenvalue array for range check function
	double							*m_pRangeCheckedEigenVectors; ///< A temporary eigenvector array for range check function
	double							*m_pNoneSpuriousValues; ///< A temporary eigenvalue array for spurious value check function
	double							*m_pNoneSpuriousVectors; ///< A temporary eigenvector array for spurious value check function
	double							*m_pNonClustersValues; ///< A temporary eigenvalue array for cluster check function
	double							*m_pNonClustersVectors; ///< A temporary eigenvector array for cluster check function
	int								*m_pRangecheckedIndex; ///< A temporary index array for range check function
	int								*m_pNonSpuriousValueIndex; ///< A temporary index array for Spurious check function
	int								*m_pConvergedIndex; ///< A temporary index array for converged check function
	int								*m_pNonClustersValueIndex; ///< A temporary index array for cluster check function
	bool							*m_pCheckNonClusterValue; ///< A temporary check index array for cluster check function
	double							m_floadMIC; ///< Computing ratio of CPU vs. MIC
	int								m_nLBIndex;

	static bool						m_bStop; ///< Determind stop iteration before end of iteration count
};

