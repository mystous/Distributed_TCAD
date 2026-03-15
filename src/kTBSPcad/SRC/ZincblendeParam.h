/**
	@file		ZincblendeParam.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoo Ryu(elec1020@gmail.com)
	@brief		Class for calculating zincblend parameter
*/
#pragma once
#include "MatrixOperation.h"
#include "GeometricParameter.h"

/**
	@class		CZincblendeParam
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoo Ryu(elec1020@gmail.com)
	@brief		Class for calculating zincblend parameter
*/
class CZincblendeParam
{
public:
	CZincblendeParam();
	~CZincblendeParam();

	void									BuildZincblendParam(GEO_PARAMETER &parameter); ///< Calculating zincblend parameter


	int										m_nAtomBonds; ///< Atom count
	CMatrixOperation::CDMatrix				m_matrixCoord; ///< Matrix for coordination 

	int										m_nBasisVectors; ///< 
	CMatrixOperation::CDMatrix				m_matrixBasis_Vector;
	
	CMatrixOperation::CDMatrix				m_matrixType1_Bond_Vector;
	CMatrixOperation::CDMatrix				m_matrixType2_Bond_Vector;
	CMatrixOperation::CDMatrix				m_matrixBond_Vector;

	CMatrixOperation::CDMatrix				m_matrixCrystal_Original_Axis;

	
private:
	void									BuildCoord();
	void									BuildBasisVector();
	void									BuildType1Bond();
	void									BuildType2Bond();
	void									BuildBondVector();
	void									BuildCrystalOriginalAxis();
	void									CalculateLatticeCoonstants(GEO_PARAMETER &parameter);
	void									BuildMatrix(int nRowCount, int nColumnCount, CMatrixOperation::CDMatrix *pMatrix, double parameterBuffer[4][3]);

};

