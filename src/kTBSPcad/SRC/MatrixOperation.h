/**
	@file		MatrixOperation.h
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Collection of vector and matrix operation
*/

#pragma once

#include "Complex.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <iostream>
#include <vector>

/**
	@class		CMatrixOperation
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class include matrix operations, matrix data type and related data
*/
class CMatrixOperation
{
public:

	class CDMatrix;

	typedef std::vector<double>			double_vector_t;
	typedef std::vector<unsigned int>		uint_vector_t;

	/**
		@struct		CSR_ELEMENT_DATA
		@brief		CSR element data
	*/
	typedef struct{
		int				nRow;
		int				nColumn;
		double			fReal;
		double			fImaginary;
	} CSR_ELEMENT_DATA, *LPCSR_ELEMENT_DATA;

	/**
		@struct		FILL_MATRIX_DATA
		@brief		Hamiltonian building data
	*/
	typedef struct{
		int								nColumnIndex;
		CMatrixOperation::CDMatrix		*pMatrix;
	} FILL_MATRIX_DATA, *LPFILL_MATRIX_DATA;

	/**
		@class		CKNVector
		@date		27/May/2014
		@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
		@brief		This class for describing vector for Lanczos method
	*/
	class CVector{
	public:
		CVector(); ///< Constructor
		~CVector(); ///< Destructor

		typedef struct{
			double		fReal;
			double		fImaginary;
		} VECTOR_ELEMENT, *LPVECTOR_ELEMENT;
		
		void						SetSize(unsigned int nSize); ///< Set Vector elements size
		unsigned int				GetSize(){ return m_nValueCount; } ///< Return Vector elements size
		void						SetAt(unsigned int nIndex, CComplex value); ///< Set element value in specific index, Call by value
		void						SetAtEx(unsigned int nIndex, CComplex *pValue); ///< Set element value in specific index, Call by reference
		void						SetAt(unsigned int nIndex, double fReal, double fImaginary); ///< Set element value in specific index
		CComplex					GetAt(unsigned int nIndex); ///< Get element value from specific index
		CComplex*					GetAtPt(unsigned int nIndex); ///< Get element value from specific index
		void						ResetValue(); ///< Reset every element to zero

		void						ScalarMultiple(CComplex Scalar); ///< Scalar multiple operation
		void						ScalarMultiple(double fScalar); ///< Scalar multiple operation
		void						ScalarDivision(CComplex Scalar); ///< Scalar division operation
		void						ScalarDivision(double fScalar); ///< Scalar division operation
		void						BuildRandomVector(); ///< Building vector that has random value elements
		void						Normalize(bool bMPI = false); ///< Normalize vector with norm
		double						GetNorm(bool bMPI = false); ///< Getting norm of vector
		void						MinusVector(CVector *vector); ///< Do minus operation between vectors
		void						PlusVector(CVector *vector); ///< Do plus operation between vectors
		void						ScalarMultiThanMinusVector(double fScalar, CVector *vector); ///< Do minus operation after scalar multiple to operand between vectors
		void						ReorthogonalizationVector(CVector *pVector, CComplex complex); ///< Do reorthogonalization
		void						Finalize(); ///< Free allocated memory for vector elements
		bool						InsertVector(unsigned int nStartIndex, CMatrixOperation::CVector *pVector);
		bool						Serialize(double *pBuffer, bool bStore); ///< Serialize vector

		CComplex					operator*(CVector & vector); ///< operation overload for dot product with reference parameter
		CComplex					operator*(CVector * vector); ///< operation overload for dot product with pointer parameter
		CVector						operator-(CVector & vector); ///< operation overload for vector minus operation with reference parameter
		CVector						operator-(CVector * vector); ///< operation overload for vector minus operation with pointer parameter
		CVector						operator+(CVector & vector); ///< operation overload for vector plus operation with reference parameter
		CVector						operator+(CVector * vector); ///< operation overload for vector plus operation with pointer parameter
		void						operator=(CVector &vector); ///< operation overload for subsitution with reference parameter
		void						operator=(CVector *vector); ///< operation overload for subsitution with pointer parameter
		
	private:
		double_vector_t 				m_vectValueRealBuffer; ///< A member variable for saving none zero elements
		double_vector_t					m_vectValueImaginaryBuffer; ///< A member variable for saving none zero elements
		unsigned int					m_nValueCount; ///< A numbers of elements
		CComplex						m_rtnTemp; ///< Temporary variable for return value

		friend class CLanczosMethod;
		friend class CMatrixOperation;
		friend class CMPIManager;
		friend class CSPLoop;
	};

	/**
		@class		CDMatrix
		@date		21/Nov/2014
		@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
		@brief		Data and operation representation of Matrix
	*/
	class CDMatrix{
	public:
		CDMatrix(); ///< Constructor
		~CDMatrix(); ///< Destructor
		
		enum APPEND_DRIECTION { ROW_DIRECTION, COLUMN_DIRECTION };

		bool						BuildMatrixFirst(unsigned int nRow, unsigned int nColumn); ///< Building matrix elements
		bool						SetElement(unsigned int nRow, unsigned int nColumn, CComplex element); ///< Set matrix elements value
		bool						SetElement(unsigned int nRow, unsigned int nColumn, double fRealNumber, double fImageNumber); ///< Set matrix elements value
		void						AppendMatrix(APPEND_DRIECTION direction, unsigned int nCount); ///< Appending matrix with direction
		unsigned int				GetRowCount(){ return m_nRowCount; } ///< Get matrix row counts
		unsigned int				GetColumnCount(){ return m_nColumnCount; } ///< Get matrix column counts
		bool						SetDiagonal(CVector vector); ///< Set diagonal elements
		CComplex					GetElement(unsigned int nRowIndex, unsigned int nColumnIndex); ///< Get matrix element with row, column index
		bool						SetColumnElement(CVector vector, unsigned int nColumnIndex); ///< Set matrix column 
		bool						SetRowElement(CVector vector, unsigned int nRowIndex); ///< Set matrix element with row, column index
		bool						SetElement(unsigned int nRowStart, unsigned int nColumnStart, unsigned int nSrcRowStart, unsigned int nSrcColumnStart, unsigned int nSrcRowCount, unsigned int nSrcColumnCount, CDMatrix matrix); ///< Set elements with arrange information
		void						ScalarMultiple(CComplex Scalar); ///< Scalar multiple operation
		void						ScalarMultiple(double fScalar); ///< Scalar multiple operation
		bool						GetRowByVector(unsigned int nRowIndex, CMatrixOperation::CVector *pVector); ///< Get row elements
		bool						GetColumnByVector(unsigned int nColumnIndex, CMatrixOperation::CVector *pVector); ///< Get column elements
		bool						GetSmallMatrix(unsigned int nRowStartIndex, unsigned int nColumnStartIndex, unsigned int nRowCount, unsigned int nColumnCount, CMatrixOperation::CDMatrix *pMatrix); ///< Get matrix from large matrix
		void						ScalarDivision(double fScalar); ///< Scalar division operation
		bool						TrnasPos(); ///< Transpos matrix

		void						operator=(CDMatrix &matrix); ///< operation overload for subsitution with reference parameter
		void						operator=(CDMatrix *matrix); ///< operation overload for subsitution with pointer parameter
		void						operator+=(CDMatrix &matrix); ///< operation overload for adding with reference parameter
		void						operator+=(CDMatrix *matrix); ///< operation overload for adding with pointer parameter

	private:
		std::vector<CComplex>		m_vectValueBuffer; ///< A member variable for saving none zero elements
		unsigned int				m_nRowCount; ///< A numbers of row
		unsigned int				m_nColumnCount; ///< A numbers of column
	};

	/**
		@class		CCSR
		@date		27/May/2014
		@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
		@brief		Data and operation representation of CSR(Compressed Sparse Row)
		@warning	This class using none-zero base index. 
	*/
	class CCSR{
	public:
		CCSR(); ///< Constructor
		~CCSR(); ///< Destructor

		enum OPERATION_TYPE			{ PLUS, MINUS, MULTIPLE, DIVISION };

		unsigned int				GetNoneZeroCount(){ return m_nValueCount; } ///< Getting numbers of none zero elements
		unsigned int				GetRowCount(){ return m_nRowCount; }; ///< Getting row size of matrix
		unsigned int				GetColumnCount(){ return m_nColumnCount; }; ///< Getting column size of matrix
		unsigned int				GetRowIndexNo(unsigned int nIndex); ///< Getting Row information data by index
		unsigned int				GetColIndexNo(unsigned int nIndex); ///< Getting Column information data by index
		CComplex*					GetValue(unsigned int nIndex); ///< Getting none zero element value by index
		CComplex					GetElement(unsigned int nRow, unsigned int nColumn, bool &bResult); ///< Get Element by index
		void						Finalize(); ///< Deallocating memory for member variable
		void						ExpandMatrix(unsigned int nMulti, bool bRow, bool bColumn); ///< Expand matrix order
		bool						SetAt(CComplex number, unsigned int nRow, unsigned int nColumn); ///< Set element to specific index
		bool						InsertRowBefore(unsigned int nRow); ///< Insert row before specific row index
		bool						InsertRowAtEnd(); ///< Insert row after last row
		bool						InsertColumnBefore(unsigned int nColumn); ///< Insert column before specific column index
		bool						InsertColumnAtEnd(); ///< Insert column after last column
		CCSR*						SplitCSR(int nStart, int nEnd); ///< Split CSR to MPI slave
		void						BuildDataBuffer(); ///< Allocating memory for class member variable 
		void						SetRowCount(unsigned int nRow){ m_nRowCount = nRow; } ///< Settting row size of matrix
		void						SetColumnCount(unsigned int nColumn){ m_nColumnCount = nColumn; } ///< Settting column size of matrix
		bool						InsertMatrix(unsigned int nRow, unsigned int nColumn, unsigned int nRowStart, unsigned int nColumnStart, unsigned int nRowCount, unsigned int nColumnCount, CMatrixOperation::CDMatrix *pMatrix, bool bCopyZero); ///< Set element by reference matrix
		bool						PushMatrix(unsigned int nRow, unsigned int nColumn, unsigned int nRowStart, unsigned int nColumnStart, unsigned int nRowCount, unsigned int nColumnCount, CMatrixOperation::CDMatrix *pMatrix, bool bCopyZero); ///< Set element by reference matrix to end of buffer
		bool						PushMatrixConcurrent(unsigned int nRow, CMatrixOperation::LPFILL_MATRIX_DATA lpData, bool bCopyZeroOnSite); ///< Pushing matrix into CSR several sub matrixs
		/// <Added by jhkang>
		bool						PushMatrixConcurrentPE(unsigned int nRow, CMatrixOperation::LPFILL_MATRIX_DATA lpData, bool bCopyZeroOnSite);
		/// <Added by jhkang end>
		bool						ElementScalarMultiple(unsigned int nRow, unsigned int nColumn, CComplex Scalar); ///< Scalar multiple operation
		bool						ElementScalarMultiple(unsigned int nRow, unsigned int nColumn, double fScalar); ///< Scalar multiple operation
		bool						AreaScalarMultiple(unsigned int nRowStart, unsigned int nRowCount, unsigned int nColumnStart, unsigned int nColumnCount, CComplex Scalar); ///< Scalar multiple operation to specific area
		bool						DiagonalOperation(CVector *pOperand, OPERATION_TYPE type, bool bUseSplitVector); ///< To diagonal element do operation
		bool						DiagonalOperation(double *pOperand, unsigned int nSize, OPERATION_TYPE type, bool bUseSplitVector); ///< To diagonal element do operation
		void						SetFirstRowIndex(double fFirstIndex){ m_fFirstRowIndex = fFirstIndex; }; ///< Set first row index
		double						GetFirstRowIndex(){ return m_fFirstRowIndex; } ///< Get first row index
		void						PushNoneZeroValue(double fRealValue, double fImaginaryValue, unsigned int nRow, unsigned int nCol); ///< Saving none zero value
		void						FinishPush(); ///< Insert end index of none zero value index
		bool						ConvertDoubleArray(unsigned int *pRowPtr, unsigned int *pColIndex, double *pNNZValueReal, double *pNNZValueImaginary, unsigned int nNNZSize, unsigned int nRowSize, unsigned int nColSize, unsigned int nFirstIndex, bool bZerobase); ///< Convering general CSR format to CSR
		CVector						operator*(CVector & vector); ///< operation overload for matrix and vector multiple operation with reference parameter
		CVector						operator*(CVector * vector); ///< operation overload for matrix and vector multiple operation with pointer parameter

		static unsigned int			MAX_INDEX; ///< constant variable for row that has no element
		unsigned int				nComponentsFirstUnitCell; ///< Atom counts for interoperaton with previous node
		unsigned int				nComponentsLastUnitCell; ///< Atom counts for interoperaton with next node		

	private:
		void						DumpCSR(const char *pstrFileName); ///< For debugging save CSR into file
		void						IncreaseNoneZeroCount(); ///< Increasing saved none zero elements count
		bool						IsNonzeroElement(unsigned int nRow, unsigned int nColumn, unsigned int &nIndex); ///< Checking given index element has nonzero value or not
		unsigned int				GetNextNonzeroValueIndex(unsigned int nRow, unsigned int nColumn); ///< Get next index of given row, column index
		bool						GetNextRowIndexValue(unsigned int nRowFrom, unsigned int &nValueIndex); ///< Get row index value finding from nRowFrom to end
		void						IncreaseRowIndex(unsigned int nRowFrom); ///< Increase m_nRowCount array value + 1 from nRowFrom. It means at m_nRowCount element has been inserted.

		unsigned int				m_nValueCount; ///< Numbers of none zero elements
		unsigned int				m_nValueStackCount; ///< Currently saved none zero value count
		double_vector_t				m_vectValueRealBuffer; ///< A member variable for saving none zero elements
		double_vector_t				m_vectValueImaginaryBuffer; ///< A member variable for saving none zero elements
		unsigned int				m_nRowCount; ///< A numbers of row
		unsigned int				m_nColumnCount; ///< A numbers of column
		uint_vector_t				m_vectRow; ///< A member variable for saving row information
		uint_vector_t				m_vectColumn; ///< A member variable for saving column information
		double						m_fFirstRowIndex; ///< First row index in this node
		CComplex					m_rtnTemp; ///< Temporary variable for return

		friend class CMatrixOperation;
		friend class CUtility;
		friend class CTBMS_Solver;
		friend class CMatrixOperation;
		friend class CLanczosLaunching;
		friend class CSPLoop;
	};

public:
	CMatrixOperation(); ///< Constructor
	~CMatrixOperation(); ///< Destructor
	
	static CMatrixOperation::CCSR * BuildCSRFromOneDimArray(double *pReal, double *pImaginary, unsigned int nRowOrder, unsigned int nColumnOrder); ///< Building CSR from one dimension array
	static CMatrixOperation::CCSR * BuildCSRFromFileTemp(FILE *fDataFile, unsigned int nRowOrder, unsigned int nColumnOrder, int nDataCount); ///< Building CSR from file using double, double, double, double order
	static CMatrixOperation::CCSR * BuildCSRFromFile_(FILE *fDataFile, unsigned int nRowOrder, unsigned int nColumnOrder, int nDataCount); ///< Building CSR from file using int, int, double, double order
	static CMatrixOperation::CCSR * BuildCSRFromFileUnsortdata(FILE *fDataFile, unsigned int nRowOrder, unsigned int nColumnOrder, int nDataCount); ///< uilding CSR form file and before building CSR sorting data
	static void FreeCSR(CMatrixOperation::CCSR *pCSR); ///< Deallocating CSR memory
	static void DumpCSR(CMatrixOperation::CCSR *pCSR, const char *pstrFileName){ pCSR->DumpCSR(pstrFileName); } ///< For dubugging save CSR information into file

	static void AllocateLocalCSR(CMatrixOperation::CCSR **mine, CMatrixOperation::CCSR **left, CMatrixOperation::CCSR **right, int nLBIndex);
	static void FreeLocalCSR(CMatrixOperation::CCSR *mine, CMatrixOperation::CCSR *left, CMatrixOperation::CCSR *right);
	static void BuildLocalCSR(CMatrixOperation::CCSR *source, CMatrixOperation::CCSR *mine, CMatrixOperation::CCSR *left, CMatrixOperation::CCSR *right);
	static void UpdateLocalCSR(CMatrixOperation::CCSR *source, CMatrixOperation::CCSR *mine, CMatrixOperation::CCSR *left, CMatrixOperation::CCSR *right);
	
	
	static int Compare(const void *pA, const void *pB); ///< For qick sort compare operation
	static void MVMulEx_AsyncCommWithLocalBlocks(CMatrixOperation::CCSR *mylocalblock, CMatrixOperation::CCSR *leftlocalblock, CMatrixOperation::CCSR *rightlocalblock,
												CVector *pVector, CVector *pResult,
	                                             double *X, double *Xrt, double *Xlt); ///< Matrix and vector multiple operation using by block csr
	static void	MVMulOptimal(CCSR *pAMatrix, CVector *pVector, CVector *pResult, int nLBIndex); ///< Matrix and vector multiple operation for multiple call
	static void MVMulEx_Optimal(CCSR *pAMatrix, CVector *pVector, CVector *pResult, unsigned int, unsigned int, CVector*, int nSizePHI, int nLBIndex); ///< Matrix and vector multiple operation for 1 layer exchanging communication
	static void MVMulOptimal_Nooffload(CCSR *pAMatrix, CVector *pVector, CVector *pResult, int nLBIndex); 
	static void	MVMul(CCSR *pAMatrix, CVector *pVector, CVector *pResult, int nLBIndex); ///< Matrix and vector multiple operation
	static bool VVDot(CVector *pVector1, CVector *pVector2, CComplex *pResult); ///< Between vectors dot product operation
	static void MVMul(CDMatrix *pMatrix, CVector *pVector, CVector *pResult); ///< Matrix and vector multiple operation for dense matrix
	static void MMMul(CDMatrix *pMatrix, CDMatrix *pMatrixOperand, CDMatrix *pResult); ///< Matrix and matrix multiple operation
	static bool IsSame(double operand1, double operand2, double tol); ///< Compare two double variable
	static bool IsSameA(double operand1, double operand2, double tol); ///< Compare two double variable
	static bool IsSame(CComplex operand1, CComplex operand2, double tol); ///< Compare two vectors with tolerance
	static bool IsSame(CVector *pVector1, CVector *pVector2); ///< Compare two vectors with general tolerance(1e-8)
	static int Gram_schmidt(CVector *pVect1, CVector *pVect2); ///< Doing gam schmidt orthogonalization
	///< Added by jhkang, matrix operation
	static void AddVectors(CVector *pVector1, CVector *pVector2, CVector *pResult);
	static void SubstractVectors(CVector *pVector1, CVector *pVector2, CVector *pResult);
	static void ScalarMulVectors(double fValue, CVector *pVector1, CVector *pResult);

	///< Added by jhkang end
	
	static CComplex	*pValueBuffer; ///< For MPI Optimized operation using
	static unsigned int	*pRow; ///< For MPI Optimized operation using
	static unsigned int	*pColumn; ///< For MPI Optimized operation using
};

CMatrixOperation::CVector operator*(const double fScalar, CMatrixOperation::CVector & vector); ///< Operation overload for matrix and vector multiple operation
CMatrixOperation::CVector operator/(CMatrixOperation::CVector & vector, const double fScalar); ///< Operation overload for between vectors dot product operation
