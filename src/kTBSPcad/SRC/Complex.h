/**
	@file		Complex.h
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Complex number implementation class
*/

#pragma once

#include <math.h>

/**
	@class		CComplex
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class for complex operation and saving value
*/
class CComplex
{
public:
	CComplex();
	~CComplex();

	void					GetComplexNumber(double *fReal, double *fImaginary); ///< Get Complex number real part and imaginary part concurrently
	void					SetComplexNumber(double fReal, double fImaginaray); ///< Set Complex number using real part and imaginary part
	double					GetRealNumber() const{ return m_fRealNumber; } ///< Get real part
	double					GetImaginaryNumber() const{ return m_fImaginaryNumber; } ///< Get imaginary part
	CComplex				GetConjugate(); ///< Get conjugate complex number
	double					GetAbsolute(); ///< Get Absolute value of complex number

	void					SetRealNumber(double fRealNumber){ m_fRealNumber = fRealNumber; } ///< Set real part
	void 					SetImaginaryNumber(double fImaginaryNumber){ m_fImaginaryNumber = fImaginaryNumber; } ///< Set imagenary part

	double					GetNorm(){ return sqrt(m_fRealNumber*m_fRealNumber + m_fImaginaryNumber*m_fImaginaryNumber); } ///< Get norm of complex number

	void					Add(CComplex complex); ///< Adding operation to this class
	void					Minus(CComplex complex); ///< Minus operation to this class
	void					Division(double fScalar); ///< Scalar division operation
	void					Multiple(double fScalar); ///< Scalar Multiply operation

	static CComplex			AddComplex(CComplex complex1, CComplex complex2); ///< Adding operation between complex numbers
	static CComplex			MinusComplex(CComplex complex1, CComplex complex2); ///< Minus operation between complex numbers
	static CComplex			MulltiplyComplex(CComplex complex1, CComplex complex2); ///< Multiple operation between complex numbers
	static CComplex			DivideComplex(CComplex complex1, CComplex complex2); ///< Divide operation between complex numbers
	static bool				IsSame(CComplex complex1, CComplex complex2);

	void					operator=(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	
	CComplex				operator+(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator+=(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter

	CComplex				operator-(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator-=(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	
	CComplex				operator*(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator*(double fScalar); ///< operation overload for subsitution with reference parameter

	CComplex				operator*=(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator*=(double fScalar); ///< operation overload for subsitution with reference parameter

	CComplex				operator/(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator/(double fScalar); ///< operation overload for subsitution with reference parameter

	CComplex				operator/=(const CComplex &complexSrc); ///< operation overload for subsitution with reference parameter
	CComplex				operator/=(double fScalar); ///< operation overload for subsitution with reference parameter

	bool					operator==(double fScalar); ///< operation overload for subsitution with reference parameter
	bool					operator==(CComplex &complexSrc); ///< operation overload for subsitution with reference parameter

//private:
	double					m_fRealNumber; ///< Real part of complex number
	double					m_fImaginaryNumber; ///< Imaginary part of complex number
};

