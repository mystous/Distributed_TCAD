/**
	@file		Complex.cpp
	@date		27/May/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Complex number implementation class
*/
#include "stdafx.h"
#include "Complex.h"
#include "Global.h"

CComplex::CComplex()
{
	m_fRealNumber = 0.;
	m_fImaginaryNumber = 0.;
}

CComplex::~CComplex()
{
}

/**
	@return Absolute of complex number
*/
double CComplex::GetAbsolute()
{
	double		fRealNumber = GetRealNumber();
	double		fImginaryNumber = GetImaginaryNumber();

	return sqrt( fRealNumber*fRealNumber + fImginaryNumber*fImginaryNumber );
}

/**
	@return Conjugate complex number
*/
CComplex CComplex::GetConjugate()
{
	CComplex		rtnNumber;

	rtnNumber.SetRealNumber(GetRealNumber());
	rtnNumber.SetImaginaryNumber(GetImaginaryNumber() * -1);

	return rtnNumber;
}

/**
	@param [out] fReal: Real part
	@param [out] fImaginary: Imaginary part
*/
void CComplex::GetComplexNumber(double *fReal, double *fImaginary)
{
	*fReal = m_fRealNumber;
	*fImaginary = m_fImaginaryNumber;
}

/**
	@param fReal: Real part
	@param fImaginary: Imaginary part
*/
void CComplex::SetComplexNumber(double fReal, double fImaginaray)
{
	SetRealNumber(fReal);
	SetImaginaryNumber(fImaginaray);
}

/**
	@param complex: operand
*/
void CComplex::Add(CComplex complex)
{
	double		fReal, fImaginary;

	fReal = complex.GetRealNumber();
	m_fRealNumber += fReal;
	fImaginary = complex.GetImaginaryNumber();
	m_fImaginaryNumber += fImaginary;
}

/**
	@param complex: operand
*/
void CComplex::Minus(CComplex complex)
{
	m_fRealNumber -= complex.GetRealNumber();
	m_fImaginaryNumber -= complex.GetImaginaryNumber();
}

void CComplex::Division(double fScalar)
{
	m_fRealNumber /= fScalar;
	m_fImaginaryNumber /= fScalar;
}


/**
	@param complex1: operand 1
	@param complex2: operand 2
	@return Calculation result
*/
CComplex CComplex::AddComplex(CComplex complex1, CComplex complex2)
{
	CComplex		rtnNumber;

	rtnNumber.SetComplexNumber(complex1.GetRealNumber() + complex2.GetRealNumber(), 
								complex1.GetImaginaryNumber() + complex2.GetImaginaryNumber());
	return rtnNumber;
}

/**
	@param complex1: operand 1
	@param complex2: operand 2
	@return Calculation result
*/
CComplex CComplex::MinusComplex(CComplex complex1, CComplex complex2)
{
	CComplex		rtnNumber;

	rtnNumber.SetComplexNumber(complex1.GetRealNumber() - complex2.GetRealNumber(), 
								complex1.GetImaginaryNumber() - complex2.GetImaginaryNumber());
	return rtnNumber;
}

/**
	@param complex1: operand 1
	@param complex2: operand 2
	@return Calculation result
*/
CComplex CComplex::MulltiplyComplex(CComplex complex1, CComplex complex2)
{
	CComplex		rtnNumber;

	double			realNumber, imaginaryNumber;

	realNumber = complex1.GetRealNumber() * complex2.GetRealNumber() - complex1.GetImaginaryNumber() * complex2.GetImaginaryNumber();
	imaginaryNumber = complex1.GetRealNumber() * complex2.GetImaginaryNumber() + complex1.GetImaginaryNumber() * complex2.GetRealNumber();
	rtnNumber.SetComplexNumber(realNumber, imaginaryNumber);
	return rtnNumber;
}

/**
	@param complex1: operand 1
	@param complex2: operand 2
	@return Calculation result
*/
CComplex CComplex::DivideComplex(CComplex complex1, CComplex complex2)
{
	CComplex		rtnNumber;

	double			realNumber, imaginaryNumber, d;

	d = complex2.GetRealNumber() * complex2.GetRealNumber() + complex2.GetImaginaryNumber() * complex2.GetImaginaryNumber();

	realNumber = complex1.GetRealNumber() * complex2.GetRealNumber() + complex1.GetImaginaryNumber() * complex2.GetImaginaryNumber();
	realNumber /= d;

	imaginaryNumber = complex1.GetImaginaryNumber() * complex2.GetRealNumber() - complex1.GetRealNumber() * complex2.GetImaginaryNumber();
	imaginaryNumber /= d;

	rtnNumber.SetComplexNumber(realNumber, imaginaryNumber);
	return rtnNumber;
}

/**
	@param complexSrc: opperand
*/
void CComplex::operator=(const CComplex &complexSrc)
{
	SetComplexNumber(complexSrc.GetRealNumber(), complexSrc.GetImaginaryNumber());
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator+(const CComplex &complexSrc)
{
	return AddComplex((*this), complexSrc);
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator+=(const CComplex &complexSrc)
{
	return AddComplex((*this), complexSrc);
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator-(const CComplex &complexSrc)
{
	return MinusComplex((*this), complexSrc);
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator-=(const CComplex &complexSrc)
{
	return MinusComplex((*this), complexSrc);
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator*(const CComplex &complexSrc)
{
	CComplex		rtnValue;

	return MulltiplyComplex((*this), complexSrc);
}

/**
	@param fScalar: Scalar number that want to multiply 
	@return Calculation result
*/
CComplex CComplex::operator*(double fScalar)
{
	CComplex		rtnValue;

	rtnValue.SetComplexNumber(this->GetRealNumber() * fScalar, this->GetImaginaryNumber() * fScalar);
	return rtnValue;
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator*=(const CComplex &complexSrc)
{
	CComplex		rtnValue;

	return MulltiplyComplex((*this), complexSrc);
}

/**
	@param fScalar: Scalar number that want to multiply 
	@return Calculation result
*/
CComplex CComplex::operator*=(double fScalar)
{
	CComplex		rtnValue;

	rtnValue.SetComplexNumber(this->GetRealNumber() * fScalar, this->GetImaginaryNumber() * fScalar);
	return rtnValue;
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator/(const CComplex &complexSrc)
{
	CComplex		rtnValue;

	return DivideComplex((*this), complexSrc);
}

/**
	@param fScalar: Scalar number that want to divide
	@return Calculation result
*/
CComplex CComplex::operator/(double fScalar)
{
	CComplex		rtnValue;

	rtnValue.SetComplexNumber(this->GetRealNumber() / fScalar, this->GetImaginaryNumber() / fScalar);
	return rtnValue;
}

/**
	@param complexSrc: opperand
	@return Calculation result
*/
CComplex CComplex::operator/=(const CComplex &complexSrc)
{
	CComplex		rtnValue;

	return DivideComplex((*this), complexSrc);
}

/**
	@param fScalar: Scalar number that want to divide
	@return Calculation result
*/
CComplex CComplex::operator/=(double fScalar)
{
	CComplex		rtnValue;

	rtnValue.SetComplexNumber(this->GetRealNumber() / fScalar, this->GetImaginaryNumber() / fScalar);
	return rtnValue;
}

/**
	@param fScalar: Scalar number that want to compare
	@return Comparing result
*/
bool CComplex::operator==(double fScalar)
{
	CComplex			complex;

	complex.SetComplexNumber(fScalar, 0);
	return IsSame(*this, complex);
}

/**
	@param complexSrc: Complex number that want to divide
	@return Comparing result
*/
bool CComplex::operator==(CComplex &complexSrc)
{
	return IsSame(*this, complexSrc);
}

/**
	@param complex1: Comparing source 1
	@param complex2: Comparing source 2
	@return Comparing result
*/
bool CComplex::IsSame(CComplex complex1, CComplex complex2)
{
	bool			bRtn = false;

	if (fabs(complex1.GetRealNumber()- complex2.GetRealNumber()) > GENERAL_TOLERANCE)
		return bRtn;

	if (fabs(complex1.GetImaginaryNumber()- complex2.GetImaginaryNumber()) < GENERAL_TOLERANCE)
		bRtn = true;

	return bRtn;
}