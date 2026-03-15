/**
	@file		GeometricDirection.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for direction
*/
#include "stdafx.h"
#include "GeometricDirection.h"

CGeometricDirection::CGeometricDirection()
{
	m_fDirection[X_AXIS] = 0;
	m_fDirection[Y_AXIS] = 0;
	m_fDirection[Z_AXIS] = 0;
}

CGeometricDirection::~CGeometricDirection()
{
}

/**
	@param fDirection: direciton information
*/
void CGeometricDirection::SetDirection(double *fDirection)
{
	m_fDirection[X_AXIS] = fDirection[0];
	m_fDirection[Y_AXIS] = fDirection[1];
	m_fDirection[Z_AXIS] = fDirection[2];
}

/**
	@param fXDirection: X axis direciton information
	@param fYDirection: Y axis direciton information
	@param fZDirection: Z axis direciton information
*/
void CGeometricDirection::SetDirection(double fXDirection, double fYDirection, double fZDirection)
{
	m_fDirection[X_AXIS] = fXDirection;
	m_fDirection[Y_AXIS] = fYDirection;
	m_fDirection[Z_AXIS] = fZDirection;
}