/**
	@file		GeometricCoordination.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for coordination
*/
#include "stdafx.h"
#include <math.h>
#include "GeometricCoordination.h"

CGeometricCoordination::CGeometricCoordination()
{
	m_fCoordination[_X] = 0;
	m_fCoordination[_Y] = 0;
	m_fCoordination[_Z] = 0;
}

CGeometricCoordination::~CGeometricCoordination()
{
}

/**
	@param pfCoordination: Array of coordination of x, y, z direction
*/
void CGeometricCoordination::SetCoordination(double* pfCoordination)
{ 
	m_fCoordination[_X] = pfCoordination[0];
	m_fCoordination[_Y] = pfCoordination[1];
	m_fCoordination[_Z] = pfCoordination[2];
}

/**
	@param fXCoordination: X axis coordination
	@param fYCoordination: Y axis coordination
	@param fZCoordination: Z axis coordination
*/
void CGeometricCoordination::SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination)
{
	m_fCoordination[_X] = fXCoordination;
	m_fCoordination[_Y] = fYCoordination;
	m_fCoordination[_Z] = fZCoordination;
}

/**
	@param coord: Axis that want to get coordination
	@return Coordination value
*/
double CGeometricCoordination::GetCoordination(AXIS_DEFINE coord)
{
	return m_fCoordination[coord];
}

/**
	@param axis: Rotate axis x, y, z
	@param fDegree: Rotate degree
*/
void CGeometricCoordination::Rotate(AXIS_DEFINE axis, double fDegree)
{
	switch (axis)
	{
	case _X:
		m_fCoordination[_Y] = m_fCoordination[_Y] * cos(fDegree) - m_fCoordination[_Z] * sin(fDegree);
		m_fCoordination[_Z] = m_fCoordination[_Y] * sin(fDegree) + m_fCoordination[_Z] * cos(fDegree);
		break;
	case _Y:
		m_fCoordination[_Z] = m_fCoordination[_Z] * cos(fDegree) - m_fCoordination[_X] * sin(fDegree);
		m_fCoordination[_X] = m_fCoordination[_Z] * sin(fDegree) + m_fCoordination[_X] * cos(fDegree);
		break;
	case _Z:
		m_fCoordination[_X] = m_fCoordination[_X] * cos(fDegree) - m_fCoordination[_Y] * sin(fDegree);
		m_fCoordination[_Y] = m_fCoordination[_X] * sin(fDegree) + m_fCoordination[_Y] * cos(fDegree);
		break;
	}
}

/**
	@param coord: Offset value
*/
void CGeometricCoordination::SetOffset(CGeometricCoordination coord)
{
	SetOffset(coord.GetCoordination(_X), coord.GetCoordination(_Y), coord.GetCoordination(_Z));
}

/**
	@param fXCoordination: Offset value of x axis
	@param fYCoordination: Offset value of y axis
	@param fZCoordination: Offset value of z axis
*/
void CGeometricCoordination::SetOffset(double fXCoordination, double fYCoordination, double fZCoordination)
{
	m_fCoordination[_X] += fXCoordination;
	m_fCoordination[_Y] += fYCoordination;
	m_fCoordination[_Z] += fZCoordination;
}

/**
	@param fRatio: Ratio value
*/
void CGeometricCoordination::SetRatio(double fRatio[3])
{
	m_fCoordination[_X] *= fRatio[_X];
	m_fCoordination[_Y] *= fRatio[_Y];
	m_fCoordination[_Z] *= fRatio[_Z];
}

/**
	@param compare: Coordination that want to compare
	@return Compare coordinatin is same or not
*/
bool CGeometricCoordination::IsSame(CGeometricCoordination compare)
{
	double			*fCompare = compare.GetCoordinationAll();
	double			fTolerance = 1e-8;

	if (fabs(m_fCoordination[_X] - fCompare[_X]) > fTolerance)
		return false;

	if (fabs(m_fCoordination[_Y] - fCompare[_Y]) > fTolerance)
		return false;

	if( fabs(m_fCoordination[_Z] - fCompare[_Z]) > fTolerance)
		return false;

	return true;
}

/**
	@param compare: Coordination that want to compare
	@return Compare coordinatin is same or not
*/
bool CGeometricCoordination::operator==(const CGeometricCoordination &compare)
{
	return IsSame(compare);
}

/**
	@param compare: Coordination that want to compare
	@return Compare coordinatin is same or not
*/
bool CGeometricCoordination::operator!=(const CGeometricCoordination &compare)
{
	return !IsSame(compare);
}