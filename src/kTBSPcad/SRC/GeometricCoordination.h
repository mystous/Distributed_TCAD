/**
	@file		GeometricCoordination.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for coordination
*/
#pragma once

#include "Global.h"
/**
	@class		CGeometricCoordination
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for coordination
*/
class CGeometricCoordination
{
public:
	CGeometricCoordination();
	~CGeometricCoordination();

	double*		GetCoordinationAll(){ return m_fCoordination; }; ///< Get coordination with double buffer
	void		SetCoordination(CGeometricCoordination coordination){ SetCoordination(coordination.GetCoordinationAll()); }; ///< Set coordination to instance
	void		SetCoordination(double* pfCoordination); ///< Set coordination to instance
	void		SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination); ///< Set coordination to instance
	double		GetCoordination(AXIS_DEFINE coord); ///< Get coordination specific axis
	void		Rotate(AXIS_DEFINE axis, double fDegree); ///< Rotate coordination with specific degree
	void		SetOffset(CGeometricCoordination coord); ///< To offset coordination
	void		SetOffset(double fXCoordination, double fYCoordination, double fZCoordination); ///< To offset coordination
	void		SetRatio(double fRatio[3]); ///< Set ratio
	bool		IsSame(CGeometricCoordination compare); ///< Comparing coordination is same or not within tolerance

	bool		operator==(const CGeometricCoordination &compare); ///< Comparing coordination is same or not within tolerance
	bool		operator!=(const CGeometricCoordination &compare); ///< Comparing coordination is same or not within tolerance
	
private:
	double		m_fCoordination[3]; ///< Cooridnation for x, y, z direction
};

