/**
	@file		GeometricDirection.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for direction
*/
#pragma once
/**
	@class		CGeometricDirection
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for direction
*/
class CGeometricDirection
{
public:
	CGeometricDirection();
	~CGeometricDirection();

	enum GEO_DIRECTION { X_AXIS = 0, Y_AXIS, Z_AXIS }; ///< Direction type
	double*			GetDirectionAll(){ return m_fDirection; } ///< Get direction information all
	void			SetDirection(double *fDirection); ///< Set direciton information
	void			SetDirection(double fXDirection, double fYDirection, double fZDirection); ///< Set direciton information

private:
	double			m_fDirection[3]; ///< Direction information
};

