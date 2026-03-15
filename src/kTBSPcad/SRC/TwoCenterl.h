/**
	@file		TwoCenterl.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for calculating parameter
*/
#pragma once
#include "GeometricParameter.h"
#include "GeometricAtom.h"

/**
	@class		CTwoCenterl
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for calculating parameter
*/
class CTwoCenterl
{
public:
	CTwoCenterl();
	~CTwoCenterl();

	void				BuildTwoCenterlParam(GEO_PARAMETER &parameter, CGeometricAtom::ATOM_TYPE type); ///< Calculating parameter
};

