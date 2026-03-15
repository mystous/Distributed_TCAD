/**
	@file		GeometricUnitCellInfo_cubic.h
	@date		24/June/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell for cubic
*/
#pragma once
#include "IGeometricUnitCellInfo.h"

/**
	@class		CGeometricUnitCellInfo_cubic
	@date		24/June/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell for cubic
*/
class CGeometricUnitCellInfo_cubic :
	public IGeometricUnitCellInfo
{
public:
	CGeometricUnitCellInfo_cubic();
	~CGeometricUnitCellInfo_cubic();

	virtual void SetAtomCoordination(); ///< Atom coordination setting
	virtual void SetNeighborCoordination(); ///< Neighbor atom coordiantion setting
	virtual void SetUnitCellSize(double fUnitcellSize[3]); ///< Unitcell size setting
};

