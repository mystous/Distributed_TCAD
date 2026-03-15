/**
	@file		GeometricUnitCellInfo_zincblende.h
	@date		02/July/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell for cubic
*/
#pragma once
#include "IGeometricUnitCellInfo.h"

/**
	@class		CGeometricUnitCellInfo_zincblende
	@date		02/July/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell for cubic
*/
class CGeometricUnitCellInfo_zincblende :
	public IGeometricUnitCellInfo
{
public:
	CGeometricUnitCellInfo_zincblende();
	~CGeometricUnitCellInfo_zincblende();

	virtual void SetAtomCoordination(); ///< Atom coordination setting
	virtual void SetNeighborCoordination(); ///< Neighbor atom coordiantion setting
	virtual void SetUnitCellSize(double fUnitcellSize[3]); ///< Unitcell size setting
	void SetDireciton(int nDirectionSingle){ m_nDirectionSingle = nDirectionSingle; } ///< Set direction information

private:
	int			m_nDirectionSingle; ///< Directoin information
};

