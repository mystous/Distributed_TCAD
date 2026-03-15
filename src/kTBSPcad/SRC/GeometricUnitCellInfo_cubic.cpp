/**
	@file		GeometricUnitCellInfo_cubic.cpp
	@date		24/June/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell for cubic
*/
#include "stdafx.h"
#include "GeometricUnitCellInfo_cubic.h"


CGeometricUnitCellInfo_cubic::CGeometricUnitCellInfo_cubic()
{
}

CGeometricUnitCellInfo_cubic::~CGeometricUnitCellInfo_cubic()
{
}

void CGeometricUnitCellInfo_cubic::SetAtomCoordination()
{
	IGeometricUnitCellInfo::SetAtomCoordination(CGeometricAtom::A, m_UnitCellSize[0], m_UnitCellSize[1], m_UnitCellSize[2]);
}

void CGeometricUnitCellInfo_cubic::SetNeighborCoordination()
{
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, m_UnitCellSize[0], 0.0, 0.0);
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, -1 * m_UnitCellSize[0], 0.0, 0.0);
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, 0.0, m_UnitCellSize[1], 0.0);
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, 0.0, -1 * m_UnitCellSize[1], 0.0);
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, 0.0, 0.0, m_UnitCellSize[2]);
	IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::A2C, 0.0, 0.0, -1 * m_UnitCellSize[2]);
}

/**
	@param fUnitcellSize: Unitcell size for x, y, z direciton
*/
void CGeometricUnitCellInfo_cubic::SetUnitCellSize(double fUnitcellSize[3])
{
	m_UnitCellSize[0] = fUnitcellSize[0];
	m_UnitCellSize[1] = fUnitcellSize[1];
	m_UnitCellSize[2] = fUnitcellSize[2];
}

