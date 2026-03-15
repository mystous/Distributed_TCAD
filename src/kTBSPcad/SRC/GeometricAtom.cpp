/**
	@file		GeometricAtom.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Atom
*/
#include "stdafx.h"
#include "GeometricAtom.h"
#include "Global.h"

unsigned int CGeometricAtom::m_snNeighborNumber = 4;

CGeometricAtom::CGeometricAtom()
{
	unsigned int				i;

	m_coordination.SetCoordination(0.0, 0.0, 0.0);
	m_fAtomID = ATOM_DEFAULT_INDEX;
	m_bPeriodic = false;
	m_periodicDirection = NONE;

	for (i = 0; i < m_snNeighborNumber ; ++i)
	{
		m_vectNeighbor.push_back(ATOM_DEFAULT_INDEX);
		m_vectNeighborCoordination.push_back(m_coordination);
		m_vectCouplingType.push_back(NORMAL_CP);
		m_vectNeighborPeriodicDirection.push_back(CGeometricAtom::NONE);
		m_vectNeighborMaterial.push_back(ATOM_NUM_BASE);
	}

}

CGeometricAtom::~CGeometricAtom()
{
}

/**
	@param fID: ID
*/
void CGeometricAtom::SetID(double fID)
{ 
	m_fAtomID = fID; 
}

/**
	@param coordination: Coordination that want to set
*/
void CGeometricAtom::SetCoordination(CGeometricCoordination coordination)
{
	m_coordination.SetCoordination(coordination.GetCoordinationAll()); 
}

/**
	@param pfCoordination: Coordination that want to set
*/
void CGeometricAtom::SetCoordination(double* pfCoordination)
{
	m_coordination.SetCoordination(pfCoordination);
}

/**
	@param fXCoordination: Coordination that want to set, x axis
	@param fYCoordination: Coordination that want to set, y axis
	@param fZCoordination: Coordination that want to set, z axis
*/
void CGeometricAtom::SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination)
{
	m_coordination.SetCoordination(fXCoordination, fYCoordination, fZCoordination);
}

/**
	@param fRatio: Ratio value
*/
void CGeometricAtom::SetRatio(double fRatio[3])
{
	m_coordination.SetRatio(fRatio);
}

/**
	@param nIndex: Neighbor index
	@return Neighbor atom index
*/
double CGeometricAtom::GetNeighborAtomID(unsigned int nIndex)
{
	if (nIndex >= m_vectNeighbor.size())
		return NULL;

	return m_vectNeighbor[nIndex];
}

/**
	@param nIndex: Neighbor index
	@param pNeighbor: Neighbor instance address
*/
void CGeometricAtom::SetNeighbor(unsigned int nIndex, CGeometricAtom *pNeighbor)
{
	if (nIndex >= m_vectNeighbor.size())
		return;

	m_vectNeighbor[nIndex] = pNeighbor->GetID();

	if (pNeighbor->IsPeriodicAtom())
		m_vectCouplingType[nIndex] = PERIODIC_CP;

	m_vectNeighborCoordination[nIndex] = pNeighbor->GetCoordination();
	m_vectNeighborPeriodicDirection[nIndex] = pNeighbor->GetPeriodicDirection();
	m_vectNeighborMaterial[nIndex] = pNeighbor->GetMaterialNumber();
}

/**
	@param fShift: Shift id
*/
void CGeometricAtom::ShiftID(double fShift)
{
	if( - 1 != m_fAtomID )
		m_fAtomID += fShift; 
}

/**
	@param nIndex: Neighbor index
	@return Periodic information
*/
bool CGeometricAtom::IsPeriodicCoupling(int nIndex)
{
	if (nIndex < 0 || (unsigned int)nIndex >= m_vectCouplingType.size())
		return false;

	return m_vectCouplingType[nIndex] == PERIODIC_CP ? true : false;
}

/**
	@param nIndex: Neighbor index
	@return Neighbor coordination
*/
CGeometricCoordination CGeometricAtom::GetNeighborCoordination(int nIndex)
{
	if (nIndex < 0 || (unsigned int)nIndex >= m_vectNeighborCoordination.size())
		return m_coordination;

	return m_vectNeighborCoordination[nIndex];
}

/**
	@param nIndex: Neighbor index
	@return Periodic information of Neighbor atom
*/
int CGeometricAtom::GetNeighborPeriodicDirection(int nIndex)
{
	if (nIndex < 0 || (unsigned int)nIndex >= m_vectNeighborPeriodicDirection.size())
		return NONE;

	return m_vectNeighborPeriodicDirection[nIndex];
}

/**
	@param nIndex: Neighbor index
	@return Periodic information of Neighbor material
*/
MATERIAL_INDEX CGeometricAtom::GetMaterialMaterialNumber(unsigned int nIndex)
{
	if (nIndex < 0 || (unsigned int)nIndex >= m_vectNeighborPeriodicDirection.size())
		return ATOM_NUM_BASE;

	return m_vectNeighborMaterial[nIndex];
}

/**
	@param type: Atom type
	@param number: Material number
*/
void CGeometricAtom::SetType(ATOM_TYPE type, MATERIAL_INDEX number)
{
	m_AtomType = type; 
	m_MaterialNumber = number;
}
