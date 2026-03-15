/**
	@file		IGeometricUnitCellInfo.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Iterface for Unitcell information
*/
#include "stdafx.h"
#include "IGeometricUnitCellInfo.h"
#include "MatrixOperation.h"
#include "Global.h"

IGeometricUnitCellInfo::IGeometricUnitCellInfo()
{
	m_UnitCellSize[CGeometricAtom::X_DIRECTION] = 0.0;
	m_UnitCellSize[CGeometricAtom::Y_DIRECTION] = 0.0;
	m_UnitCellSize[CGeometricAtom::Z_DIRECTION] = 0.0;
}

IGeometricUnitCellInfo::~IGeometricUnitCellInfo()
{
}

/**
	@param atomType: Atom type, anion or cation
	@param nIndex: Atom Index
	@return Atom coordination
*/
CGeometricCoordination IGeometricUnitCellInfo::GetAtomCoordination(CGeometricAtom::ATOM_TYPE atomType, unsigned int nIndex)
{
	CGeometricCoordination		dumy;

	switch (atomType)
	{
	case CGeometricAtom::A:
		if (nIndex < 0 || nIndex >= m_vectAtomList_1.size())
			return dumy;
		return m_vectAtomList_1[nIndex].GetCoordination();
		break;
	case CGeometricAtom::C:
		if (nIndex < 0 || nIndex >= m_vectAtomList_2.size())
			return dumy;
		return m_vectAtomList_2[nIndex].GetCoordination();
		break;
	}

	return dumy;
}

/**
	@param neighborType: Neighbor Atom type, anion or cation
	@param nIndex: Atom Index
	@return Atom coordination
*/
CGeometricCoordination IGeometricUnitCellInfo::GetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION neighborType, unsigned int nIndex)
{
	CGeometricCoordination		dumy;

	switch (neighborType)
	{
	case CGeometricAtom::A2C:
		if (nIndex < 0 || nIndex >= m_vectNeighborRelation1To2.size())
			return dumy;
		return m_vectNeighborRelation1To2[nIndex];
		break;
	case CGeometricAtom::C2A:
		if (nIndex < 0 || nIndex >= m_vectNeighborRelation2To1.size())
			return dumy;
		return m_vectNeighborRelation2To1[nIndex];
		break;
	}

	return dumy;
}

/**
	@param type: Atom type
	@param x: x coordination
	@param y: y coordination
	@param z: z coordination
*/
void IGeometricUnitCellInfo::SetAtomCoordination(CGeometricAtom::ATOM_TYPE type, double x, double y, double z)
{
	CGeometricAtom			atom;

	atom.SetType(type, ATOM_NUM_BASE);
	atom.SetCoordination(x, y, z);

	switch (type)
	{
	case CGeometricAtom::A:
		m_vectAtomList_1.push_back(atom);
		break;
	case CGeometricAtom::C:
		m_vectAtomList_2.push_back(atom);
		break;
	}
}

/**
	@param type: Neighbor relationship type
	@param x: x axis distance
	@param y: y axis distance
	@param z: z axis distance
*/
void IGeometricUnitCellInfo::SetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION type, double x, double y, double z)
{
	CGeometricCoordination		relationCoordnation;

	relationCoordnation.SetCoordination(x, y, z);

	switch (type)
	{
	case CGeometricAtom::A2C:
		m_vectNeighborRelation1To2.push_back(relationCoordnation);
		break;
	case CGeometricAtom::C2A:
		m_vectNeighborRelation2To1.push_back(relationCoordnation);
		break;
	}
}

/**
	@param pRotationMatrix: Rotation matrix
*/
void IGeometricUnitCellInfo::RotateAxis(CMatrixOperation::CDMatrix *pRotationMatrix)
{
	CMatrixOperation::CVector			Vector, Result;
	int									i;
	double								*fCoordination = NULL;

	Vector.SetSize(3);
	Result.SetSize(3);

	for (i = 0; i < 3; ++i)
		Vector.SetAt(i, m_UnitCellSize[i], 0);

	CMatrixOperation::MVMul(pRotationMatrix, &Vector, &Result);

	for (i = 0; i < 3; ++i)
		m_UnitCellSize[i] = Result.GetAt(i).GetRealNumber();
}

/**
	@param pRotationMatrix: Rotation matrix
*/
void IGeometricUnitCellInfo::RotateNeighbor(CMatrixOperation::CDMatrix *pRotationMatrix)
{
	CMatrixOperation::CVector			Vector, Result;
	unsigned int						i, j;
	double								*fCoordination = NULL;

	Vector.SetSize(3);
	Result.SetSize(3);

	for (i = 0; i < m_vectNeighborRelation1To2.size() ; ++i)
	{
		fCoordination = m_vectNeighborRelation1To2[i].GetCoordinationAll();

		for (j = 0; j < 3; ++j)
			Vector.SetAt(j, fCoordination[j], 0);
		
		CMatrixOperation::MVMul(pRotationMatrix, &Vector, &Result);
		m_vectNeighborRelation1To2[i].SetCoordination(Result.GetAt(0).GetRealNumber(), Result.GetAt(1).GetRealNumber(), Result.GetAt(2).GetRealNumber());
	}

	for (i = 0; i < m_vectNeighborRelation2To1.size(); ++i)
	{
		fCoordination = m_vectNeighborRelation2To1[i].GetCoordinationAll();

		for (j = 0; j < 3; ++j)
			Vector.SetAt(j, fCoordination[j], 0);
		
		CMatrixOperation::MVMul(pRotationMatrix, &Vector, &Result);
		m_vectNeighborRelation2To1[i].SetCoordination(Result.GetAt(0).GetRealNumber(), Result.GetAt(1).GetRealNumber(), Result.GetAt(2).GetRealNumber());
	}

}

void IGeometricUnitCellInfo::InitCoordination()
{
	m_vectAtomList_1.clear();
	m_vectAtomList_2.clear();
	m_vectNeighborRelation1To2.clear();
	m_vectNeighborRelation2To1.clear();
}