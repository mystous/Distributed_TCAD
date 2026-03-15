/**
	@file		IGeometricUnitCellInfo.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Iterface for Unitcell information
*/
#pragma once
#include <vector>
#include "GeometricCoordination.h"
#include "GeometricAtom.h"
#include "MatrixOperation.h"

/**
	@class		IGeometricUnitCellInfo
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Iterface for Unitcell information
*/
class IGeometricUnitCellInfo
{
public:
	void InitCoordination(); ///< Initial Coordination information
	virtual void SetAtomCoordination() = 0; ///< Atom coordination setting
	virtual void SetNeighborCoordination() = 0; ///< Neighbor atom coordiantion setting
	virtual void SetUnitCellSize(double fUnitcellSize[3]) = 0; ///< Unitcell size setting
	int GetA2CNeighborCount(){ return m_vectNeighborRelation1To2.size(); } ///< Get neigbhor relation count
	int GetC2ANeighborCount(){ return m_vectNeighborRelation2To1.size(); } ///< Get neigbhor relation count

protected:
	void SetAtomCoordination(CGeometricAtom::ATOM_TYPE type, double x, double y, double z); ///< Set single atom coordination
	void SetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION type, double x, double y, double z); ///< Set single neighbor coordination

	double m_UnitCellSize[3]; ///< Unitcell size x, y, z direction axis
	double m_NeigbhorOriginSize[3]; ///< For neighbor distance calculation
	std::vector<CGeometricAtom> m_vectAtomList_1; ///< Atom list in Unitcell for anion
	std::vector<CGeometricAtom> m_vectAtomList_2; ///< Atom list in Unitcell for cation
	std::vector<CGeometricCoordination> m_vectNeighborRelation1To2; ///< Neighbor relation list in Unitcell for anion to cation
	std::vector<CGeometricCoordination> m_vectNeighborRelation2To1; ///< Neighbor relation list in Unitcell for cation to anion

public:
	IGeometricUnitCellInfo();
	~IGeometricUnitCellInfo();

	unsigned int GetAnionCount(){ return m_vectAtomList_1.size(); }; ///< Get anion count in Unitcell
	unsigned int GetCationCount(){ return m_vectAtomList_2.size(); }; ///< Get cation count in Unitcell
	double* GetUnitcCellSize(){ return m_UnitCellSize; }; ///< Get Unitcell size x, y, z direction axis
	CGeometricCoordination GetAtomCoordination(CGeometricAtom::ATOM_TYPE atomType, unsigned int nIndex); ///< Get atom coordination from Unitcell
	CGeometricCoordination GetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION neighborType, unsigned int nIndex); ///< Get neigbhor atom coordination from Unitcell
	void RotateNeighbor(CMatrixOperation::CDMatrix *pRotationMatrix); ///< Rotating neighbor coordination
	void RotateAxis(CMatrixOperation::CDMatrix *pRotationMatrix); ///< Rotating axis
};

