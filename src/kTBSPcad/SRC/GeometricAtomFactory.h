/**
	@file		GeometricAtomFactory.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Factory class for create CKNGeometricAtom instance
*/
#pragma once
#include <vector>
#include "GeometricCoordination.h"
#include "GeometricAtom.h"

/**
	@class		CGeometricAtomFactory
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Factory class for create CKNGeometricAtom instance
	@todo		Changing Set Ration method for changing direction
*/
class CGeometricAtomFactory
{
public:
	CGeometricAtomFactory();
	~CGeometricAtomFactory();

	static void											SetAtomCoordination(CGeometricAtom::ATOM_TYPE type, double x, double y, double z); ///< Setting atom coordination
	static void											SetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION type, double x, double y, double z); ///< Setting neighbor coordination
	static void											SetRatio(double fRatio[3]); ///< Set ratio that applying to length, atom coordination and neighbor position
	static void											SetUnitCellSize(double fSize[3]); ///< Set unitcell size
	static void											FreeFactoryData(); ///< Release all setting data
	static int											GetAtomCountInUnitcell(){ return m_vectAtomList_1.size() + m_vectAtomList_2.size();}; ///< Get total atom counts in unit cell
	static MATERIAL_INDEX								GetMaterialNumber(char *pszMaterialName, CGeometricAtom::ATOM_TYPE type); ///< Get Atom number that mean material of atom number
	static MATERIAL_INDEX								GetMaterialNumber(char *pszMaterialName); ///< Get Atom number that mean material of atom number
	static void											InitAtomList();
	static void											InitNeighborList();
	static unsigned int									GetNeighborCount(){ return m_vectNeighborRelation1To2.size() + m_vectNeighborRelation2To1.size(); }; ///< Get total Neighbor count in unit cell

private:
	static std::vector<CGeometricAtom>					m_vectAtomList_1; ///< Atom array for anion
	static std::vector<CGeometricAtom>					m_vectAtomList_2; ///< Atom array for cation

	static std::vector<CGeometricCoordination>			m_vectNeighborRelation1To2; ///< Neighbor relationship from anion to cation
	static std::vector<CGeometricCoordination>			m_vectNeighborRelation2To1; ///< Neighbor relationship from cation to anion

	friend class CGeometricUnitCell;
};

