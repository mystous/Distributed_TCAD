/**
	@file		GeometricAtomFactory.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Factory class for create CGeometricAtom instance
*/
#include "stdafx.h"
#include <string.h>
#include "GeometricAtomFactory.h"

std::vector<CGeometricAtom> CGeometricAtomFactory::m_vectAtomList_1;
std::vector<CGeometricAtom> CGeometricAtomFactory::m_vectAtomList_2;

std::vector<CGeometricCoordination> CGeometricAtomFactory::m_vectNeighborRelation1To2;
std::vector<CGeometricCoordination> CGeometricAtomFactory::m_vectNeighborRelation2To1;


CGeometricAtomFactory::CGeometricAtomFactory()
{
}


CGeometricAtomFactory::~CGeometricAtomFactory()
{
}

/**
	@param type: Atom type
	@param x: x coordination
	@param y: y coordination
	@param z: z coordination
*/
void CGeometricAtomFactory::SetAtomCoordination(CGeometricAtom::ATOM_TYPE type, double x, double y, double z)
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
void CGeometricAtomFactory::SetNeighborCoordination(CGeometricAtom::NEIGHOR_RELATION type, double x, double y, double z)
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
	@param fRatio: Ration for x, y, z direction
*/
void CGeometricAtomFactory::SetRatio(double fRatio[3])
{
	int				i, nSize;

	nSize = m_vectAtomList_1.size();
	for (i = 0; i < nSize; ++i)
		m_vectAtomList_1[i].SetRatio(fRatio);

	nSize = m_vectAtomList_2.size();
	for (i = 0; i < nSize; ++i)
		m_vectAtomList_2[i].SetRatio(fRatio);

	nSize = m_vectNeighborRelation1To2.size();
	for (i = 0; i < nSize; ++i)
		m_vectNeighborRelation1To2[i].SetRatio(fRatio);

	nSize = m_vectNeighborRelation2To1.size();
	for (i = 0; i < nSize; ++i)
		m_vectNeighborRelation2To1[i].SetRatio(fRatio);
}

/**
	@param fSize: size for x, y, z direction
*/
void CGeometricAtomFactory::SetUnitCellSize(double fSize[3])
{
	SetRatio(fSize);
}

void CGeometricAtomFactory::FreeFactoryData()
{
	m_vectAtomList_1.clear();
	m_vectAtomList_2.clear();
	m_vectNeighborRelation1To2.clear();
	m_vectNeighborRelation2To1.clear();
}

/**
	@param pszMaterialName: Material name
	@param type: Atom type
	@return Material number
*/
MATERIAL_INDEX CGeometricAtomFactory::GetMaterialNumber(char *pszMaterialName, CGeometricAtom::ATOM_TYPE type)
{
	if (!strcmp(pszMaterialName, "Si"))
	{
		return Si;
	}
	else if (!strcmp(pszMaterialName, "GaAs"))
	{
		//return GaAs;
		switch (type)
		{
		case CGeometricAtom::A:
			return Ga;
			break;
		case CGeometricAtom::C:
			return As;
			break;
		}
	}
	else if (!strcmp(pszMaterialName, "InAs"))
	{
		//return InAs;
		switch (type)
		{
		case CGeometricAtom::A:
			return In;
			break;
		case CGeometricAtom::C:
			return As;
			break;
		}
	}

	return ATOM_NUM_BASE;
}

/**
	@param pszMaterialName: Material name
	@return Material number
*/
MATERIAL_INDEX CGeometricAtomFactory::GetMaterialNumber(char *pszMaterialName)
{
	if (!strcmp(pszMaterialName, "Si"))
	{
		return Si;
	}
	else if (!strcmp(pszMaterialName, "GaAs"))
	{
		return GaAs;
	}
	else if (!strcmp(pszMaterialName, "InAs"))
	{
		return InAs;
	}

	return ATOM_NUM_BASE;
}

void CGeometricAtomFactory::InitAtomList()
{
	m_vectAtomList_1.clear();
	m_vectAtomList_2.clear();
}

void CGeometricAtomFactory::InitNeighborList()
{
	m_vectNeighborRelation1To2.clear();
	m_vectNeighborRelation2To1.clear();
}