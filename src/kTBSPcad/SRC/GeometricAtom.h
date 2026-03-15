/**
	@file		GeometricAtom.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Atom
*/
#pragma once
#include <vector>
#include "GeometricCoordination.h"

/**
	@class		CGeometricAtom
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Atom
*/
class CGeometricAtom
{
public:
	CGeometricAtom();
	~CGeometricAtom();

	enum ATOM_TYPE { A = 0, C }; ///< Atom type anion and cation
	enum NEIGHOR_RELATION { A2C, C2A }; ///< Coupling type anion to cation, cation to anion
	enum COUPLING_TYPE { NORMAL_CP, PERIODIC_CP }; ///< Coupling with periodic element or real element
	enum PERIODIC_DIRECTION { NONE = 0, X_DIRECTION = 1, Y_DIRECTION = 2, Z_DIRECTION = 4}; ///< Peridic direction enum for combination
		
	void									SetID(double fID); ///< Set atom ID
	double									GetID(){ return m_fAtomID; }; ///< Get atom ID
	void									ShiftID(double fShift); ///< Shift ID for atom in n node
	void									SetType(ATOM_TYPE type, MATERIAL_INDEX number); ///< Set atom information
	void									SetMaterial(MATERIAL_INDEX number){ m_MaterialNumber = number; }; ///< Set atom material information
	void									SetDomainMaterial(MATERIAL_INDEX number){ m_DomainMaterialNumber = number; } ///< Set Domain atom material information
	ATOM_TYPE								GetType(){ return m_AtomType; }; ///< Get atom typpe
	MATERIAL_INDEX							GetMaterialNumber(){ return m_MaterialNumber; }; ///< Get atom material type
	MATERIAL_INDEX							GetDomainMaterialNumber(){ return m_DomainMaterialNumber; }; ///< Get Domain atom material type
	CGeometricCoordination					GetCoordination(){ return m_coordination; }; ///< Get atom coordination
	void									SetCoordination(CGeometricCoordination coordination); ///< Get atom coordination
	void									SetCoordination(double* pfCoordination); ///< Get atom coordination
	void									SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination); ///< Get atom coordination
	void									SetRatio(double fRatio[3]); ///< Set ratio
	unsigned int							GetNeighborCount(){ return m_vectNeighbor.size(); }; ///< Get neighbor atom count
	double									GetNeighborAtomID(unsigned int nIndex); ///< Get neibhbor atom index
	MATERIAL_INDEX							GetMaterialMaterialNumber(unsigned int nIndex); ///< Get Neighbor material type
	void									SetNeighbor(unsigned int nIndex, CGeometricAtom *pNeighbor); ///< Set neighbor information
	void									SetPeriodic(bool bPeriodic){ m_bPeriodic = bPeriodic; }; ///< Set atom is periodic
	bool									IsPeriodicAtom(){ return m_bPeriodic; }; ///< Check is this periodic atom
	bool									IsPeriodicCoupling(int nIndex); ///< Check with neighbor coupling match with periodic atom
	CGeometricCoordination					GetNeighborCoordination(int nIndex); ///< Get neighbor coordination
	int										GetNeighborPeriodicDirection(int nIndex); ///< Get neighbor coupling periodic direction if has coupling with periodic atom
	void									SetPeriodicDirection(int periodicDirection){ m_periodicDirection = periodicDirection; }; ///< Set periodic direction
	void									AddPeridoicDirection(PERIODIC_DIRECTION periodicDirection){ m_periodicDirection |= periodicDirection; }; ///< Adding periodic direction
	int										GetPeriodicDirection(){ return m_periodicDirection; }; ///< Get periodic direction information
	static void								SetNeighborNumber(unsigned int nNeighborNumber){ m_snNeighborNumber = nNeighborNumber; } ///< Set Neighbor count

private:
	ATOM_TYPE								m_AtomType; ///< Atom type
	MATERIAL_INDEX							m_MaterialNumber; ///< Atom material number
	MATERIAL_INDEX							m_DomainMaterialNumber; ///< Domain Atom material number
	CGeometricCoordination					m_coordination; ///< Atom coordination
	double									m_fAtomID; ///< Atom ID
	std::vector<double>						m_vectNeighbor; ///< Array of neighbor atom
	std::vector<MATERIAL_INDEX>				m_vectNeighborMaterial; ///< Array of neighbor material number
	std::vector<CGeometricCoordination>		m_vectNeighborCoordination; ///< Array of neighbor coordination
	std::vector<int>						m_vectNeighborPeriodicDirection; /// Array of neighbor periodic direction
	std::vector<COUPLING_TYPE>				m_vectCouplingType; ///< Array of coupling type with neighbor atom
	bool									m_bPeriodic; ///< Periodic information of atom
	int										m_periodicDirection; ///< Periodic direction information
	static unsigned int						m_snNeighborNumber; ///< Neighbor count
};
