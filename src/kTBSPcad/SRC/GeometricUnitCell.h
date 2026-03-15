/**
	@file		GeometricUnitCell.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell
*/
#pragma once
#include <vector>
#include <string>
#include "GeometricCoordination.h"
#include "GeometricAtomFactory.h"
#include "GeometricAtom.h"
#include "CommandFileParser.h"
/**
	@class		CGeometricUnitCell
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell
*/
class CGeometricUnitCell
{
public:
	CGeometricUnitCell();
	~CGeometricUnitCell();

	static void								SetLength(double fLength[3], double fOriginLength[3]); ///< Set unit cell length
	static double							GetLength(AXIS_DEFINE index){ return m_fLength[index]; }; ///< Get unit cell length
	static void								ResetSubElementID(){ m_SubElementID = 0; }; ///< Reset SubElement ID to Zero
	static double							GetSubElementID(){ return m_SubElementID;}; ///< Get SubElement ID. It means new atom id
	static int								m_nFullFillIndex; ///< Check Neighbor relation check index 15 = 4 neighbors,  63 = 6 neighbors
	
	CGeometricCoordination					GetCoordination(){ return m_coordination; }; ///< Get coordination of unit cell
	void									SetCoordination(CGeometricCoordination coordination); ///< Set coordination of unit cell
	void									SetCoordination(double* pfCoordination); ///< Set coordination of unit cell
	void									SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination); ///< Set coordination of unit cell
	void									SetID(double fID){ m_fUnitCellID = fID; }; ///< Set unit cell ID
	double									GetID(){ return m_fUnitCellID; }; ///< Get unit cell ID
	void									ShiftID(double fShift); ///< Shift subelement(atom) ID
	void									ArrangeAtom(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Set atoms information(coordination, type) in unit cell 
	unsigned int 							NumberingSubElement(CGeometricCoordination ShapeCoordination, double fLength[3], int nShapeType, char *pszDomainMatName); ///< Assign atom ID to sub element(atoms in unit cell)
	void									SetSubDomainMaterial(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Set atoms information(coordination, type) in unit cell 
	double*									GetAssignedIndex(){ return m_fAssignedIndex; }; ///< Get Assign index
	void									SetAssignIndex(double  fXAssignIndex, double fYAssignIndex, double fZAssignIndex); ///< Assign index set to unit cell. This index will be used for boundary check, neighbor unit cell finding
	void									CheckingNeighborCandiate(double fAssignedCount[3], bool bFrontFace, bool bBackEnd); ///< Find neigbhor candidate for neighbor in atom. Maxium 26 unitcell index can be assigned
	int										GetSubElementSize(){ return m_vectIntenalAtom.size(); }; ///< Get atom count in unit cell
	CGeometricAtom*							GetSubElementAt(double fIndex); ///< Return atom in unitcell by sequence
	CGeometricAtom*							GetSubElementByID(double fID); ///< Return atom in unitcell by atom ID
	std::vector<double>*					GetNeighborCellID(){ return &m_vectNeighborCellID; }; ///< Get neighbor unit cell ID
	void									ShiftAtomID(double fShift); ///< Shift atom ID by given fShift value
	void									SetUnitcellList(std::vector<CGeometricUnitCell> *pVect, std::vector<CGeometricUnitCell> *pVectPrev, std::vector<CGeometricUnitCell> *pVectNext); ///< Set unit cell list of shape to each unit cell
	void									BuildNeighborInformation(double *pfAssignCount, std::vector<CGeometricAtom*> *pSurfaceList); ///< Build neighbor information to each atom
	void									Serialize(double *pBuffer); ///< Convert unit cell data to double buffer
	void									Deserialize(double *pBuffer); ///< Convert double buffer to unit cell data
	void									SetPeriodic(bool bPeriodic, int periodicDirection); ///< To mark unit cell is periodic condition
	bool									IsPeriodicUnitCell(){ return m_bPeriodicElement; } ///< Check this unit cell is periodic condition or not
	static double							CalculatingIndex(double fXAssignedIndex, double fYAssignedIndex, double fZAssignedIndex, double fAssignedCount[3]); ///< Calulating unit cell index
	void									CopyInnerAtomIndex(CGeometricUnitCell srcUnitCell); ///< Copy atom id from source. This functino for periodic atom setting
	static void								SetFullFillIndex(int nIndex){ m_nFullFillIndex = nIndex; } ///< Changing Full fill neighbor index
	
private:
	int										IsMachedNeighborRule(CGeometricAtom *pCompare1, CGeometricAtom *pCompare2, std::vector<CGeometricCoordination> *pNeighborRelation, int &nCheckFill); ///< Checking neighbor with rule
	void									FinalSubElement(); ///< Finalizing SubElement
	bool									FindingNeighborInUnitcell(CGeometricUnitCell *pUnitcell, CGeometricAtom *pCompare1, CGeometricAtom::ATOM_TYPE type1, std::vector<CGeometricCoordination> *pNeighborRelation, int &nCheckFill); ///< Finding neighbor in same unit cell
	void									SetPeriodicDirection(int periodicDirection); ///< Set periodic direction
	void									AddPeridoicDirection(CGeometricAtom::PERIODIC_DIRECTION periodicDirection); ///< Adding periodic direction

	static double							m_fLength[3]; ///< Unit cell length
	static double							m_SubElementID; ///< Maxium atom ID in shape
	double									m_fAssignedIndex[3]; ///< Assign index
	std::vector<CGeometricUnitCell>			*m_vectUnitCellInShape; ///< Unit cell list in shape
	std::vector<CGeometricUnitCell>			*m_vectUnitCellInPrev; ///< Front side unit cell list in shape
	std::vector<CGeometricUnitCell>			*m_vectUnitCellInNext; ///< Back side unit cell list in shape
	CGeometricCoordination					m_coordination; ///< Coordination of unit cell
	std::vector<CGeometricAtom>				m_vectIntenalAtom; ///< Atom in unit cell
	std::vector<double>						m_vectNeighborCellID; ///< Neighbor unit cell list
	double									m_fUnitCellID; ///< Unit cell ID
	bool									m_bPeriodicElement; ///< Periodic element flag
	int										m_periodicDirection; ///< Periodic direction information
};

