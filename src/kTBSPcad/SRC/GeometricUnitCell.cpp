/**
	@file		GeometricUnitCell.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric unit cell
*/
#include "Global.h"
#include "GeometricUnitCell.h"
#include "GeometricAtomFactory.h"
#include "MPIManager.h"
#include "GeometricAtom.h"
#include <math.h>


double CGeometricUnitCell::m_fLength[3];
double CGeometricUnitCell::m_SubElementID = ATOM_DEFAULT_INDEX + 1;
int CGeometricUnitCell::m_nFullFillIndex = 15;

CGeometricUnitCell::CGeometricUnitCell()
{
	m_fUnitCellID = -1;
	m_bPeriodicElement = false;
	
	m_fAssignedIndex[_X] = 0;
	m_fAssignedIndex[_Y] = 0;
	m_fAssignedIndex[_Z] = 0;
}

CGeometricUnitCell::~CGeometricUnitCell()
{
	FinalSubElement();
}

void CGeometricUnitCell::SetLength(double fLength[3], double fOriginLength[3])
{ 
	m_fLength[_X] = fOriginLength[_X];
	m_fLength[_Y] = fOriginLength[_Y];
	m_fLength[_Z] = fOriginLength[_Z];
}

/**
	@param coordination: Coordination
*/
void CGeometricUnitCell::SetCoordination(CGeometricCoordination coordination)
{
	m_coordination.SetCoordination(coordination.GetCoordinationAll());
}

/**
	@param pfCoordination: Coordination buffer
*/
void CGeometricUnitCell::SetCoordination(double* pfCoordination)
{
	m_coordination.SetCoordination(pfCoordination);
}

/**
	@param fXCoordination: x Coordination
	@param fYCoordination: y Coordination
	@param fZCoordination: z Coordination
*/
void CGeometricUnitCell::SetCoordination(double fXCoordination, double fYCoordination, double fZCoordination)
{
	m_coordination.SetCoordination(fXCoordination, fYCoordination, fZCoordination);
}

/**
	@param lpParam: Input parameter parsing from command file
*/
void CGeometricUnitCell::ArrangeAtom(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	int								i, nSize;

	nSize = CGeometricAtomFactory::m_vectAtomList_1.size();
	for (i = 0; i < nSize; ++i)
	{
		CGeometricCoordination		AtomCoordnation = CGeometricAtomFactory::m_vectAtomList_1[i].GetCoordination();
		CGeometricAtom				SubElement;

		AtomCoordnation.SetOffset(m_coordination);
		SubElement.SetType(CGeometricAtom::A, CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[0], CGeometricAtom::A));
		SubElement.SetDomainMaterial(CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[0]));
		SubElement.SetCoordination(AtomCoordnation);
		m_vectIntenalAtom.push_back(SubElement);
	}

	nSize = CGeometricAtomFactory::m_vectAtomList_2.size();
	for (i = 0; i < nSize; ++i)
	{
		CGeometricCoordination		AtomCoordnation = CGeometricAtomFactory::m_vectAtomList_2[i].GetCoordination();
		CGeometricAtom				SubElement;

		AtomCoordnation.SetOffset(m_coordination);
		SubElement.SetCoordination(AtomCoordnation);
		SubElement.SetType(CGeometricAtom::C, CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[0], CGeometricAtom::C));
		SubElement.SetDomainMaterial(CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[0]));
		m_vectIntenalAtom.push_back(SubElement);
	}
}

/**
	@param lpParam: Input parameter parsing from command file
*/
void CGeometricUnitCell::SetSubDomainMaterial(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	double				cx, cy, cz;
	int					i, j, nSize = m_vectIntenalAtom.size();

	for (j = 0; j < lpParam->nSubDomainNumber; ++j)
	{
			for (i = 0; i < nSize; ++i)
			{
				CGeometricCoordination	 coordination = m_vectIntenalAtom[i].GetCoordination();
		
				cx = coordination.GetCoordination(_X);
				cy = coordination.GetCoordination(_Y);
				cz = coordination.GetCoordination(_Z);
				
				if (cx < lpParam->fOrigin[j+1][0] || cx > (lpParam->fOrigin[j+1][0] + lpParam->fShapeLength[j+1][0]))
					continue;
		
				switch (lpParam->nShape[j + 1])
				{
				case BOX_SHAPE:
					if (cy < lpParam->fOrigin[j + 1][1] || cy >(lpParam->fOrigin[j + 1][1] + lpParam->fShapeLength[j + 1][1]))
						continue;

					if (cz < lpParam->fOrigin[j + 1][2] || cz >(lpParam->fOrigin[j + 1][2] + lpParam->fShapeLength[j + 1][2]))
						continue;
					break;
				case CYLINDER_SHAPE:
					if ((pow(((cy - lpParam->fOrigin[j + 1][_Y]) - (lpParam->fShapeLength[j + 1][_Y] / 2)), 2) / pow(lpParam->fShapeLength[j + 1][_Y] / 2, 2)) +
						pow(((cz - lpParam->fOrigin[j + 1][_Z]) - (lpParam->fShapeLength[j + 1][_Z] / 2)), 2) / pow(lpParam->fShapeLength[j + 1][_Z] / 2, 2) > 1)
						continue;
					break;
				}

				MATERIAL_INDEX	nMaterialType;

				nMaterialType = CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[j + 1], m_vectIntenalAtom[i].GetType());
				m_vectIntenalAtom[i].SetMaterial(nMaterialType);
			}
	}

}

/**
	@param ShapeCoordination: Coordination of shape
	@param fLength: Length of shape
	@param szShape: Form of shape
	@return Atom count
*/
unsigned int CGeometricUnitCell::NumberingSubElement(CGeometricCoordination ShapeCoordination, double fLength[3], int nShapeType, char *pszDomainMatName)
{
	double				cx, cy, cz;
	int					i, nSize = m_vectIntenalAtom.size();
	unsigned int		count = 0;

	for (i = 0; i < nSize; ++i)
	{
		CGeometricCoordination	 coordination = m_vectIntenalAtom[i].GetCoordination();
		
		cx = coordination.GetCoordination(_X);
		cy = coordination.GetCoordination(_Y);
		cz = coordination.GetCoordination(_Z);
				
		if (cx < 0 || cx > ShapeCoordination.GetCoordination(_X) + fLength[_X])
		{
			if( fabs(cx - (ShapeCoordination.GetCoordination(_X) + fLength[_X])) > GENERAL_TOLERANCE)
			{
				//printf("cx: %10.10f, cy: %10.10f, cz %10.10f\n", cx, cy, cz);
				continue;
			}
		}
		
		switch (nShapeType)
		{
		case BOX_SHAPE:
			if (cy < 0 || cy > ShapeCoordination.GetCoordination(_Y) + fLength[_Y])
				continue;

			if (cz < 0 || cz > ShapeCoordination.GetCoordination(_Z) + fLength[_Z])
				continue;
			break;
		case CYLINDER_SHAPE:
			if ((pow((cy - (fLength[_Y] / 2)), 2) / pow(fLength[_Y] / 2, 2)) +
				pow((cz - (fLength[_Z] / 2)), 2) / pow(fLength[_Z] / 2, 2) > 1)
				continue;
			break;
		}

		count++;

		MATERIAL_INDEX	nMaterialType;

		nMaterialType = CGeometricAtomFactory::GetMaterialNumber(pszDomainMatName, m_vectIntenalAtom[i].GetType());
		m_vectIntenalAtom[i].SetMaterial(nMaterialType);
		m_vectIntenalAtom[i].SetID(m_SubElementID++);
	}

	return count;
}

/**
	@param fXAssignIndex: Assign index of x
	@param fYAssignIndex: Assign index of y
	@param fZAssignIndex: Assign index of z
*/
void CGeometricUnitCell::SetAssignIndex(double  fXAssignIndex, double fYAssignIndex, double fZAssignIndex)
{
	m_fAssignedIndex[_X] = floor(fXAssignIndex);
	m_fAssignedIndex[_Y] = floor(fYAssignIndex);
	m_fAssignedIndex[_Z] = floor(fZAssignIndex);
}

/**
	@param fAssignedCount: Assign index array
	@param bFrontFace: Is this shape is front end face
	@param bBackEnd: Is this shape is back end face
*/
void CGeometricUnitCell::CheckingNeighborCandiate(double fAssignedCount[3], bool bFrontFace, bool bBackEnd)
{
	double				cx[3], cy[3], cz[3];
	int					cxCount = 1, cyCount = 1, czCount = 1;
	int					x, y, z;

	cx[0] = m_fAssignedIndex[_X];
	cy[0] = m_fAssignedIndex[_Y];
	cz[0] = m_fAssignedIndex[_Z];

	if (cx[0] > 0 || (cx[0] == 0 && false == bFrontFace))
		cx[cxCount++] = cx[0] - 1;

	if (cy[0] > 0)
		cy[cyCount++] = cy[0] - 1;

	if (cz[0] > 0)
		cz[czCount++] = cz[0] - 1;

	if (cx[0] < fAssignedCount[_X] - 1 || (cx[0] == fAssignedCount[_X] - 1 && false == bBackEnd))
		cx[cxCount++] = cx[0] + 1;

	if (cy[0] < fAssignedCount[_Y] - 1)
		cy[cyCount++] = cy[0] + 1;

	if (cz[0] < fAssignedCount[_Z] - 1)
		cz[czCount++] = cz[0] + 1;

	for (x = 0; x < cxCount; ++x)
	{
		for (y = 0; y < cyCount; ++y)
		{
			for (z = 0; z < czCount; ++z)
			{
				if (0 == x && 0 == y && 0 == z)
					continue;

				m_vectNeighborCellID.push_back(CalculatingIndex(cx[x], cy[y], cz[z], fAssignedCount));
			}
		}
	}
}

/**
	@param fIndex: Index of atom
	@return Pointer of atom instance
*/
CGeometricAtom* CGeometricUnitCell::GetSubElementAt(double fIndex)
{
	if (fIndex >= m_vectIntenalAtom.size())
		return NULL;

	return &m_vectIntenalAtom[(int)floor(fIndex)];
}

/**
	@param fID: Index of atom
	@return Pointer of atom instance
*/
CGeometricAtom* CGeometricUnitCell::GetSubElementByID(double fID)
{
	int							nSize, i;

	nSize = m_vectIntenalAtom.size();
	for( i = 0 ;i < nSize ; ++ i )
	{
		if( fID == m_vectIntenalAtom[i].GetID() )
			return &m_vectIntenalAtom[i];
	}

	return NULL;
}

void CGeometricUnitCell::FinalSubElement()
{
	m_vectIntenalAtom.clear();
}

/**
	@param fXAssignedIndex: x direction index
	@param fYAssignedIndex: y direciton index
	@param fZAssignedIndex: z direction index
	@param fAssignedCount: Assigend count of shape 
	@return Unitcell index
*/
double CGeometricUnitCell::CalculatingIndex(double fXAssignedIndex, double fYAssignedIndex, double fZAssignedIndex, double fAssignedCount[3])
{
	return fXAssignedIndex * floor(fAssignedCount[1]) * floor(fAssignedCount[2]) + fYAssignedIndex * floor(fAssignedCount[2]) + fZAssignedIndex;
}

/**
	@param srcUnitCell: Source unit cell
*/
void CGeometricUnitCell::CopyInnerAtomIndex(CGeometricUnitCell srcUnitCell)
{
	int				i, nSize = srcUnitCell.GetSubElementSize();
	for (i = 0; i < nSize; ++i)
		m_vectIntenalAtom[i].SetID(srcUnitCell.GetSubElementAt(i)->GetID());
}

/**
	@param fShift: Shift value
*/
void CGeometricUnitCell::ShiftAtomID(double fShift)
{
	int				i, nSize = m_vectIntenalAtom.size();

	for (i = 0; i < nSize; ++i)
		m_vectIntenalAtom[i].ShiftID(fShift);
}

/**
	@param fShift: Shift value
*/
void CGeometricUnitCell::ShiftID(double fShift)
{
	int				i, nSize = m_vectNeighborCellID.size();

	m_fUnitCellID += fShift; 
	for (i = 0; i < nSize; ++i)
		m_vectNeighborCellID[i] += fShift;
}

/**
	@param pfAssignCount: Assign count of shape
	@param pSurfaceList: Surface atom list
*/
void CGeometricUnitCell::BuildNeighborInformation(double *pfAssignCount, std::vector<CGeometricAtom*> *pSurfaceList)
{
	double 										i, j, nSecondIndex, nSize;
	int											nCheckFill = 0;
	int											nMatchingIndex;
	CGeometricAtom								*pCompare1, *pCompare2, *pAtom;
	CGeometricAtom::ATOM_TYPE					type1, type2;
	std::vector<CGeometricCoordination>			*pNeighborRelation = NULL;
	bool										bFindAll = false;

	nSize = m_vectIntenalAtom.size();
	for (i = 0; i < nSize; ++i)
	{
		if (ATOM_DEFAULT_INDEX == m_vectIntenalAtom[(unsigned int)i].GetID())
			continue;

		pCompare1 = &m_vectIntenalAtom[(unsigned int)i];
		type1 = pCompare1->GetType();

		if (CGeometricAtom::A == type1)
			pNeighborRelation = &CGeometricAtomFactory::m_vectNeighborRelation1To2;
		else
			pNeighborRelation = &CGeometricAtomFactory::m_vectNeighborRelation2To1;
		
		bFindAll = false;
		nCheckFill = 0;
		/// Finding internally first
		nSecondIndex = -1;
		for (j = 0; j < nSize - 1; ++j)
		{
			nSecondIndex++;

			if (nSecondIndex == i)
				nSecondIndex++;

			pCompare2 = &m_vectIntenalAtom[(unsigned int)nSecondIndex];

			type2 = pCompare2->GetType();
			if (type1 == type2)
				continue;

			nMatchingIndex = IsMachedNeighborRule(pCompare1, pCompare2, pNeighborRelation, nCheckFill);

			if (-1 != nMatchingIndex)
			{
				pCompare1->SetNeighbor(nMatchingIndex, pCompare2);
				nCheckFill |= (int)(pow((double)2, (int)nMatchingIndex));
			}

			if (m_nFullFillIndex == nCheckFill)
			{
				bFindAll = true;
				break;
			}
		}
				
		if (bFindAll)
			continue;

		/// Finding neighbor unitcell internal
		int		nNeighborUnitcellSize = m_vectNeighborCellID.size();

		for (j = 0; j < nNeighborUnitcellSize; ++j)
		{
			double						fNeighborID = m_vectNeighborCellID[(unsigned int)j];
			CGeometricUnitCell			NeighborCell;

#ifndef DISABLE_MPI_ROUTINE
			if (fNeighborID < 0)
			{
				if( m_vectUnitCellInPrev->size() > 0 )
				{
					NeighborCell = m_vectUnitCellInPrev->at((int)fNeighborID + (int)(floor(pfAssignCount[_Y]) * floor(pfAssignCount[_Z])));
					bFindAll = FindingNeighborInUnitcell(&NeighborCell, pCompare1, type1, pNeighborRelation, nCheckFill);
				}
			}
			else if (fNeighborID >= m_vectUnitCellInShape->size())
			{
				if( m_vectUnitCellInNext->size() > 0 )
				{
					NeighborCell = m_vectUnitCellInNext->at((int)fNeighborID - (int)(floor(pfAssignCount[_X]) * floor(pfAssignCount[_Y]) * floor(pfAssignCount[_Z])));
					bFindAll = FindingNeighborInUnitcell(&NeighborCell, pCompare1, type1, pNeighborRelation, nCheckFill);
				}
			}
			else
#endif //DISABLE_MPI_ROUTINE
			{
				NeighborCell = m_vectUnitCellInShape->at((unsigned int)fNeighborID);
				bFindAll = FindingNeighborInUnitcell(&NeighborCell, pCompare1, type1, pNeighborRelation, nCheckFill);
			}

			if (bFindAll)
				break;
		}
				
		///< It looks like don't need Under 2 line
		if (bFindAll)
			continue;
	}

	for (i = 0; i < nSize; ++i)
	{
		int			nNeighborSize;
		if (ATOM_DEFAULT_INDEX == m_vectIntenalAtom[(unsigned int)i].GetID())
			continue;

		pAtom = &m_vectIntenalAtom[(unsigned int)i];
		nNeighborSize = pAtom->GetNeighborCount();
		for (j = 0; j < nNeighborSize; ++j)
		{
			if (ATOM_DEFAULT_INDEX == pAtom->GetNeighborAtomID(j))
			{
				pSurfaceList->push_back(pAtom);
				break;
			}
		}
	}
}

/**
	@param pCompare1: First comparing target atom
	@param pCompare2: Second comparing target atom
	@param pNeighborRelation: Neighbor relation rule
	@param [out] nCheckFill: finding result of first comparing target atom's neighbor
	@return Neighbor index
*/
int CGeometricUnitCell::IsMachedNeighborRule(CGeometricAtom *pCompare1, CGeometricAtom *pCompare2, std::vector<CGeometricCoordination> *pNeighborRelation, int &nCheckFill)
{
	int							i, nSize;
	CGeometricCoordination		coordination1;
	CGeometricCoordination		coordination2 = pCompare2->GetCoordination();
	
	nSize = pNeighborRelation->size();
	for (i = 0; i < nSize; ++i)
	{
		double		fNeighbor = pCompare1->GetNeighborAtomID(i);
		if (ATOM_DEFAULT_INDEX != fNeighbor)
			continue;

		coordination1 = pCompare1->GetCoordination();
		coordination1.SetOffset(pNeighborRelation->at(i));
		
		if (coordination2 == coordination1)
			return i;
	}

	return -1;
}

/**
	@param pUnitcell: Searching target unit cell
	@param pCompare1: First comparing target atom
	@param type1: First compparing target atom type
	@param pNeighborRelation: Neighbor relation rule
	@param [out] nCheckFill: finding result of first comparing target atom's neighbor
	@return Finding neighbor all or not yet
*/
bool CGeometricUnitCell::FindingNeighborInUnitcell(CGeometricUnitCell *pUnitcell, CGeometricAtom *pCompare1, CGeometricAtom::ATOM_TYPE type1, std::vector<CGeometricCoordination> *pNeighborRelation, int &nCheckFill)
{
	int											i, nSize = pUnitcell->GetSubElementSize();
	CGeometricAtom::ATOM_TYPE					type2;
	int											nMatchingIndex;

	for (i = 0; i < nSize; ++i)
	{
		CGeometricAtom *pCompare2 = pUnitcell->GetSubElementAt(i);
		type2 = pCompare2->GetType();
		/*if (type1 == type2)
			continue;*/

		nMatchingIndex = IsMachedNeighborRule(pCompare1, pCompare2, pNeighborRelation, nCheckFill);

		if (-1 != nMatchingIndex)
		{
			pCompare1->SetNeighbor(nMatchingIndex, pCompare2);
			nCheckFill |= (int)(pow((double)2, (int)nMatchingIndex));
		}

		if (15 == nCheckFill)
			return true;
	}

	return false;
}

/**
	@param [out] pBuffer: Data buffer to save serialization result
*/
void CGeometricUnitCell::Serialize(double *pBuffer)
{
	int				i, nSize = m_vectIntenalAtom.size();
	int				nPos = 0;

	for( i = 0; i < nSize;++i)
	{
		pBuffer[nPos++] = m_vectIntenalAtom[i].GetID();
		pBuffer[nPos++] = (double)m_vectIntenalAtom[i].GetType();
		pBuffer[nPos++] = (double)m_vectIntenalAtom[i].GetMaterialNumber();
		pBuffer[nPos++] = (double)m_vectIntenalAtom[i].IsPeriodicAtom();
		pBuffer[nPos++] = m_vectIntenalAtom[i].GetCoordination().GetCoordination(_X);
		pBuffer[nPos++] = m_vectIntenalAtom[i].GetCoordination().GetCoordination(_Y);
		pBuffer[nPos++] = m_vectIntenalAtom[i].GetCoordination().GetCoordination(_Z);
		pBuffer[nPos++] = (double)m_vectIntenalAtom[i].GetPeriodicDirection();
	}
}

/**
	@param pBuffer: Source data buffer for serialization 
*/
void CGeometricUnitCell::Deserialize(double *pBuffer)
{
	int				i, nSize = CGeometricAtomFactory::GetAtomCountInUnitcell();
	int				nPos = 0;

	for( i = 0; i < nSize;++i)
	{
		CGeometricAtom		atom;

		atom.SetID(pBuffer[nPos++]);
		if( 0 == pBuffer[nPos++])
			atom.SetType(CGeometricAtom::A, (MATERIAL_INDEX)((int)pBuffer[nPos++]));
		else
			atom.SetType(CGeometricAtom::C, (MATERIAL_INDEX)((int)pBuffer[nPos++]));
		
		atom.SetPeriodic((bool)pBuffer[nPos++]);
		
		double		x = pBuffer[nPos++];
		double		y = pBuffer[nPos++];
		double		z = pBuffer[nPos++];
		atom.SetCoordination(x, y, z);
		atom.SetPeriodicDirection((int)pBuffer[nPos++]);
		m_vectIntenalAtom.push_back(atom);
	}
}

/**
	@param bPeriodic: Periodic flag
	@param periodicDirection: Periodic direction
*/
void CGeometricUnitCell::SetPeriodic(bool bPeriodic, int periodicDirection)
{
	int				i, nSize = CGeometricAtomFactory::GetAtomCountInUnitcell();
	int				nPos = 0;

	m_bPeriodicElement = bPeriodic;
	m_periodicDirection = periodicDirection;
	for (i = 0; i < nSize; ++i)
	{
		m_vectIntenalAtom[i].SetPeriodic(bPeriodic);
		m_vectIntenalAtom[i].SetPeriodicDirection(periodicDirection);
	}
}

/**
	@param pVect: vector of unit cell
	@param pVectPrev: vector of previous unit cell
	@param pVectNext: vector of next unit cell
*/
void CGeometricUnitCell::SetUnitcellList(std::vector<CGeometricUnitCell> *pVect, std::vector<CGeometricUnitCell> *pVectPrev, std::vector<CGeometricUnitCell> *pVectNext)
{
	m_vectUnitCellInShape = pVect; 
	m_vectUnitCellInPrev = pVectPrev;
	m_vectUnitCellInNext = pVectNext;
}

/**
	@param periodicDirection: Periodic direction
*/
void CGeometricUnitCell::SetPeriodicDirection(int periodicDirection)
{
	int				i, nSize = CGeometricAtomFactory::GetAtomCountInUnitcell();

	for (i = 0; i < nSize; ++i)
		m_vectIntenalAtom[i].SetPeriodicDirection(periodicDirection);
}

/**
	@param periodicDirection: Periodic direction
*/
void CGeometricUnitCell::AddPeridoicDirection(CGeometricAtom::PERIODIC_DIRECTION periodicDirection)
{
	int				i, nSize = CGeometricAtomFactory::GetAtomCountInUnitcell();

	for (i = 0; i < nSize; ++i)
		m_vectIntenalAtom[i].AddPeridoicDirection(periodicDirection);
}
