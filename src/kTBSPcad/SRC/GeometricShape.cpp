/**
	@file		GeometricShape.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric shape
*/
#include "stdafx.h"
#include "Global.h"
#include "GeometricShape.h"
#include "GeometricAtom.h"
#include "Utility.h"
#include "MPIManager.h"
#include "GeometricAtomFactory.h"
#include <math.h>
#include "MaterialParam.h"
#include "ZincblendeParam.h"
#include "GeometricParameter.h"
#include "TwoCenterl.h"
#include <algorithm>

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

CGeometricUnitCellInfo_zincblende CGeometricShape::m_UnitCellInfo_zincblende;
CGeometricUnitCellInfo_cubic CGeometricShape::m_UnitCellInfo_cubic;
IGeometricUnitCellInfo *CGeometricShape::m_pUnitCellInfo;
CMatrixOperation::CDMatrix CGeometricShape::m_rotationMatrix;

CGeometricShape::CGeometricShape()
{
	InitShape();
}

CGeometricShape::~CGeometricShape()
{
	FinalShape();
}

/**
	@param x: x coordination
	@param y: y coordination
	@param z: z coordination
*/
void CGeometricShape::SetOriginCoordination(double x, double y, double z)
{
	m_originCoordination.SetCoordination(x, y, z);
}

/**
	@param x_axis: x direction information
	@param y_axis: y direction information
	@param z_axis: z direction information
*/
void CGeometricShape::SetDirection(double x_axis, double y_axis, double z_axis)
{
	m_shapDirection.SetDirection(x_axis, y_axis, z_axis);
}

/**
	@param lx: x direction length
	@param ly: y direction length
	@param lz: z direction length
*/
void CGeometricShape::SetLength(double lx, double ly, double lz)
{
	m_fLength[_X] = lx;
	m_fLength[_Y] = ly;
	m_fLength[_Z] = lz;
}

/**
	@param pszType: Material type information
*/
void CGeometricShape::SetMaterialType(char *pszType)
{
	if (!strcmp(pszType, "Si"))
		SetMaterialType(Si);
	else if (!strcmp(pszType, "GaAs"))
		SetMaterialType(GaAs);
	else if (!strcmp(pszType, "InAs"))
		SetMaterialType(InAs);
}

/**
	@param pszForm: Shape form
*/
void CGeometricShape::SetShapeForm(char *pszForm)
{
	if (!strcmp(pszForm, "Box"))
		SetShapeForm(BOX_SHAPE);
	else if (!strcmp(pszForm, "Cylinder"))
		SetShapeForm(CYLINDER_SHAPE);
}

/**
	@param lpParam: Input parameter parsing from command file
	@return Function working success or not
*/
bool CGeometricShape::FillUnitcell(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	bool			bRtn;
	
	bRtn = CalculateUnitcellCount();
	if( !bRtn )
		return bRtn;
	
	ArrangeUnitCell(lpParam);
	CheckingNeighborCandiate();

	return bRtn;
}

void CGeometricShape::BuildNeighborInformation()
{
	int					i, nSize = m_vectUnitCell.size();

	for (i = 0; i < nSize; ++i)
	{
		if( !m_vectUnitCell[i].IsPeriodicUnitCell() )
			m_vectUnitCell[i].BuildNeighborInformation(m_fAssignedCount, GetSurfaceAtomList());
	}
}

/**
	@param x: x direction unitcell index
	@param y: y direction unitcall index
	@param z: z direction unitcell index
	@param maxX: x direction max index of unitcell
	@param maxY: y direction max index of unitcell
	@param maxZ: z direction max index of unitcell
*/
int CGeometricShape::GetPeriodicDirection(int x, int y, int z, int maxX, int maxY, int maxZ)
{
	int					nRtn = CGeometricAtom::NONE;

	if (0 == x && true == m_bConsiderBoundaryCondition[_X])
#ifndef DISABLE_MPI_ROUTINE
	if( CMPIManager::IsRootRank() )
			nRtn |= CGeometricAtom::X_DIRECTION;
#else //DISABLE_MPI_ROUTINE
		nRtn |= CGeometricAtom::X_DIRECTION;
#endif //DISABLE_MPI_ROUTINE

	if (0 == y && true == m_bConsiderBoundaryCondition[_Y])
		nRtn |= CGeometricAtom::Y_DIRECTION;

	if (0 == z && true == m_bConsiderBoundaryCondition[_Z])
		nRtn |= CGeometricAtom::Z_DIRECTION;

	if (maxX - 1 == x && true == m_bConsiderBoundaryCondition[_X])
#ifndef DISABLE_MPI_ROUTINE
	if( CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() -1 )
			nRtn |= CGeometricAtom::X_DIRECTION;
#else //DISABLE_MPI_ROUTINE
		nRtn |= CGeometricAtom::X_DIRECTION;
#endif //DISABLE_MPI_ROUTINE

	if (maxY - 1 == y && true == m_bConsiderBoundaryCondition[_Y])
		nRtn |= CGeometricAtom::Y_DIRECTION;

	if (maxZ - 1 == z && true == m_bConsiderBoundaryCondition[_Z])
		nRtn |= CGeometricAtom::Z_DIRECTION;

	return nRtn;
}

/**
	@param x: x direction unitcell index
	@param y: y direction unitcall index
	@param z: z direction unitcell index
	@param maxX: x direction max index of unitcell
	@param maxY: y direction max index of unitcell
	@param maxZ: z direction max index of unitcell
	@return If it is in bondary condition return true, else return false
*/
bool CGeometricShape::IsInBoundaryCondition(int x, int y, int z, int maxX, int maxY, int maxZ)
{
	bool			bRtn = false;

	if (0 == x && true == m_bConsiderBoundaryCondition[_X])
#ifndef DISABLE_MPI_ROUTINE
	{
		if( CMPIManager::IsRootRank() )
			return bRtn;
	}
#else //DISABLE_MPI_ROUTINE
		return bRtn;
#endif //DISABLE_MPI_ROUTINE

	if (0 == y && true == m_bConsiderBoundaryCondition[_Y])
		return bRtn;

	if (0 == z && true == m_bConsiderBoundaryCondition[_Z])
		return bRtn;

	if (maxX - 1 == x && true == m_bConsiderBoundaryCondition[_X])
#ifndef DISABLE_MPI_ROUTINE
	{
		if( CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() -1 )
			return bRtn;
	}
#else //DISABLE_MPI_ROUTINE
		return bRtn;
#endif //DISABLE_MPI_ROUTINE

	if (maxY - 1 == y && true == m_bConsiderBoundaryCondition[_Y])
		return bRtn;

	if (maxZ - 1 == z && true == m_bConsiderBoundaryCondition[_Z])
		return bRtn;

	bRtn = true;
	return bRtn;
}

void CGeometricShape::FreeUnitCellList()
{
	m_vectUnitCell.clear();
	m_vectPrevUnitCell.clear();
	m_vectNextUnitCell.clear();
	m_vectSurfaceAtom.clear();
}

void CGeometricShape::InitShape()
{
	m_originCoordination.SetCoordination(0.0, 0.0, 0.0);
	m_shapDirection.SetDirection(1, 0, 0);
	m_fLength[_X] = 0;
	m_fLength[_Y] = 0;
	m_fLength[_Z] = 0;
	m_MaterialType = Si;
	m_ShapeForm = BOX_SHAPE;
	m_bConsiderBoundaryCondition[_X] = false;
	m_bConsiderBoundaryCondition[_Y] = false;
	m_bConsiderBoundaryCondition[_Z] = false;
	m_bFrontFace = false;
	m_bBackendFace = false;
	m_fTotalAtomCountinMPI= 0;
	m_fAtomIDStartIndex = 0;
	m_pUnitCellInfo = NULL;
	m_nAtomFirstLayer = 0;
	m_nAtomLastLayer = 0;
	m_fUnitCellLength[_X] = 0;
	m_fUnitCellLength[_Y] = 0;
	m_fUnitCellLength[_Z] = 0;
	m_nHandlingUnitcellCount = 1;
}

void CGeometricShape::FinalShape()
{
	FreeUnitCellList();
}

bool CGeometricShape::CalculateUnitcellCount()
{
	double				fXTotalCount;
	double				fXAssignCount, fYAssignCount, fZAssignCount;
	double				fUnitcellLength[3];
	bool				bRtn = false;
	bool				bPaddingUnitCell = false;
	char				szMsg[1024];
	
	fUnitcellLength[_X] = CGeometricUnitCell::GetLength(_X);
	fUnitcellLength[_Y] = CGeometricUnitCell::GetLength(_Y);
	fUnitcellLength[_Z] = CGeometricUnitCell::GetLength(_Z);

	m_fUnitCellLength[_X] = CGeometricUnitCell::GetLength(_X);
	m_fUnitCellLength[_Y] = CGeometricUnitCell::GetLength(_Y);
	m_fUnitCellLength[_Z] = CGeometricUnitCell::GetLength(_Z);

	fXTotalCount = floor(m_fLength[_X] / fUnitcellLength[_X]);
	if( !m_bConsiderBoundaryCondition[_X])
		bPaddingUnitCell = true;
	
	if( m_bConsiderBoundaryCondition[_Y])
		fYAssignCount = floor(m_fLength[_Y] / fUnitcellLength[_Y]) + 2;
	else
		fYAssignCount = ceil(m_fLength[_Y] / fUnitcellLength[_Y]);

	if( m_bConsiderBoundaryCondition[_Z])
		fZAssignCount = floor(m_fLength[_Z] / fUnitcellLength[_Z]) + 2;
	else
		fZAssignCount = ceil(m_fLength[_Z] / fUnitcellLength[_Z]);

#ifdef DISABLE_MPI_ROUTINE
	fXAssignCount = fXTotalCount;

	if (bPaddingUnitCell)
	{
		fXAssignCount++;
		fXTotalCount++;
	}

#else
	if( 1 == CMPIManager::GetTotalNodeCount() )
	{
		fXAssignCount = fXTotalCount;
		if (bPaddingUnitCell)
		{
			fXAssignCount++;
			fXTotalCount++;
		}
	}
	else
	{
		int				nNodeCount = CMPIManager::GetTotalNodeCount();
		unsigned int	nRank = (unsigned int)CMPIManager::GetCurrentRank();

		if( 1 > fXTotalCount / nNodeCount )
			return bRtn;

		unsigned int			nBaseCount, nRestCount;
		
		fXTotalCount /= m_nHandlingUnitcellCount;
		nBaseCount = (unsigned int)floor(fXTotalCount / nNodeCount);
		nRestCount = (unsigned int)floor(fXTotalCount) - nBaseCount * nNodeCount;

		fXAssignCount = nBaseCount;
		if( nRank < nRestCount )
			fXAssignCount += 1;

		if( true == bPaddingUnitCell && CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1 )
			fXAssignCount += 1;

		fXAssignCount *= m_nHandlingUnitcellCount;

		//m_fLength[LX] = fXAssignCount * fUnitcellLength[LX];

		unsigned int			nExtraAdding = 0;
#ifdef _WIN32
		nExtraAdding = min(nRestCount, nRank);
#else
		nExtraAdding = std::min(nRestCount, nRank);
#endif

		if (nRank > 0)
		{
			double			cx;

			cx = (nBaseCount * m_nHandlingUnitcellCount * nRank + nExtraAdding * m_nHandlingUnitcellCount) * fUnitcellLength[_X];
			m_originCoordination.SetOffset(cx, 0, 0);
		}

		if( fXAssignCount * fUnitcellLength[_X] + m_originCoordination.GetCoordination(_X) > m_fLength[_X] )
			m_fLength[_X] = m_fLength[_X] - m_originCoordination.GetCoordination(_X);
		else
			m_fLength[_X] = fXAssignCount * fUnitcellLength[_X];

#ifdef SHOW_DEBUG_STRING
	
		if( CMPIManager::IsRootRank())
		{
			sprintf(szMsg, "TotalAssignCount: %7f\n", fXTotalCount);
			CUtility::ShowMsg(szMsg);
		}

		sprintf(szMsg, "%d rank: Xoffset: %7f, LX: %7f, Assign Count: %7f\n", CMPIManager::GetCurrentRank(), m_originCoordination.GetCoordination(_X), m_fLength[_X], fXAssignCount);
		CUtility::ShowMsg(szMsg);

#endif //SHOW_DEBUG_STRING
	}
#endif //DISABLE_MPI_ROUTINE

	if (m_bConsiderBoundaryCondition[_X])
	{
		if (m_bFrontFace)
			fXAssignCount++;

		if (true == m_bBackendFace)
			fXAssignCount++;
	}
	
	m_fAssignedCount[_X] = fXAssignCount;
	m_fAssignedCount[_Y] = fYAssignCount;
	m_fAssignedCount[_Z] = fZAssignCount;




#ifndef _WIN32
	if( CMPIManager::IsRootRank())
	{
		fXAssignCount = CMPIManager::AllReduceDouble(fXAssignCount); ///< Only for Show unitcell count
#endif //_WIN32
		sprintf(szMsg, "-Unitcell counts: X-axis[%2.1f], Y-axis[%2.1f], Z-axis[%2.1f]\n", fXAssignCount, fYAssignCount, fZAssignCount);
		CUtility::ShowMsg(szMsg);
#ifndef _WIN32
	}
	else
		fXAssignCount = CMPIManager::AllReduceDouble(fXAssignCount); ///< Only for Show unitcell count
#endif //_WIN32

	bRtn = true;
	return bRtn;
}

/**
	@param lpParam: Input parameters parsing from command file
*/
void CGeometricShape::ArrangeUnitCell(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	int							x, y, z, maxX, maxY, maxZ;
	CGeometricCoordination		currentPos, refPos;
	double						fUnitcellLength[3];
	double						fUnitcellID = 0;

	fUnitcellLength[_X] = CGeometricUnitCell::GetLength(_X);
	fUnitcellLength[_Y] = CGeometricUnitCell::GetLength(_Y);
	fUnitcellLength[_Z] = CGeometricUnitCell::GetLength(_Z);

	currentPos.SetCoordination(m_originCoordination.GetCoordinationAll());

	double			fOffset[3] = { 0, };

	if (m_bConsiderBoundaryCondition[_X])
	{
		if (m_bFrontFace)
			fOffset[_X] = -fUnitcellLength[_X];
	}

	if (m_bConsiderBoundaryCondition[_Y])
		fOffset[_Y] = -fUnitcellLength[_Y];
		
	if (m_bConsiderBoundaryCondition[_Z])
		fOffset[_Z] = -fUnitcellLength[_Z];

	currentPos.SetOffset(fOffset[_X], fOffset[_Y], fOffset[_Z]);
	refPos.SetCoordination(currentPos.GetCoordinationAll());

	maxX = (int)floor(m_fAssignedCount[_X]);
	maxY = (int)floor(m_fAssignedCount[_Y]);
	maxZ = (int)floor(m_fAssignedCount[_Z]);

	CGeometricUnitCell::ResetSubElementID();
	for (x = 0; x < maxX; ++x)
	{
		currentPos.SetCoordination(currentPos.GetCoordination(_X), refPos.GetCoordination(_Y), refPos.GetCoordination(_Z));
		for (y = 0; y < maxY; ++y)
		{
			currentPos.SetCoordination(currentPos.GetCoordination(_X), currentPos.GetCoordination(_Y), refPos.GetCoordination(_Z));
			for (z = 0; z < maxZ; ++z)
			{
				CGeometricUnitCell		UnitCell;
				
				UnitCell.SetCoordination(currentPos);
				UnitCell.SetID(fUnitcellID++);
				UnitCell.ArrangeAtom(lpParam);
		
				if (IsInBoundaryCondition(x, y, z, maxX, maxY, maxZ))
				{
					//printf("[%03d] %10.10f, %10.10f, %10.10f\n", (int)(fUnitcellID - 1), currentPos.GetCoordination(CGeometricCoordination::X), currentPos.GetCoordination(CGeometricCoordination::Y), currentPos.GetCoordination(CGeometricCoordination::Z));
					unsigned int nAtom = UnitCell.NumberingSubElement(m_originCoordination, m_fLength, lpParam->nShape[0], lpParam->szDomainMat[0]);
					if (x == 0)
						m_nAtomFirstLayer += nAtom;
					if (x == 1 && m_bConsiderBoundaryCondition[_X])
						m_nAtomFirstLayer += nAtom;
					if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
					{
						if (x == maxX - 2)
							m_nAtomLastLayer += nAtom;
					}
					else
					{
						if (x == maxX - 1)
							m_nAtomLastLayer += nAtom;
					}
				}
				else
				{
					int		periodicDirection = CGeometricAtom::NONE;
					
					periodicDirection = GetPeriodicDirection(x, y, z, maxX, maxY, maxZ);
					UnitCell.SetPeriodic(true, periodicDirection);
				}

				UnitCell.SetSubDomainMaterial(lpParam);			
				UnitCell.SetAssignIndex(x, y, z);
				UnitCell.SetUnitcellList(&m_vectUnitCell, &m_vectPrevUnitCell, &m_vectNextUnitCell);
				m_vectUnitCell.push_back(UnitCell);

				currentPos.SetOffset(0, 0, fUnitcellLength[_Z]);
			}
			currentPos.SetOffset(0, fUnitcellLength[_Y], 0);
		}
		currentPos.SetOffset(fUnitcellLength[_X], 0, 0);
	}
}

#define FIND_TARGET_INDEX(targetC, AssignIndex, AssigneCount, direction)\
if (m_bConsiderBoundaryCondition[direction]) \
{\
	if (0 == AssignIndex[direction])\
	{\
		targetC = AssigneCount[direction] - 2; \
	}\
	else if (AssigneCount[direction] - 1 == AssignIndex[direction])\
	{\
		targetC = 1;\
	}\
}\

/**
	@param bXAxis: Do operation to x axis or not
*/
void CGeometricShape::PeriodicUnitCellNumbering(bool bXAxis)
{
	int				i, nSize = m_vectUnitCell.size();
	int				maxX, maxY, maxZ;
	double			targetCx, targetCy, targetCz;
	double			*pfAssignIndex = NULL;
	double			fCopyIndex = -1;

	if (true != m_bConsiderBoundaryCondition[_X] && true != m_bConsiderBoundaryCondition[_Y] && true != m_bConsiderBoundaryCondition[_Z])
		return;

	maxX = (int)floor(m_fAssignedCount[_X]);
	maxY = (int)floor(m_fAssignedCount[_Y]);
	maxZ = (int)floor(m_fAssignedCount[_Z]);

	for (i = 0; i < nSize; ++i)
	{
		if (m_vectUnitCell[i].IsPeriodicUnitCell())
		{
			pfAssignIndex = m_vectUnitCell[i].GetAssignedIndex();
			targetCx = pfAssignIndex[_X];
			targetCy = pfAssignIndex[_Y];
			targetCz = pfAssignIndex[_Z];

			FIND_TARGET_INDEX(targetCy, pfAssignIndex, m_fAssignedCount, _Y);
			FIND_TARGET_INDEX(targetCz, pfAssignIndex, m_fAssignedCount, _Z);

			if (m_bConsiderBoundaryCondition[_X])
			{
#ifdef DISABLE_MPI_ROUTINE
				FIND_TARGET_INDEX(targetCx, pfAssignIndex, m_fAssignedCount, _X);
#else //DISABLE_MPI_ROUTINE 
				if( 1 == CMPIManager::GetTotalNodeCount() )
				{
					FIND_TARGET_INDEX(targetCx, pfAssignIndex, m_fAssignedCount, _X);
				}
				else
				{
					if( 0 == pfAssignIndex[_X] && CMPIManager::IsRootRank())
					{
						targetCx = -1;
						if( false == bXAxis)
							continue;
					}
					else if (m_fAssignedCount[_X] - 1 == pfAssignIndex[_X] 
						&& CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
					{
						targetCx = pfAssignIndex[_X]+1;
						if( false == bXAxis)
							continue;
					}
				}
#endif //DISABLE_MPI_ROUTINE
			}

			fCopyIndex = CGeometricUnitCell::CalculatingIndex(targetCx, targetCy, targetCz, m_fAssignedCount);
#ifndef DISABLE_MPI_ROUTINE
			if( 1 == CMPIManager::GetTotalNodeCount() )
			{
				if( false == bXAxis )
					m_vectUnitCell[i].CopyInnerAtomIndex(m_vectUnitCell[(unsigned int)fCopyIndex]);
			}
			else
			{
				if (fCopyIndex < 0 && m_vectPrevUnitCell.size() > 0)
				{
					m_vectUnitCell[i].CopyInnerAtomIndex(m_vectPrevUnitCell[(unsigned int)(fCopyIndex + m_fAssignedCount[_Y] * m_fAssignedCount[_Z])]);
				}
				else if (fCopyIndex >= maxX * maxY * maxZ && m_vectNextUnitCell.size() > 0)
				{
					m_vectUnitCell[i].CopyInnerAtomIndex(m_vectNextUnitCell[(unsigned int)(fCopyIndex - m_fAssignedCount[_X] * m_fAssignedCount[_Y] * m_fAssignedCount[_Z])]);
				}
				else
				{
					if( false == bXAxis )
						m_vectUnitCell[i].CopyInnerAtomIndex(m_vectUnitCell[(unsigned int)fCopyIndex]);
				}
			}
#else //DISABLE_MPI_ROUTINE
			{
				if( false == bXAxis )
					m_vectUnitCell[i].CopyInnerAtomIndex(m_vectUnitCell[(unsigned int)fCopyIndex]);
			}
#endif //DISABLE_MPI_ROUTINE
		}
	}
}



/**
	@param [out] CMatrixOperation: CSR instance
	@param lpParam: Input parameters parsing from command file
	@param lpMapInfo: Atom map information
	@param nRepeatIndex: Repeat index, means k points
	@param fKValue: k value for x, y, z direction
	@return Operatoin success return true, else return false
*/
bool CGeometricShape::RefillPeriodicBinding(CMatrixOperation::CCSR *pResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, unsigned int nRepeatIndex, double fKValue[3])
{
	unsigned int						i, j, k;
	double								*pDirection = m_shapDirection.GetDirectionAll();
	double								kTotal = 0;
	CComplex							calcuResult;
	double								fNeighborIndex[4];
	bool								bRtn = false;
	
	if( 0 == fKValue[0] && 0 == fKValue[1] && 0 == fKValue[2] )
	{
		bRtn = true;
		return bRtn;
	}
		
	for (i = 0; i < lpMapInfo->fItemCount; ++i)
	{
		int						nMatrixIndex = 0;
		double					kkTotal = kTotal;
		CGeometricAtom*			pCurrentAtom = GetAtomByIndex(lpMapInfo->pfID[i]);

		for (j = 0; j < 4; ++j)
			fNeighborIndex[j] = lpMapInfo->pfNeighbor[j][i];
		//fNeighborIndex[0] = lpMapInfo->pfNeighbor_1[i]; fNeighborIndex[1] = lpMapInfo->pfNeighbor_2[i]; fNeighborIndex[2] = lpMapInfo->pfNeighbor_3[i]; fNeighborIndex[3] = lpMapInfo->pfNeighbor_4[i];
				
	/*	if (CGeometricAtom::C == lpMapInfo->pAtomType[i])
			nMatrixIndex = 4;*/

		for (j = 0; j < 4; j++)
		{
			double								kTotal = 0;

			if (ATOM_DEFAULT_INDEX != fNeighborIndex[j] && true == pCurrentAtom->IsPeriodicCoupling(j))
			{
				CGeometricCoordination		coupleCoordination = pCurrentAtom->GetNeighborCoordination(j);
				int							periodicDirection = pCurrentAtom->GetNeighborPeriodicDirection(j);

				if (coupleCoordination == pCurrentAtom->GetCoordination())
					continue;

				for (k = 0; k < 3; k++)
				{
					int			nPeriodic = periodicDirection & (int)pow((double)2, (int)k);

					if (0 != nPeriodic)
					{
						double		fPhase = GetKPhaseSign(pCurrentAtom->GetCoordination().GetCoordination((AXIS_DEFINE)k),
							coupleCoordination.GetCoordination((AXIS_DEFINE)k));
						kTotal += (fPhase * fKValue[k] * PI_VALUE);
					}
				}
				calcuResult.SetComplexNumber(cos(kTotal), sin(kTotal));

				pResult->AreaScalarMultiple(i * ORBITALS, ORBITALS, (unsigned int)fNeighborIndex[j] * ORBITALS, ORBITALS, calcuResult);
			}
		}
	}

	bRtn = true;
	return bRtn;
}

/**
	@param fAtomPos: Atom coordination
	@param fPeriodicAtomPos: Periodic atom coordination
	@return sign of Phase
*/
double CGeometricShape::GetKPhaseSign(double fAtomPos, double fPeriodicAtomPos)
{
	double			fRtn = 1.;
	
	if( fPeriodicAtomPos - fAtomPos > 0 ) 
		fRtn = -1.;

	return fRtn;
}

/**
	@param fID: Atom ID
	@return Atom instance pointer
*/
CGeometricAtom* CGeometricShape::GetAtomByIndex(double fID)
{
	CGeometricAtom						*pRtn = NULL;
	int									nSize, i;

	nSize = m_vectUnitCell.size();
	for( i = 0; i < nSize ; ++ i)
	{
		pRtn = m_vectUnitCell[i].GetSubElementByID(fID);
		if( NULL != pRtn && false == pRtn->IsPeriodicAtom())
			return pRtn;
	}

	return pRtn;
}

/**
	@param lpParam: Input parameters parsing from command file
*/
void CGeometricShape::CalculateDegree(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	/*TODO: changing input parameter sqrtf -> sqrt(from all source code)*/
	double			fR = sqrt(lpParam->fDirection[0] * lpParam->fDirection[0] + lpParam->fDirection[1] * lpParam->fDirection[1] + lpParam->fDirection[2] * lpParam->fDirection[2]);

	lpParam->fDegree[PHI_DEGREE] = PI_VALUE/2 - acos(lpParam->fDirection[2] / fR);
	lpParam->fDegree[THETA_DEGREE] = atan(lpParam->fDirection[1] / lpParam->fDirection[0]);
}

/**
	@param pMatrixNbr: Source matrix
	@param pMatrixResult: Rotated matrix
	@param paramter: Geometric parameters
*/
void CGeometricShape::RotateMatrix(CMatrixOperation::CDMatrix *pMatrixNbr, CMatrixOperation::CDMatrix *pMatrixResult, double fDegree[2])
{
	CMatrixOperation::CDMatrix		matrixRotate;

	matrixRotate.BuildMatrixFirst(3, 3);

	matrixRotate.SetElement(0, 0, cos(fDegree[THETA_DEGREE]) * cos(fDegree[PHI_DEGREE]), 0);
	matrixRotate.SetElement(0, 1, -sin(fDegree[THETA_DEGREE]), 0);
	matrixRotate.SetElement(0, 2, -cos(fDegree[THETA_DEGREE])*sin(fDegree[PHI_DEGREE]), 0);

	matrixRotate.SetElement(1, 0, sin(fDegree[THETA_DEGREE]) * cos(fDegree[PHI_DEGREE]), 0);
	matrixRotate.SetElement(1, 1, cos(fDegree[THETA_DEGREE]), 0);
	matrixRotate.SetElement(1, 2, -sin(fDegree[THETA_DEGREE])*sin(fDegree[PHI_DEGREE]), 0);

	matrixRotate.SetElement(2, 0, sin(fDegree[PHI_DEGREE]), 0);
	matrixRotate.SetElement(2, 1, 0, 0);
	matrixRotate.SetElement(2, 2, cos(fDegree[PHI_DEGREE]), 0);
	
	matrixRotate.TrnasPos();
	
	pMatrixNbr->TrnasPos();
	CMatrixOperation::MMMul(&matrixRotate, pMatrixNbr, pMatrixResult);
	pMatrixResult->TrnasPos();
}

void CGeometricShape::CheckingNeighborCandiate()
{
	int				i, nSize = m_vectUnitCell.size();

	for (i = 0; i < nSize; ++i)
	{
		m_vectUnitCell[i].CheckingNeighborCandiate(m_fAssignedCount, m_bFrontFace, m_bBackendFace);
	}
}

/**
	@param lpMapInfo: Atom map information
	@param bFileWrite: Option for save file or not
	@return Operation success return true, else return false
*/
bool CGeometricShape::ConstructMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	bool				bRtn = false;
	char				szMsg[1024], szAdditional[1024];
	unsigned int		i, j, k, nSize, nAtomSize, nNeighborSize, nMapIndex = 0;;
	FILE				*out = NULL;
	char				szFileName[1024];
	double				fNeighborAtomID = ATOM_DEFAULT_INDEX;
	bool				bPeriodic = false;
	char				szTemp[1024], szMaterial[1024], szTemp2[1024];
#ifndef DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;
#endif //DISABLE_MPI_ROUTINE

	BuildGeoFileName(szTemp, lpParam);
		
	InitMapInfo(lpMapInfo);
	if (true == lpParam->bSaveMapFile && CMPIManager::IsDeflationRoot())
	{
#ifdef _WIN32
		_mkdir("result");
		sprintf(szFileName, "result\\%s", szTemp);
#else
		mkdir("result", 0777);
		sprintf(szFileName, "result/%s", szTemp);
#endif
		

#ifdef DISABLE_MPI_ROUTINE
		out = fopen(szFileName, "wt");
#else //DISABLE_MPI_ROUTINE

		if( CMPIManager::IsRootRank() )
		{
			CUtility::ShowMsg("-Save atom map to file.\n");
			out = fopen(szFileName, "wt");
		}
		else
		{
			CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank()-1, &fTemp, 1, &req);
			out = fopen(szFileName, "at");
		}
#endif //DISABLE_MPI_ROUTINE
	}
	
	nSize = m_vectUnitCell.size();

	if (!SetMapInfoSize(lpMapInfo, CGeometricUnitCell::GetSubElementID()))
	{
		if (NULL != out)
			fclose(out);
		CGeometricShape::FreeMapInfo(lpMapInfo);
		return bRtn;
	}
		
#ifdef SHOW_ATOM_MAP_RESULT_ON_SCREEN
	CUtility::ShowMsg("\n");
	CUtility::ShowMsg("Atom list--------------------------------------\n");
#endif //SHOW_ATOM_MAP_RESULT_ON_SCREEN
	for (i = 0; i < nSize; ++i)
	{
		double		fIDForDebug;
		nAtomSize = m_vectUnitCell[i].GetSubElementSize();

		for (j = 0; j < nAtomSize; ++j)
		{
			CGeometricAtom					*pAtom = m_vectUnitCell[i].GetSubElementAt(j);
			if (ATOM_DEFAULT_INDEX == pAtom->GetID() || true == pAtom->IsPeriodicAtom())
				continue;

			CGeometricCoordination			coord = pAtom->GetCoordination();
			fIDForDebug = pAtom->GetID();

			sprintf(szAdditional, "");
			sprintf(szMaterial, "");
			nNeighborSize = pAtom->GetNeighborCount();
			for (k = 0; k < nNeighborSize; ++k)
			{
				fNeighborAtomID = pAtom->GetNeighborAtomID(k);

				if (ATOM_DEFAULT_INDEX == fNeighborAtomID)
					bPeriodic = false;
				else
					bPeriodic = pAtom->IsPeriodicCoupling(k);

#ifdef NOSHOW_MINORS_ONE
				if (ATOM_DEFAULT_INDEX == pAtom->GetNeighborAtom(k))
				{	
					sprintf(szTemp, "\t");
					sprintf(szTemp2, "\t", (int)pAtom->GetMaterialMaterialNumber(k));
				}
				else
#endif //NOSHOW_MINORS_ONE
				{
					sprintf(szTemp, "\t%7.0f", fNeighborAtomID);
					if (-1 == fNeighborAtomID)
						sprintf(szTemp2, "\t%7.0d", -1);
					else
						sprintf(szTemp2, "\t%7.0d", (int)pAtom->GetMaterialMaterialNumber(k));
				}
				strcat(szAdditional, szTemp);
				strcat(szMaterial, szTemp2);

				lpMapInfo->pfNeighbor[k][nMapIndex] = fNeighborAtomID;
				lpMapInfo->pbPeriodicCondition[k][nMapIndex] = bPeriodic;
				lpMapInfo->pNeighborMaterial[k][nMapIndex] = pAtom->GetMaterialMaterialNumber(k);
			}

			sprintf(szMsg, "%-7.0f\t%d\t%d\t%15.6f\t%15.6f\t%15.6f%s%s\n", pAtom->GetID(), (int)pAtom->GetType(), (int)pAtom->GetMaterialNumber(),
														coord.GetCoordination(_X),
														coord.GetCoordination(_Y),
														coord.GetCoordination(_Z),
														szAdditional, szMaterial);
			//printf("%s", szMsg);
						
			lpMapInfo->fItemCount++;
			lpMapInfo->pAtomType[nMapIndex] = pAtom->GetType();
			lpMapInfo->pMaterialNumber[nMapIndex] = pAtom->GetMaterialNumber();
			lpMapInfo->pDomainMaterialNumber[nMapIndex] = pAtom->GetDomainMaterialNumber();
			lpMapInfo->pfID[nMapIndex] = pAtom->GetID();
			lpMapInfo->pfX_Coordination[nMapIndex] = coord.GetCoordination(_X);
			lpMapInfo->pfY_Coordination[nMapIndex] = coord.GetCoordination(_Y);
			lpMapInfo->pfZ_Coordination[nMapIndex] = coord.GetCoordination(_Z);
			nMapIndex++;

			if (true == lpParam->bSaveMapFile && NULL != out)
				fputs(szMsg, out);
#ifdef SHOW_ATOM_MAP_RESULT_ON_SCREEN
			CUtility::ShowMsg(szMsg);
#endif //SHOW_ATOM_MAP_RESULT_ON_SCREEN

		}
	}
	
	if (true == lpParam->bSaveMapFile && NULL != out)
	{
		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if( CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank()+1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}
		
	bRtn = true;
	return bRtn;
}

/**
	@param shape: Geometric Shape
	@param lpParam: Input parameters parsing from command file
*/
void CGeometricShape::SetShapeInformation(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{

	SetDirection(1, 0, 0);
	SetLength(lpParam->fShapeLength[0][_X], lpParam->fShapeLength[0][_Y], lpParam->fShapeLength[0][_Z]);
	SetOriginCoordination(lpParam->fOrigin[0][_X], lpParam->fOrigin[0][_Y], lpParam->fOrigin[0][_Z]);
	SetMaterialType(lpParam->szDomainMat[0]);
	SetShapeForm(lpParam->szShape[0]);
	SetConsideringBoundaryCondition(lpParam->bConsiderBoundaryCondition[_X], _X);
	SetConsideringBoundaryCondition(lpParam->bConsiderBoundaryCondition[_Y], _Y);
	SetConsideringBoundaryCondition(lpParam->bConsiderBoundaryCondition[_Z], _Z);
#ifdef DISABLE_MPI_ROUTINE
	SetFrontFace(true);
	SetBackendFace(true);
#else //DISABLE_MPI_ROUTINE
	if (CMPIManager::IsRootRank())
		SetFrontFace(true);
	if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
		SetBackendFace(true);
#endif //DISABLE_MPI_ROUTINE
}

/**
	@param lpParam: Input parameters parsing from command file
	@return Success or fail
*/
bool CGeometricShape::SetAtomAndNeighborInformation(CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	unsigned int					i;
	CGeometricCoordination			coordination;

	CGeometricAtomFactory::InitAtomList();
	CGeometricAtomFactory::InitNeighborList();

	
	if (!strcmp(lpParam->szStructureType, CUBIC))
	{
		m_pUnitCellInfo = &m_UnitCellInfo_cubic;
		CGeometricAtom::SetNeighborNumber(6);
		lpParam->bNeedRotate = false;
		switch( lpParam->nDirectionSingle )
		{
		case 100:
			lpParam->fUnitcellLength[0] /= 4;
			lpParam->fUnitcellLength[1] /= 4;
			lpParam->fUnitcellLength[2] /= 4;
			break;
		case 110:
			break;
		case 111:
			break;
		}
	}
	else if (!strcmp(lpParam->szStructureType, ZB))
	{
		lpParam->bNeedRotate = true;
		m_pUnitCellInfo = &m_UnitCellInfo_zincblende;
		m_UnitCellInfo_zincblende.SetDireciton(lpParam->nDirectionSingle);
		CGeometricAtom::SetNeighborNumber(4);

		if (100 == lpParam->nDirectionSingle)
			lpParam->bNeedRotate = false;
	}

	if (NULL != m_pUnitCellInfo)
	{
		m_pUnitCellInfo->InitCoordination();
		m_pUnitCellInfo->SetUnitCellSize(lpParam->fUnitcellLength);
		m_pUnitCellInfo->SetAtomCoordination();
		m_pUnitCellInfo->SetNeighborCoordination();
		
		if (lpParam->bNeedRotate)
		{
			CalculateDegree(lpParam);
			BuildRotationMatrix(lpParam->fDegree);
			m_pUnitCellInfo->RotateNeighbor(&CGeometricShape::m_rotationMatrix);
		}
	}
	else
		return false;

	for (i = 0; i < m_pUnitCellInfo->GetAnionCount(); ++i)
	{
		coordination = m_pUnitCellInfo->GetAtomCoordination(CGeometricAtom::A, i);
		CGeometricAtomFactory::SetAtomCoordination(CGeometricAtom::A,
			coordination.GetCoordination(_X),
			coordination.GetCoordination(_Y),
			coordination.GetCoordination(_Z));
	}

	for (i = 0; i < m_pUnitCellInfo->GetCationCount(); ++i)
	{
		coordination = m_pUnitCellInfo->GetAtomCoordination(CGeometricAtom::C, i);
		CGeometricAtomFactory::SetAtomCoordination(CGeometricAtom::C,
			coordination.GetCoordination(_X),
			coordination.GetCoordination(_Y),
			coordination.GetCoordination(_Z));
	}

	for (i = 0; i < (unsigned int)m_pUnitCellInfo->GetA2CNeighborCount(); ++i)
	{
		coordination = m_pUnitCellInfo->GetNeighborCoordination(CGeometricAtom::A2C, i);
		CGeometricAtomFactory::SetNeighborCoordination(CGeometricAtom::A2C,
			coordination.GetCoordination(_X),
			coordination.GetCoordination(_Y),
			coordination.GetCoordination(_Z));

	}
	
	for (i = 0; i < (unsigned int)m_pUnitCellInfo->GetC2ANeighborCount(); i++)
	{
		coordination = m_pUnitCellInfo->GetNeighborCoordination(CGeometricAtom::C2A, i);
		CGeometricAtomFactory::SetNeighborCoordination(CGeometricAtom::C2A,
			coordination.GetCoordination(_X),
			coordination.GetCoordination(_Y),
			coordination.GetCoordination(_Z));
	}

	CGeometricUnitCell::SetLength(lpParam->fUnitcellLength, m_pUnitCellInfo->GetUnitcCellSize());
	
	return true;
}

/**
	@param lpMapInfo: Atom map information
	@param fSize: Size of map
*/
bool CGeometricShape::SetMapInfoSize(LPNEIGHBOR_MAP_INFO lpMapInfo, double fSize)
{
	bool				bRtn = false;
	unsigned int		i;

	ALLOC_WITH_NULL_INIT(lpMapInfo->pfID, double, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pAtomType, CGeometricAtom::ATOM_TYPE, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pMaterialNumber, MATERIAL_INDEX, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pDomainMaterialNumber, MATERIAL_INDEX, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pfX_Coordination, double, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pfY_Coordination, double, (size_t)fSize);
	ALLOC_WITH_NULL_INIT(lpMapInfo->pfZ_Coordination, double, (size_t)fSize);
	
	for (i = 0; i < MAX_NEIGHBOR; ++i)
	{
		ALLOC_WITH_NULL_INIT(lpMapInfo->pfNeighbor[i], double, (size_t)fSize);
		ALLOC_WITH_NULL_INIT(lpMapInfo->pbPeriodicCondition[i], bool, (size_t)fSize);
		ALLOC_WITH_NULL_INIT(lpMapInfo->pNeighborMaterial[i], MATERIAL_INDEX, (size_t)fSize);
	}

	/// <Added by jhkang>
	ALLOC_WITH_NULL_INIT(lpMapInfo->pfAtomOnGrid, double, (size_t)fSize);
	/// <Added by jhkang end>


	bRtn = true;
	return bRtn;
}

/**
	@param lpMapInfo: Atom map information
*/
void CGeometricShape::FreeMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo)
{
	unsigned int		i;

	FREE_MEM(lpMapInfo->pfID);
	FREE_MEM(lpMapInfo->pAtomType);
	FREE_MEM(lpMapInfo->pMaterialNumber);
	FREE_MEM(lpMapInfo->pDomainMaterialNumber);
	FREE_MEM(lpMapInfo->pfX_Coordination);
	FREE_MEM(lpMapInfo->pfY_Coordination);
	FREE_MEM(lpMapInfo->pfZ_Coordination);
	
	for (i = 0; i < MAX_NEIGHBOR; ++i)
	{
		FREE_MEM(lpMapInfo->pfNeighbor[i]);
		FREE_MEM(lpMapInfo->pbPeriodicCondition[i]);
		FREE_MEM(lpMapInfo->pNeighborMaterial[i]);
	}

	/// <Added by jhkang>
	FREE_MEM(lpMapInfo->pfAtomOnGrid);
	/// <Added by jhkang end>
}

/**
	@param lpMapInfo: Atom map information
*/
void CGeometricShape::InitMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo)
{
	unsigned int		i;

	lpMapInfo->pfID = NULL;
	lpMapInfo->pAtomType = NULL;
	lpMapInfo->pfX_Coordination = NULL;
	lpMapInfo->pfY_Coordination = NULL;
	lpMapInfo->pfZ_Coordination = NULL;
	lpMapInfo->fItemCount = 0;
	
	for (i = 0; i < MAX_NEIGHBOR; ++i)
	{
		lpMapInfo->pfNeighbor[i] = NULL;
		lpMapInfo->pbPeriodicCondition[i] = NULL;
		lpMapInfo->pNeighborMaterial[i] = NULL;
	}

	/// <Added by jhkang>
	lpMapInfo->pfAtomOnGrid = NULL;
	/// <Added by jhkang end>
}

/**
	@param fShift: Increasing count of ID
*/
void CGeometricShape::ShiftAtomID(double fShift)
{
	int				i, nSize = m_vectUnitCell.size();

	for (i = 0; i < nSize; ++i)
		m_vectUnitCell[i].ShiftAtomID(fShift);
}

void CGeometricShape::ExchangeAtomInfoBetweenNode()
{
	double				fShift = CMPIManager::GetCurrentRank() * floor(m_fAssignedCount[0]) * floor(m_fAssignedCount[1]) * floor(m_fAssignedCount[2]);
	int					i, nSize = m_vectUnitCell.size();
	double				fSendingCount = floor(m_fAssignedCount[_Y]) * floor(m_fAssignedCount[_Z]);
	double				*pSendBuffer = NULL;
	int					nAtomCountInCell = CGeometricAtomFactory::GetAtomCountInUnitcell();
	double				*pReceiveBuffer = (double*)malloc(sizeof(double)*(fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell));
	MPI_Request			req[2];
	double				fAtomID = 0;

	if (1 == CMPIManager::GetTotalNodeCount())
	{
		m_fTotalAtomCountinMPI = CGeometricUnitCell::GetSubElementID();
		FREE_MEM(pReceiveBuffer);
		return;
	}

	
	///< Exchange Global ID
	if (CMPIManager::IsRootRank())
	{
		fAtomID = CGeometricUnitCell::GetSubElementID();
		CMPIManager::SendDoubleBufferSync(1, &fAtomID, 1, &req[0]);
	}
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fAtomID, 1, &req[1]);
		m_fAtomIDStartIndex = fAtomID;
		for (i = 0; i < nSize; ++i)
			m_vectUnitCell[i].ShiftAtomID(fAtomID);

		if (CMPIManager::GetCurrentRank() > 0 && CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
		{
			fAtomID += CGeometricUnitCell::GetSubElementID();
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fAtomID, 1, &req[0]);
		}
		else if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
		{
			fAtomID += CGeometricUnitCell::GetSubElementID();
			m_fTotalAtomCountinMPI = fAtomID;
		}
	}

	///< Exchange Max fAtomID
	CMPIManager::BroadcastDouble(&m_fTotalAtomCountinMPI, 1, CMPIManager::GetTotalNodeCount() - 1);

	
	///< Exchange bondary atom layer to back side
	if (CMPIManager::IsRootRank())
	{
		pSendBuffer = Serialize(floor(m_fAssignedCount[_X])-1);
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
	}
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, pReceiveBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[0]);
		Deserialize(&m_vectPrevUnitCell, pReceiveBuffer, true);

		if (CMPIManager::GetCurrentRank() != CMPIManager::GetTotalNodeCount() - 1)
		{
			pSendBuffer = Serialize(floor(m_fAssignedCount[_X])-1);
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
		}
		else
		{	
			if( m_bConsiderBoundaryCondition[_X])
			{
				pSendBuffer = Serialize(floor(m_fAssignedCount[_X])-2);
				CMPIManager::SendDoubleBufferSync(0, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
			}
		}
	}

	if (m_bConsiderBoundaryCondition[_X] && CMPIManager::IsRootRank())
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetTotalNodeCount() - 1, pReceiveBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[0]);
		Deserialize(&m_vectPrevUnitCell, pReceiveBuffer, true);
	}
	FREE_MEM(pSendBuffer);

	///< Exchange bondary atom layer to front side
	if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
	{
		pSendBuffer = Serialize(0);
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
	}
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, pReceiveBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[0]);
		Deserialize(&m_vectNextUnitCell, pReceiveBuffer, false);

		if (!CMPIManager::IsRootRank())
		{
			pSendBuffer = Serialize(0);
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
		}
		else
		{
			if( m_bConsiderBoundaryCondition[_X])
			{
				pSendBuffer = Serialize(1);
				CMPIManager::SendDoubleBufferSync(CMPIManager::GetTotalNodeCount() - 1, pSendBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[1]);
			}
		}
	}

	if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1 && m_bConsiderBoundaryCondition[_X])
	{
		CMPIManager::ReceiveDoubleBufferSync(0, pReceiveBuffer, (int)fSendingCount*UNITCELL_WRITING_BLOCK_SIZE*nAtomCountInCell, &req[0]);
		Deserialize(&m_vectNextUnitCell, pReceiveBuffer, false);
	}

	FREE_MEM(pSendBuffer);
	FREE_MEM(pReceiveBuffer);
}

/**
	@param fXLayer: Target x layer index
*/
double* CGeometricShape::Serialize(double fXLayer)
{
	double				*pBuffer = NULL;
	double				fSendingCount = floor(m_fAssignedCount[_Y]) * floor(m_fAssignedCount[_Z]);
	int					i, nSize = m_vectUnitCell.size();
	int					fPos = 0;
	int					nAtomCountInCell = CGeometricAtomFactory::GetAtomCountInUnitcell();

	pBuffer = (double*)malloc(sizeof(double)*(fSendingCount*nAtomCountInCell*UNITCELL_WRITING_BLOCK_SIZE));

	for (i = (int)(fXLayer * floor(fSendingCount)); i < fXLayer * fSendingCount + floor(fSendingCount); ++i)
	{
		
		m_vectUnitCell[i].Serialize(pBuffer + fPos);
		fPos += nAtomCountInCell*UNITCELL_WRITING_BLOCK_SIZE;
	}

	return pBuffer;
}

/**
	@param [out] pVectUnitCell: Buffer for saving deserializing result
	@param pBuffer: Source data buffer
	@param bFrontSide: Option is fornt side or not
*/
void CGeometricShape::Deserialize(std::vector<CGeometricUnitCell> *pVectUnitCell, double *pBuffer, bool bFrontSide)
{
	double				fReceivingCount = floor(m_fAssignedCount[_Y]) * floor(m_fAssignedCount[_Z]);
	int					i, nSize = m_vectUnitCell.size();
	int					fPos = 0;
	int					nAtomCountInCell = CGeometricAtomFactory::GetAtomCountInUnitcell();
	double				fID;

	if( bFrontSide )
		fID = -fReceivingCount;
	else
		fID = m_vectUnitCell[m_vectUnitCell.size()-1].GetID() + 1;

	for (i = 0 ; i < floor(fReceivingCount); ++i)
	{
		CGeometricUnitCell			unitcell;

		unitcell.SetID(fID++);
		unitcell.Deserialize(pBuffer + fPos);
		pVectUnitCell->push_back(unitcell);
		fPos += nAtomCountInCell*UNITCELL_WRITING_BLOCK_SIZE;
	}
}

/**
	@param fDegree: Given degree of theta and phi
*/
void CGeometricShape::BuildRotationMatrix(double fDegree[2])
{
	m_rotationMatrix.BuildMatrixFirst(3, 3);

	m_rotationMatrix.SetElement(0, 0, cos(fDegree[THETA_DEGREE]) * cos(fDegree[PHI_DEGREE]), 0);
	m_rotationMatrix.SetElement(0, 1, -sin(fDegree[THETA_DEGREE]), 0);
	m_rotationMatrix.SetElement(0, 2, -cos(fDegree[THETA_DEGREE])*sin(fDegree[PHI_DEGREE]), 0);

	m_rotationMatrix.SetElement(1, 0, sin(fDegree[THETA_DEGREE]) * cos(fDegree[PHI_DEGREE]), 0);
	m_rotationMatrix.SetElement(1, 1, cos(fDegree[THETA_DEGREE]), 0);
	m_rotationMatrix.SetElement(1, 2, -sin(fDegree[THETA_DEGREE])*sin(fDegree[PHI_DEGREE]), 0);

	m_rotationMatrix.SetElement(2, 0, sin(fDegree[PHI_DEGREE]), 0);
	m_rotationMatrix.SetElement(2, 1, 0, 0);
	m_rotationMatrix.SetElement(2, 2, cos(fDegree[PHI_DEGREE]), 0);

	m_rotationMatrix.TrnasPos();
}

/**
	@param [out] pszFileName: Geometric information file name
	@param lpParam: Input parameter parsing from command file
*/
void CGeometricShape::BuildGeoFileName(char *pszFileName, CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	char				szTemp[1024];
	unsigned int		i;


	sprintf(pszFileName, "Geo_%d_%d%d%d_%s_", lpParam->nDirectionSingle, lpParam->bConsiderBoundaryCondition[0] ? 1 : 0, lpParam->bConsiderBoundaryCondition[1] ? 1 : 0, lpParam->bConsiderBoundaryCondition[2] ? 1 : 0, lpParam->szStructureType);

	if (!strcmp(lpParam->szShape[0], "Box"))
		strcpy(szTemp, "B");
	else if (!strcmp(lpParam->szShape[0], "Cylinder"))
		strcpy(szTemp, "C");

	strcat(pszFileName, szTemp);

	for (i = 0; i < (unsigned int)lpParam->nSubDomainNumber; ++i)
	{
		if (!strcmp(lpParam->szShape[i + 1], "Box"))
			strcpy(szTemp, "B");
		else if (!strcmp(lpParam->szShape[i + 1], "Cylinder"))
			strcpy(szTemp, "C");

		strcat(pszFileName, szTemp);
	}
}

unsigned int CGeometricShape::ConstructBasicGeometric(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, bool bMPI)
{
	unsigned int				nRtnCode = CALCULATION_SUCCESS;
	char						szMsg[1024];

	SetShapeInformation(lpParam); ///< Setting shape parameters
	if (!CGeometricShape::SetAtomAndNeighborInformation(lpParam)) ///< Setting unitcell parameters
	{
		SHOW_SIMPLE_MSG("Terminated program. Direction information doesn't existed.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}
	if(!FillUnitcell(lpParam)) ///< Arranging unitcell
	{
		SHOW_SIMPLE_MSG("Terminated program. Node counts should be smaller than assigend unitcell count with X axis.\n");
		nRtnCode = CAN_NOT_ALLOC_RANK;
		FREE_MEM(lpParam);
		return nRtnCode;
	}

	PeriodicUnitCellNumbering(); ///< Numbering unitcell in periodic bonding layer
	if (bMPI)
	{
		ExchangeAtomInfoBetweenNode(); ///< Exchanging front and back side layer information between node
		PeriodicUnitCellNumbering(true); ///< Numbering unitcell in periodic bonding layer for exchanging layer
	}
	BuildNeighborInformation(); ///< Find Neighbor of each atom
	ConstructMapInfo(lpMapInfo, lpParam); ///< Make mapinfo runtime strcuture and writting into file
	
	return nRtnCode;
}

/// <Added by jhkang, Poisson equation hamiltonian construct>
void CGeometricShape::SetupPEBoundaryCondition(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LP_CONTACT_GROUP_INFO *lpContactGroup)
{
	unsigned int                            i;
	bool                                    bErrorCheck = 0;

	m_bNeumannBoundaryCondition[_X] = lpParam->bConsiderNeumannBoundaryCondition[_X];
	m_bNeumannBoundaryCondition[_Y] = lpParam->bConsiderNeumannBoundaryCondition[_Y];
	m_bNeumannBoundaryCondition[_Z] = lpParam->bConsiderNeumannBoundaryCondition[_Z];

	if (m_bNeumannBoundaryCondition[_X] == 1 && m_bNeumannBoundaryCondition[_Y] == 1 && m_bNeumannBoundaryCondition[_Z] == 1)
	{
		if (CMPIManager::IsRootRank())
		{
			printf("[PE] Error: Applying neumann BC to all directions makes A matrix singular! Program terminated!\n");
			exit(1);
		}
	}

	if (m_bConsiderBoundaryCondition[_X] == 1 && m_bConsiderBoundaryCondition[_Y] == 1 && m_bConsiderBoundaryCondition[_Z] == 1)
	{
		if (CMPIManager::IsRootRank())
		{
			printf("[PE] Error: Applying periodic BC to all directions makes A matrix singular! Program terminated!\n");
			exit(1);
		}
	}

	if ((m_bNeumannBoundaryCondition[_X] == 1 && m_bConsiderBoundaryCondition[_X] == 1) ||
		(m_bNeumannBoundaryCondition[_Y] == 1 && m_bConsiderBoundaryCondition[_Y] == 1) ||
		(m_bNeumannBoundaryCondition[_Z] == 1 && m_bConsiderBoundaryCondition[_Z] == 1))
	{
		if (CMPIManager::IsRootRank())
		{
			printf("[PE] Error: Applying neumann BC with periodic BC to same direction is not allowed! Program terminated!\n");
			exit(1);
		}
	}

	if (lpContactGroup == NULL && CMPIManager::IsRootRank())
	{
		printf("[PE] No contact boundary condition \n");
	}
	else
	{
		for (i = 0; i < lpParam->nContactNumber; i++)
		{
			if ((lpContactGroup[i]->nContactDirection == 0 || lpContactGroup[i]->nContactDirection == 1) && m_bConsiderBoundaryCondition[0])
			{
				printf("[PE] Error: Applying periodic BC with contact group[%3d] boundary in same x-direction is not allowed. Program terminated!\n", i + 1);
				bErrorCheck = 1;
			}
			if (m_ShapeForm == BOX_SHAPE)
			{
				if ((lpContactGroup[i]->nContactDirection == 2 || lpContactGroup[i]->nContactDirection == 3) && m_bConsiderBoundaryCondition[1])
				{
					printf("[PE] Error: Applying periodic BC with contact group[%3d] boundary in same y-direction is not allowed. Program terminated!\n", i + 1);
					bErrorCheck = 1;
				}
				if ((lpContactGroup[i]->nContactDirection == 4 || lpContactGroup[i]->nContactDirection == 5) && m_bConsiderBoundaryCondition[2])
				{
					printf("[PE] Error: Applying periodic BC with contact group[%3d] boundary in same z-direction is not allowed. Program terminated!\n", i + 1);
					bErrorCheck = 1;
				}
			}
			if (m_ShapeForm == CYLINDER_SHAPE)
			{
				if (lpContactGroup[i]->nContactDirection == 6 && (m_bConsiderBoundaryCondition[1] == 1 || m_bConsiderBoundaryCondition[2] == 1))
				{
					printf("[PE] Error: Applying periodic BC in cylinder shape with contact group[%3d] boundary is not allowed. Program terminated!\n", i + 1);
					bErrorCheck = 1;
				}
			}
		}
		if (bErrorCheck) exit(1);
	}
}

bool CGeometricShape::BuildPEHamiltonian(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, CMatrixOperation::CCSR *pCSRResult)
{
	bool                                        bRtn = false;
	double                                      fNeighborEps;
	double                                      fGridSpacingSq[6];
	double                                      fOffDiagonalValue, fDiagonalValue;
	double                                      fEpsilon[NMAXDOMAIN];
	MATERIAL_INDEX								nMaterialType;
	int                                         nCountNeumann = 0, nCountContact = 0, nCountZeroContact = 0, nCountNeumannSum = 0, nCountContactSum = 0, nCountZeroContactSum = 0;

	unsigned int                                i, j, nRowSize;
	CMatrixOperation::CDMatrix					matrixOnSite;
	CMatrixOperation::CDMatrix					matrixNbr[6];       //0: Xp, 1: Xm, 2: Yp, 3: Ym, 4: Zp, 5: Zm
	CMaterialParam								materialParam;
	CMatrixOperation::FILL_MATRIX_DATA			elementData[7];

	//  Diagonal element setting arbitrarily
	matrixOnSite.BuildMatrixFirst(1, 1);

	//  Offdiagonal element setting arbitrarily
	for (i = 0; i < 6; i++)
	{
		matrixNbr[i].BuildMatrixFirst(1, 1);
	}

	//  Grid spacing and material property
	fGridSpacingSq[0] = 1.0 / (lpParam->fUnitcellLength[0] * lpParam->fUnitcellLength[0]) / NM / NM;
	fGridSpacingSq[1] = fGridSpacingSq[0];
	fGridSpacingSq[2] = 1.0 / (lpParam->fUnitcellLength[1] * lpParam->fUnitcellLength[1]) / NM / NM;
	fGridSpacingSq[3] = fGridSpacingSq[2];
	fGridSpacingSq[4] = 1.0 / (lpParam->fUnitcellLength[2] * lpParam->fUnitcellLength[2]) / NM / NM;
	fGridSpacingSq[5] = fGridSpacingSq[4];

	for (i = 0; i < NMAXDOMAIN; i++)
	{
		nMaterialType = CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[i], CGeometricAtom::ATOM_TYPE::A);
		fEpsilon[nMaterialType] = materialParam.BuildMaterialParam(lpParam->szDomainMat[i], bRtn).feips * EPSILON0;
		if (CMPIManager::IsRootRank() && nMaterialType > 0)
		{
			printf("material[%d] : nMaterialType =%d, episilon = %e, material name = %s\n", i, nMaterialType, fEpsilon[nMaterialType], lpParam->szDomainMat[i]);
		}
	}

	nRowSize = pCSRResult->GetRowCount();

	for (i = 0; i < nRowSize; i++)
	{
		fDiagonalValue = 0.0;

		for (j = 0; j < 6; j++)
		{

			if (ATOM_DEFAULT_INDEX == lpMapInfo->pfNeighbor[j][i])
			{
				fNeighborEps = -fEpsilon[(int)lpMapInfo->pMaterialNumber[i]];
				fOffDiagonalValue = fNeighborEps * fGridSpacingSq[j];
				fDiagonalValue += -fOffDiagonalValue;

				if (lpParam->bConsiderNeumannBoundaryCondition[_X] && (j / 2 == 0))
				{
					fDiagonalValue += fOffDiagonalValue;
					nCountNeumann++;
				}
				if (lpParam->bConsiderNeumannBoundaryCondition[_Y] && (j / 2 == 1))
				{
					fDiagonalValue += fOffDiagonalValue;
					nCountNeumann++;
				}
				if (lpParam->bConsiderNeumannBoundaryCondition[_Z] && (j / 2 == 2))
				{
					fDiagonalValue += fOffDiagonalValue;
					nCountNeumann++;
				}
				nCountZeroContact++;

				elementData[j + 1].nColumnIndex = ATOM_DEFAULT_INDEX;
				elementData[j + 1].pMatrix = NULL;
			}
			else if (ATOM_CONTACT_INDEX == lpMapInfo->pfNeighbor[j][i])
			{
				fNeighborEps = -fEpsilon[(int)lpMapInfo->pMaterialNumber[i]];
				fOffDiagonalValue = fNeighborEps * fGridSpacingSq[j];
				fDiagonalValue += -fOffDiagonalValue;

				elementData[j + 1].nColumnIndex = ATOM_DEFAULT_INDEX;
				elementData[j + 1].pMatrix = NULL;
				nCountContact++;
			}
			else
			{
				fNeighborEps = -fEpsilon[(int)lpMapInfo->pNeighborMaterial[j][i]];
				fOffDiagonalValue = fNeighborEps * fGridSpacingSq[j];
				fDiagonalValue += -fOffDiagonalValue;

				matrixNbr[j].SetElement(0, 0, fOffDiagonalValue, 0.0);
				elementData[j + 1].nColumnIndex = (int)lpMapInfo->pfNeighbor[j][i];
				elementData[j + 1].pMatrix = &matrixNbr[j];
			}
		}

		matrixOnSite.SetElement(0, 0, fDiagonalValue, 0.0);

		elementData[0].nColumnIndex = i + (unsigned int)m_fAtomIDStartIndex;
		elementData[0].pMatrix = &matrixOnSite;

		pCSRResult->PushMatrixConcurrentPE(i, &elementData[0], false);

	}
	nCountZeroContact -= nCountNeumann;
	printf("[PE:Rank=%3d] Neumann atom = %d, Default Contact atom = %d, Contact group atom = %d \n", CMPIManager::GetCurrentRank(), nCountNeumann, nCountZeroContact, nCountContact);

	MPI_Reduce(&nCountNeumann, &nCountNeumannSum, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
	MPI_Reduce(&nCountZeroContact, &nCountZeroContactSum, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
	MPI_Reduce(&nCountContact, &nCountContactSum, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);

	if (CMPIManager::IsRootRank())
		printf("[PE] Total Neumann atom = %d, Total contact atom = %d \n", nCountNeumannSum, nCountContactSum + nCountZeroContactSum);

	bRtn = true;
	return bRtn;
}

int CGeometricShape::IsCoordinateMatched(double fa, double fb)
{
	double criteria = 0.001, criteria2 = criteria * criteria;

	if ((fa - fb)*(fa - fb) < criteria2)
		return (1);
	else return(0);
}

void CGeometricShape::MapElecAtomOnPoissonGrid(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo)
{
	unsigned int        i;
	int                 nCount = 0, nElecAtomID = 0, nParamSize = 4, nPoissonGridID = -1, nMatchedGrid = 0, nMatchedGridSum = 0;
	bool                bMappingError = 0;
	double              fParam[4], fPoissonGridID;
	double              *fUnitcellLength;
	char                szAtomFileName[1024];
	char				szOutFileName[1024], szMsg[1024], szTemp[1024];
	FILE                *atomIn = NULL, *out = NULL;
	char                *token = NULL;
	char                strSperate[] = " ";
	double              tol = 1.0e-6;

	for (i = 0; i < lpMapInfo->fItemCount; i++)
		lpMapInfo->pfAtomOnGrid[i] = ATOM_DEFAULT_INDEX;

	sprintf(szAtomFileName, "./testset/reference1_zb_rhs_unscaled_at_iter1.dat");

#ifdef DISABLE_MPI_ROUTINE
	out = fopen(szOutFileName, "wt");
#else //DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1.0;
	MPI_Status status;

	if (CMPIManager::IsRootRank())
	{
		atomIn = fopen(szAtomFileName, "rt");
	}
	else
	{
		CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
		atomIn = fopen(szAtomFileName, "rt");
	}
#endif //DISABLE_MPI_ROUTINE

	fUnitcellLength = m_pUnitCellInfo->GetUnitcCellSize();

	while (fgets(szTemp, 1024, atomIn))
	{
		token = strtok(szTemp, strSperate);

		while (token)
		{
			fParam[nCount++] = atof(token);
			if (nParamSize == nCount)
				break;
			token = strtok(NULL, strSperate);
		}

		if ((fParam[0] > m_originCoordination.GetCoordination(_X) + tol) && (fParam[0] <= m_fLength[0] + m_originCoordination.GetCoordination(_X) + tol))
		{
			for (i = 0; i < lpMapInfo->fItemCount; i++)
			{
				if (IsCoordinateMatched(fParam[0], lpMapInfo->pfX_Coordination[i]))
				if (IsCoordinateMatched(fParam[1], lpMapInfo->pfY_Coordination[i]))
				if (IsCoordinateMatched(fParam[2], lpMapInfo->pfZ_Coordination[i]))
				{
					nPoissonGridID = i;
					nMatchedGrid++;
				}
			}

			if (nPoissonGridID >= 0 && nPoissonGridID < lpMapInfo->fItemCount)
				lpMapInfo->pfAtomOnGrid[nPoissonGridID] = nElecAtomID;
			else
			{
				printf("Rank = %d, [PE] Error: Elec grid cannot be mapped to Poisson grid, Elec grid = %d, Poisson grid = %d, ( %15.12f %15.12f %15.12f )\n", CMPIManager::GetCurrentRank(), nElecAtomID, nPoissonGridID, fParam[0], fParam[1], fParam[2]);
				bMappingError = 1;
			}

			nPoissonGridID = ATOM_DEFAULT_INDEX;
		}
		nElecAtomID++;
		nCount = 0;
	}

	fclose(atomIn);
#ifndef DISABLE_MPI_ROUTINE
	if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
		CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);

#endif //DISABLE_MPI_ROUTINE

	if (bMappingError)
		exit(1);
	else
	{
		printf("[PE:Rank=%3d] Number of elec atoms matched to Poisson grid  = %5d \n", CMPIManager::GetCurrentRank(), nMatchedGrid);

		MPI_Reduce(&nMatchedGrid, &nMatchedGridSum, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
		if (CMPIManager::IsRootRank())
			printf("[PE] Total number of elec atoms matched to Poisson grid  = %5d \n", nMatchedGridSum);
	}

	//  Dump zb to cb mapping result
	if (true == lpParam->bSaveWaveVector)
	{
		strcpy(szTemp, "PEGrid_ElecGrid_Map.dat");
#ifdef _WIN32
		sprintf(szOutFileName, "result\\%s", szTemp);
#else
		sprintf(szOutFileName, "result/%s", szTemp);
#endif

#ifdef DISABLE_MPI_ROUTINE
		out = fopen(szOutFileName, "wt");
#else //DISABLE_MPI_ROUTINE

		if (CMPIManager::IsRootRank())
		{
			CUtility::ShowMsg("[PE] Save wave vector info. to file.\n");
			out = fopen(szOutFileName, "wt");
		}
		else
		{
			CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
			out = fopen(szOutFileName, "at");
		}
#endif //DISABLE_MPI_ROUTINE
	}

	if (true == lpParam->bSaveContactBiasVector && NULL != out)
	{
		for (unsigned int i = 0; i < lpMapInfo->fItemCount; i++)
		{
			sprintf(szMsg, "Grid ID = %10.0f, Elec. atom ID on Grid = %10.0f\n", lpMapInfo->pfID[i], lpMapInfo->pfAtomOnGrid[i]);
			fputs(szMsg, out);
		}

		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}

}

void CGeometricShape::BuildPEWaveVector(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, CMatrixOperation::CVector *pVecResult)
{
	unsigned int                                i, nCount = 0, nParamSize = 4;
	FILE				                        *waveIn = NULL, *out = NULL;
	char				                        szWaveFileName[1024];
	char				                        szOutFileName[1024], szMsg[1024], szTemp[1024];
	char                                        strSperate[] = " ";
	char		                                *token = NULL;
	double                                      fParam[4], ax, ay, az;

	pVecResult->SetSize((unsigned int)lpMapInfo->fItemCount);

	sprintf(szWaveFileName, "./testset/reference1_zb_rhs_unscaled_at_iter1.dat");
	waveIn = fopen(szWaveFileName, "rt");

	ax = lpParam->fUnitcellLength[_X] * NM;
	ay = lpParam->fUnitcellLength[_Y] * NM;
	az = lpParam->fUnitcellLength[_Z] * NM;

	while (fgets(szTemp, 1024, waveIn))
	{
		token = strtok(szTemp, strSperate);
		while (token)
		{
			fParam[nCount++] = atof(token);
			if (nParamSize == nCount)
				break;
			token = strtok(NULL, strSperate);
		}
		m_waveFunctionValue.push_back(fParam[3] / ax / ay / az * Qo);
		nCount = 0;
	}
	fclose(waveIn);

	for (i = 0; i < lpMapInfo->fItemCount; i++)
	{
		if ((int)lpMapInfo->pfAtomOnGrid[i] == ATOM_DEFAULT_INDEX)
			pVecResult->SetAt(i, 0.0, 0.0);
		else
			pVecResult->SetAt(i, m_waveFunctionValue[(int)lpMapInfo->pfAtomOnGrid[i]], 0.0);
	}

	// Dump wave vector construction result
#ifndef DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;
#endif //DISABLE_MPI_ROUTINE

	if (true == lpParam->bSaveWaveVector)
	{
		strcpy(szTemp, "WaveVector.dat");
#ifdef _WIN32
		sprintf(szOutFileName, "result\\%s", szTemp);
#else
		sprintf(szOutFileName, "result/%s", szTemp);
#endif

#ifdef DISABLE_MPI_ROUTINE
		out = fopen(szOutFileName, "wt");
#else //DISABLE_MPI_ROUTINE

		if (CMPIManager::IsRootRank())
		{
			CUtility::ShowMsg("[PE] Save wave vector info. to file.\n");
			out = fopen(szOutFileName, "wt");
		}
		else
		{
			CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
			out = fopen(szOutFileName, "at");
		}
#endif //DISABLE_MPI_ROUTINE
	}

	if (true == lpParam->bSaveWaveVector && NULL != out)
	{
		for (i = 0; i < lpMapInfo->fItemCount; i++)
		{
			sprintf(szMsg, "%6d %11.8f %11.8f%11.8f %18.12f\n", (int)lpMapInfo->pfID[i], lpMapInfo->pfX_Coordination[i], lpMapInfo->pfY_Coordination[i], lpMapInfo->pfZ_Coordination[i],
				pVecResult->GetAt(i).GetRealNumber());
			fputs(szMsg, out);
		}

		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}
}

void CGeometricShape::ConstructContactRegionOnPoissonGrid(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, LP_CONTACT_GROUP_INFO *lpContactGroup)
{
	unsigned int						        i, j, ia;
	double                                      ax, ay, az;
	double                                      ox, oy, oz;
	double                                      lx, ly, lz;

	FILE				                        *out = NULL;
	char				                        szFileName[1024];
	char                                        szMsg[1024], szTemp[1024];

	m_nContactNumber = lpParam->nContactNumber;

	for (i = 0; i < m_nContactNumber; i++)
	{
		lpContactGroup[i]->nContactDirection = -1;

		lpContactGroup[i]->fContactOrigin[0] = lpParam->fContactOrigin[i][0];
		lpContactGroup[i]->fContactOrigin[1] = lpParam->fContactOrigin[i][1];
		lpContactGroup[i]->fContactOrigin[2] = lpParam->fContactOrigin[i][2];

		lpContactGroup[i]->fContactLength[0] = lpParam->fContactLength[i][0];
		lpContactGroup[i]->fContactLength[1] = lpParam->fContactLength[i][1];
		lpContactGroup[i]->fContactLength[2] = lpParam->fContactLength[i][2];

		lpContactGroup[i]->nContactShape = lpParam->nContactShape[i];

		lpContactGroup[i]->fContactBiasValue = lpParam->fContactBias[i];

		strcpy(lpContactGroup[i]->szContactMaterial, lpParam->szContactMaterial[i]);
		strcpy(lpContactGroup[i]->szContactShape, lpParam->szContactShape[i]);
	}

	if (m_ShapeForm == BOX_SHAPE)
	{
		for (i = 0; i < m_nContactNumber; i++)
		{
			if (lpContactGroup[i]->fContactLength[0] == 0.0)
			{
				if (m_bFrontFace)
				{
					if (lpContactGroup[i]->fContactOrigin[0] == m_originCoordination.GetCoordination(_X))
					{
						lpContactGroup[i]->nContactDirection = 1;
						if (CMPIManager::IsRootRank())
							printf("[PE] Contact group[%3d] is on X left end\n", i + 1);
					}
				}

				if (m_bBackendFace)
				{
					if (lpContactGroup[i]->fContactOrigin[0] == m_fLength[0] + m_originCoordination.GetCoordination(_X))
					{
						lpContactGroup[i]->nContactDirection = 0;
						if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
							printf("[PE] Contact group[%3d] is on X right end\n", i + 1);
					}
				}
			}
			else if (lpContactGroup[i]->fContactLength[1] == 0.0)
			{
				if (lpContactGroup[i]->fContactOrigin[1] == m_originCoordination.GetCoordination(_Y))
				{
					lpContactGroup[i]->nContactDirection = 3;
					if (CMPIManager::IsRootRank())
						printf("[PE] Contact group[%3d] is on Y left end\n", i + 1);
				}
				else if (lpContactGroup[i]->fContactOrigin[1] == m_fLength[1] + m_originCoordination.GetCoordination(_Y))
				{
					lpContactGroup[i]->nContactDirection = 2;
					if (CMPIManager::IsRootRank())
						printf("[PE] Contact group[%3d] is on Y right end\n", i + 1);
				}
				else
				{
					printf("[PE] Error: Contact group[%3d] origin in y-direction does not match to one of the boundaries.\n", i + 1);
					exit(1);
				}
			}
			else if (lpContactGroup[i]->fContactLength[2] == 0.0)
			{
				if (lpContactGroup[i]->fContactOrigin[2] == m_originCoordination.GetCoordination(_Z))
				{
					lpContactGroup[i]->nContactDirection = 5;
					if (CMPIManager::IsRootRank())
						printf("[PE] Contact group[%3d] is on Z left end\n", i + 1);
				}
				else if (lpContactGroup[i]->fContactOrigin[2] == m_fLength[2] + m_originCoordination.GetCoordination(_Z))
				{
					lpContactGroup[i]->nContactDirection = 4;
					if (CMPIManager::IsRootRank())
						printf("[PE] Contact group[%3d] is on Z right end\n", i + 1);
				}
				else
				{
					printf("[PE] Error: Contact group[%3d] origin in z-direction does not match to one of the boundaries.\n", i + 1);
					exit(1);
				}
			}
			else
			{
				printf("[PE] Error: Contact size in an direction should be zero for box shape.\n");
			}
		}

		for (ia = 0; ia < lpMapInfo->fItemCount; ia++)
		{
			ax = lpMapInfo->pfX_Coordination[ia];
			ay = lpMapInfo->pfY_Coordination[ia];
			az = lpMapInfo->pfZ_Coordination[ia];

			for (i = 0; i < m_nContactNumber; i++)
			{
				ox = lpContactGroup[i]->fContactOrigin[0];
				oy = lpContactGroup[i]->fContactOrigin[1];
				oz = lpContactGroup[i]->fContactOrigin[2];

				lx = lpContactGroup[i]->fContactLength[0];
				ly = lpContactGroup[i]->fContactLength[1];
				lz = lpContactGroup[i]->fContactLength[2];

				if (lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] == ATOM_DEFAULT_INDEX)
				{
					switch ((int)(lpContactGroup[i]->nContactDirection / 2))
					{
					case 0:
						switch (lpContactGroup[i]->nContactShape)
						{
						case BOX_CONTACT:
							if (((ay > oy) && (ay < oy + ly)) && ((az > oz) && (az < oz + lz)))
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						case CIRCLE_CONTACT:
							if ((ay - oy - ly / 2)*(ay - oy - ly / 2) / (ly / 2) / (ly / 2) + (az - oz - lz / 2)*(az - oz - lz / 2) / (lz / 2) / (lz / 2) < 1.0)
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						}
						break;
					case 1:
						switch (lpContactGroup[i]->nContactShape)
						{
						case BOX_CONTACT:
							if (((ax > ox) && (ax < ox + lx)) && ((az > oz) && (az < oz + lz)))
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						case CIRCLE_CONTACT:
							if ((ax - ox - lx / 2)*(ax - ox - lx / 2) / (lx / 2) / (lx / 2) + (az - oz - lz / 2)*(az - oz - lz / 2) / (lz / 2) / (lz / 2) < 1.0)
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						}
						break;
					case 2:
						switch (lpContactGroup[i]->nContactShape)
						{
						case BOX_CONTACT:
							if (((ax > ox) && (ax < ox + lx)) && ((ay > oy) && (ay < oy + ly)))
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						case CIRCLE_CONTACT:
							if ((ax - ox - lx / 2)*(ax - ox - lx / 2) / (lx / 2) / (lx / 2) + (ay - oy - ly / 2)*(ay - oy - ly / 2) / (ly / 2) / (ly / 2) < 1.0)
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
							break;
						}
					}
				}
			}
		}
	}

	if (m_ShapeForm == CYLINDER_SHAPE)
	{
		for (i = 0; i < m_nContactNumber; i++)
		{
			if (lpContactGroup[i]->fContactLength[0] == 0.0)
			{
				if (m_bFrontFace)
				{
					if (lpContactGroup[i]->fContactOrigin[0] == m_originCoordination.GetCoordination(_X))
					{
						lpContactGroup[i]->nContactDirection = 1;
						if (CMPIManager::IsRootRank())
							printf("[PE] Contact group[%3d] is on X left end for cylinder shape\n", i + 1);
					}
				}

				if (m_bBackendFace)
				{
					if (lpContactGroup[i]->fContactOrigin[0] == m_fLength[0] + m_originCoordination.GetCoordination(_X))
					{
						lpContactGroup[i]->nContactDirection = 0;
						if (CMPIManager::GetCurrentRank() == CMPIManager::GetTotalNodeCount() - 1)
							printf("[PE] Contact group[%3d] is on X right end for cylinder shape\n", i + 1);
					}
				}
			}
			else if (lpContactGroup[i]->fContactLength[0] > 0.0)
			{
				lpContactGroup[i]->nContactDirection = 6;
				if (CMPIManager::IsRootRank())
					printf("[PE] Contact group[%3d] is on cylinderical surface\n", i + 1);
			}
			else
			{
				printf("[PE] Error: Contact size in x-direction should be greater than or equal to zero.\n");
			}
		}

		for (ia = 0; ia < lpMapInfo->fItemCount; ia++)
		{
			ax = lpMapInfo->pfX_Coordination[ia];
			ay = lpMapInfo->pfY_Coordination[ia];
			az = lpMapInfo->pfZ_Coordination[ia];

			for (i = 0; i < m_nContactNumber; i++)
			{
				ox = lpContactGroup[i]->fContactOrigin[0];
				oy = lpContactGroup[i]->fContactOrigin[1];
				oz = lpContactGroup[i]->fContactOrigin[2];

				lx = lpContactGroup[i]->fContactLength[0];
				ly = lpContactGroup[i]->fContactLength[1];
				lz = lpContactGroup[i]->fContactLength[2];

				switch ((int)(lpContactGroup[i]->nContactDirection / 2))
				{
				case 0:
					if (lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] == ATOM_DEFAULT_INDEX)
					{
						switch (lpContactGroup[i]->nContactShape)
						{
						case BOX_CONTACT:
							if (((ay > oy) && (ay < oy + ly)) && ((az > oz) && (az < oz + lz)))
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						case CIRCLE_CONTACT:
							if ((ay - oy - ly / 2)*(ay - oy - ly / 2) / (ly / 2) / (ly / 2) + (az - oz - lz / 2)*(az - oz - lz / 2) / (lz / 2) / (lz / 2) < 1.0)
							{
								lpContactGroup[i]->ContactList.push_back(ia);
								lpMapInfo->pfNeighbor[lpContactGroup[i]->nContactDirection][ia] = ATOM_CONTACT_INDEX;
							}
							break;
						}
					}
					break;

				case 3:
					for (j = 2; j < 6; j++)
					{
						if ((lpMapInfo->pfNeighbor[j][ia] == ATOM_DEFAULT_INDEX))
						{
							switch (lpContactGroup[i]->nContactShape)
							{
							case BOX_CONTACT:
								if ((ax > ox) && (ax < ox + lx))
								{
									lpContactGroup[i]->ContactList.push_back(ia);
									lpMapInfo->pfNeighbor[j][ia] = ATOM_CONTACT_INDEX;
								}
								break;
							}
						}
					}
					break;
				}
			}
		}
	}

	// Dump contact group info
#ifndef DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;
#endif //DISABLE_MPI_ROUTINE

	if (true == lpParam->bSaveContactBiasVector)
	{
		strcpy(szTemp, "ContactGroupInfo.dat");
#ifdef _WIN32
		sprintf(szFileName, "result\\%s", szTemp);
#else
		sprintf(szFileName, "result/%s", szTemp);
#endif

#ifdef DISABLE_MPI_ROUTINE
		out = fopen(szFileName, "wt");
#else //DISABLE_MPI_ROUTINE

		if (CMPIManager::IsRootRank())
		{
			CUtility::ShowMsg("[PE] Save contact group info. to file.\n");
			out = fopen(szFileName, "wt");
		}
		else
		{
			CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
			out = fopen(szFileName, "at");
		}
#endif //DISABLE_MPI_ROUTINE
	}

	if (true == lpParam->bSaveContactBiasVector && NULL != out)
	{
		for (i = 0; i < m_nContactNumber; i++)
		{
			for (j = 0; j < lpContactGroup[i]->ContactList.size(); j++)
			{
				ia = lpContactGroup[i]->ContactList[j];
				sprintf(szMsg, "Contact group [ %3d ] %3d %5s %5.3f, atom[ %6d ] (%11.8f, %11.8f, %11.8f) \n",
					i + 1, lpContactGroup[i]->nContactDirection, lpContactGroup[i]->szContactShape, lpContactGroup[i]->fContactBiasValue,
					(int)lpMapInfo->pfID[ia], lpMapInfo->pfX_Coordination[ia], lpMapInfo->pfY_Coordination[ia], lpMapInfo->pfZ_Coordination[ia]);

				fputs(szMsg, out);
			}
		}

		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}
}

void CGeometricShape::BuildPEBiasVector(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, LP_CONTACT_GROUP_INFO *lpContactGroup, CMatrixOperation::CVector *pVecResult)
{
	unsigned int                                i, ia;
	int                                         nContactAtom, nContactDirection;
	double                                      *fBiasVectorGroup[6], fBiasSum;
	double                                      fGridSpacingSq[6];
	double                                      fEpsilon[NMAXDOMAIN];
	double                                      fNeighborEps;
	bool                                        bRtn;
	MATERIAL_INDEX								nMaterialType;
	CMaterialParam	                            materialParam;

	FILE				                        *out = NULL;
	char				                        szFileName[1024];
	char                                        szMsg[1024], szTemp[1024];

	for (i = 0; i < 6; i++)
	{
		fBiasVectorGroup[i] = (double*)malloc(sizeof(double)* (unsigned int)lpMapInfo->fItemCount);
		memset(fBiasVectorGroup[i], 0, sizeof(double)* (unsigned int)lpMapInfo->fItemCount);
	}

	for (i = 0; i < NMAXDOMAIN; i++)
	{
		nMaterialType = CGeometricAtomFactory::GetMaterialNumber(lpParam->szDomainMat[i], CGeometricAtom::ATOM_TYPE::A);
		fEpsilon[nMaterialType] = materialParam.BuildMaterialParam(lpParam->szDomainMat[i], bRtn).feips * EPSILON0;
	}

	//  Grid spacing and material property
	fGridSpacingSq[0] = 1.0 / (lpParam->fUnitcellLength[0] * lpParam->fUnitcellLength[0]) / NM / NM;
	fGridSpacingSq[1] = fGridSpacingSq[0];
	fGridSpacingSq[2] = 1.0 / (lpParam->fUnitcellLength[1] * lpParam->fUnitcellLength[1]) / NM / NM;
	fGridSpacingSq[3] = fGridSpacingSq[2];
	fGridSpacingSq[4] = 1.0 / (lpParam->fUnitcellLength[2] * lpParam->fUnitcellLength[2]) / NM / NM;
	fGridSpacingSq[5] = fGridSpacingSq[4];

	for (i = 0; i < m_nContactNumber; i++)
	{
		for (ia = 0; ia < lpContactGroup[i]->ContactList.size(); ia++)
		{
			nContactAtom = lpContactGroup[i]->ContactList[ia];
			nContactDirection = lpContactGroup[i]->nContactDirection;

			if (lpContactGroup[i]->nContactDirection == 6)
			{
				if (lpMapInfo->pfNeighbor[2][nContactAtom] == ATOM_DEFAULT_INDEX)
				{
					fBiasVectorGroup[2][nContactAtom] = lpContactGroup[i]->fContactBiasValue * fGridSpacingSq[2] * fEpsilon[(int)lpMapInfo->pMaterialNumber[nContactAtom]];
				}
				if (lpMapInfo->pfNeighbor[3][nContactAtom] == ATOM_DEFAULT_INDEX)
				{
					fBiasVectorGroup[3][nContactAtom] = lpContactGroup[i]->fContactBiasValue * fGridSpacingSq[3] * fEpsilon[(int)lpMapInfo->pMaterialNumber[nContactAtom]];
				}
				if (lpMapInfo->pfNeighbor[4][nContactAtom] == ATOM_DEFAULT_INDEX)
				{
					fBiasVectorGroup[4][nContactAtom] = lpContactGroup[i]->fContactBiasValue * fGridSpacingSq[4] * fEpsilon[(int)lpMapInfo->pMaterialNumber[nContactAtom]];
				}
				if (lpMapInfo->pfNeighbor[5][nContactAtom] == ATOM_DEFAULT_INDEX)
				{
					fBiasVectorGroup[5][nContactAtom] = lpContactGroup[i]->fContactBiasValue * fGridSpacingSq[5] * fEpsilon[(int)lpMapInfo->pMaterialNumber[nContactAtom]];
				}
			}
			else
			{
				fBiasVectorGroup[nContactDirection][nContactAtom] = lpContactGroup[i]->fContactBiasValue * fGridSpacingSq[nContactDirection] * fEpsilon[(int)lpMapInfo->pMaterialNumber[nContactAtom]];
			}
		}
	}

	pVecResult->SetSize((unsigned int)lpMapInfo->fItemCount);

	for (ia = 0; ia < lpMapInfo->fItemCount; ia++)
	{
		fBiasSum = 0.0;
		for (i = 0; i < 6; i++)
		{
			fBiasSum += fBiasVectorGroup[i][ia];
		}
		pVecResult->SetAt(ia, fBiasSum, 0.0);
	}

	// Dump bias vector construction result
#ifndef DISABLE_MPI_ROUTINE
	MPI_Request			req;
	double				fTemp = 1;
#endif //DISABLE_MPI_ROUTINE

	if (true == lpParam->bSaveContactBiasVector)
	{
		strcpy(szTemp, "ContactBiasVector.dat");
#ifdef _WIN32
		sprintf(szFileName, "result\\%s", szTemp);
#else
		sprintf(szFileName, "result/%s", szTemp);
#endif

#ifdef DISABLE_MPI_ROUTINE
		out = fopen(szFileName, "wt");
#else //DISABLE_MPI_ROUTINE

		if (CMPIManager::IsRootRank())
		{
			CUtility::ShowMsg("[PE] Save contact bias vector info. to file.\n");
			out = fopen(szFileName, "wt");
		}
		else
		{
			CMPIManager::ReceiveDoubleBufferSync(CMPIManager::GetCurrentRank() - 1, &fTemp, 1, &req);
			out = fopen(szFileName, "at");
		}
#endif //DISABLE_MPI_ROUTINE
	}

	if (true == lpParam->bSaveContactBiasVector && NULL != out)
	{
		for (i = 0; i < lpMapInfo->fItemCount; i++)
		{
			sprintf(szMsg, "%6d (%11.8f %11.8f%11.8f )%12.3f %12.3f %12.3f %12.3f %12.3f %12.3f %12.3f\n", (int)lpMapInfo->pfID[i], lpMapInfo->pfX_Coordination[i], lpMapInfo->pfY_Coordination[i], lpMapInfo->pfZ_Coordination[i],
				fBiasVectorGroup[0][i], fBiasVectorGroup[1][i], fBiasVectorGroup[2][i], fBiasVectorGroup[3][i], fBiasVectorGroup[4][i], fBiasVectorGroup[5][i], pVecResult->GetAt(i).GetRealNumber());
			fputs(szMsg, out);
		}

		fclose(out);
#ifndef DISABLE_MPI_ROUTINE
		if (CMPIManager::GetCurrentRank() < CMPIManager::GetTotalNodeCount() - 1)
			CMPIManager::SendDoubleBufferSync(CMPIManager::GetCurrentRank() + 1, &fTemp, 1, &req);
#endif //DISABLE_MPI_ROUTINE
	}
	for (i = 0; i < 6; i++)
		free(fBiasVectorGroup[i]);

}

/// <Added by jhkang end>

