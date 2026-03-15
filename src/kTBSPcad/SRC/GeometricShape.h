/**
	@file		GeometricShape.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric shape
*/
#pragma once

#include <vector>
#include "GeometricCoordination.h"
#include "GeometricDirection.h"
#include "GeometricUnitCell.h"
#include "MatrixOperation.h"
#include "CommandFileParser.h"
#include "GeometricParameter.h"
#include "AtomMapInfo.h"
#include "IGeometricUnitCellInfo.h"
#include "GeometricUnitCellInfo_zincblende.h"
#include "GeometricUnitCellInfo_cubic.h"

#include "ContactGroupInfo.h"

/**
	@class		CGeometricShape
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Geometric shape
*/
class CGeometricShape
{
public:
	CGeometricShape();
	~CGeometricShape();
	/// Building Geometric part
	void										SetOriginCoordination(double x, double y, double z); ///< Set origin coordination of shape
	void										SetDirection(double x_axis, double y_axis, double z_axis); ///< Set direciton of shape
	void										SetLength(double lx, double ly, double lz); ///< Set length of shape
	MATERIAL_INDEX								GetMaterialType(){ return m_MaterialType; }; ///< Get maetrial typpe of shap
	void										SetMaterialType(MATERIAL_INDEX type){ m_MaterialType = type; }; ///< Set maetrial type of shape
	void										SetMaterialType(char *pszType); ///< Set maetrial type of shape
	unsigned int								GetShapeForm(){ return m_ShapeForm; }; ///< Get form type of shape
	void										SetShapeForm(unsigned int form){ m_ShapeForm = form; }; ///< Get form type of shape
	void										SetShapeForm(char *pszForm); ///< Get form type of shape
	bool										GetConsideringBoundaryCondition(AXIS_DEFINE direction){ return m_bConsiderBoundaryCondition[direction]; }; ///< Get bondary condition of shape
	void										SetConsideringBoundaryCondition(bool bConsider, AXIS_DEFINE direction){ m_bConsiderBoundaryCondition[direction] = bConsider; }; ///< Set bondary condition of shape
	bool										FillUnitcell(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Spreading atom into shape
	void										BuildNeighborInformation(); ///< Find neighbor of each atom
	bool										IsFrontFace(){ return m_bFrontFace; }; ///< Check is this front face side in MPI running enviroment
	void										SetFrontFace(bool bFrontFace){ m_bFrontFace = bFrontFace; }; ///< Set front face side mark to shape object
	bool										IsBackendFace(){ return m_bBackendFace; }; ///< Check is this back end face side in MPI running enviroment
	void										SetBackendFace(bool bBackendFace){ m_bBackendFace = bBackendFace; } ///< Set back end side mark to shape object
	bool										ConstructMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo, CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Extract atom information from runtime objects
	void										ShiftAtomID(double fShift); ///< Shift atom id in MPI running enviroment
	void										PeriodicUnitCellNumbering(bool bXAxis = false); ///< Numbering to periodic unitcell
	void										InitMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo); ///< Intilize map info data
	bool										RefillPeriodicBinding(CMatrixOperation::CCSR *pResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, unsigned int nRepeatIndex, double fKValue[3]); ///< Applying phase to Hamiltonian
	double										GetTotalAtomCount(){ return m_fTotalAtomCountinMPI;}; ///< Get total valid atom count in shape
	void										SetTotalAtomCount(double fTotalAtomCountinMPI){ m_fTotalAtomCountinMPI = fTotalAtomCountinMPI;}; ///< Set total valid atom count in shape
	double										GetAtomStartID(){ return m_fAtomIDStartIndex; }; ///< Get start index of atom in shape, using in MPI running enviroment
	void										ExchangeAtomInfoBetweenNode(); ///< Exchange edge information between MPI nodes
	void										FinalShape(); ///< Finalize Shape variable
	std::vector<CGeometricAtom*>*				GetSurfaceAtomList(){ return &m_vectSurfaceAtom; }; ///< Get Surface atom list
	unsigned int								ConstructBasicGeometric(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, bool bMPI);
	/// <Added by jhkang>
	void                                        SetupPEBoundaryCondition(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LP_CONTACT_GROUP_INFO *lpContactGroup);
	bool							 			BuildPEHamiltonian(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, CMatrixOperation::CCSR *pCSRResult); ///< Build PE Hamiltonian matrix from mapinfo data
	void                                        BuildPEBiasVector(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, LP_CONTACT_GROUP_INFO *lpContactGroup, CMatrixOperation::CVector *pVecResult);
	void                                        BuildPEWaveVector(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, CMatrixOperation::CVector *pVecResult);
	int                                         IsCoordinateMatched(double fa, double fb);
	void                                        MapElecAtomOnPoissonGrid(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo);
	void                                        ConstructContactRegionOnPoissonGrid(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, LP_CONTACT_GROUP_INFO *lpContactGroup);
	bool										GetNeumannBoundaryCondition(AXIS_DEFINE direction){ return m_bNeumannBoundaryCondition[direction]; }; ///< Get Neumann boundary condition of shape
	void										SetNeumannBoundaryCondition(bool bConsider, AXIS_DEFINE direction){ m_bNeumannBoundaryCondition[direction] = bConsider; }; ///< Set Neumann boundary condition of shape
	/// <Added by jhkang end>

	/// Building Hamiltonian part
	unsigned int								m_nAtomFirstLayer; ///< First layer information for sending to previous node
	unsigned int								m_nAtomLastLayer; ///< Last layer information for sending to next node
	double*										GetUnitCellLength(){ return m_fUnitCellLength; };

private:
	/// Building Geometric part

	double										m_fLength[3]; ///< Length of shape
	double										m_fAssignedCount[3]; ///< Unitcell assigend count in shape for each direction
	unsigned int								m_ShapeForm; ///< Shape form 
	bool										m_bConsiderBoundaryCondition[3]; ///< Bondary condition for each driection
	bool										m_bFrontFace; ///< Flag of front face or not
	bool										m_bBackendFace; ///< Flag of back end face or not
	double										m_fTotalAtomCountinMPI; ///< Total valid atom count in shape 
	double										m_fAtomIDStartIndex; ///< Start atom index in current Shape
	MATERIAL_INDEX								m_MaterialType; ///< Material type of shape
	std::vector<CGeometricUnitCell>				m_vectUnitCell; ///< Array of unitcell in shape
	std::vector<CGeometricUnitCell>				m_vectPrevUnitCell; ///< Front edge unit cell that copy from previous side node
	std::vector<CGeometricUnitCell>				m_vectNextUnitCell; ///< Back end edge unit cell that copy from next side node
	std::vector<CGeometricAtom*>				m_vectSurfaceAtom;
	CGeometricCoordination						m_originCoordination; ///< Orign coordination of shape
	CGeometricDirection							m_shapDirection; ///< Direction of shape
	/// <Added by jhkang>
	int                                         m_nContactNumber;
	std::vector<double>			                m_waveFunctionValue;
	bool										m_bNeumannBoundaryCondition[3]; ///< Neumann bondary condition for each driection
	/// <Added by jhkang end>
	
	bool										IsInBoundaryCondition(int x, int y, int z, int maxX, int maxY, int maxZ); ///< Check unitcell is in the bondary area or not
	void										FreeUnitCellList(); ///< Relase unitcell list
	void										InitShape(); ///< Initialize Shape variable
	void										RotateMatrix(CMatrixOperation::CDMatrix *pMatrixNbr, CMatrixOperation::CDMatrix *pMatrixResult, double fDegree[2]); ///< Rotate matrix with calculated degree
	CGeometricAtom*								GetAtomByIndex(double fID); ///< Get atom instance by ID
	double										GetKPhaseSign(double fAtomPos, double fPeriodicAtomPos); ///< Calculating Phase sign
	int											GetPeriodicDirection(int x, int y, int z, int maxX, int maxY, int maxZ); ///< Get periodic direction information
	bool										CalculateUnitcellCount(); ///< Calculating unitcell count in shape
	void										ArrangeUnitCell(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Arranging unitcell into shape
	void										CheckingNeighborCandiate(); ///< Checking neighbor unitcell by calculating index
	double*										Serialize(double fXLayer); ///< Serialize unitcells with specific later index to double array
	void										Deserialize(std::vector<CGeometricUnitCell> *pVectUnitCell, double *pBuffer, bool bFrontSide); ///< Deerialize unitcells from double array
	void										BuildGeoFileName(char *pszFileName, CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Make atom map naming

	/// Building Hamiltonian part
	bool										SetMapInfoSize(LPNEIGHBOR_MAP_INFO lpMapInfo, double fSize); ///< Set map info size, size that means aton count in map info

public:
	void										SetShapeInformation(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Set shape information(Length, material, bondary condition and so on)
	static bool									SetAtomAndNeighborInformation(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Set neighbor information to AtomFactory
	static void									FreeMapInfo(LPNEIGHBOR_MAP_INFO lpMapInfo); ///< Release mapinfo data
	static CGeometricUnitCellInfo_zincblende	m_UnitCellInfo_zincblende;
	static CGeometricUnitCellInfo_cubic			m_UnitCellInfo_cubic;
	static IGeometricUnitCellInfo				*m_pUnitCellInfo; ///< Unitcell information pointer for using in class internal
	static CMatrixOperation::CDMatrix			m_rotationMatrix; ///< Rotation matrix for given direction
	void										SetMatchingUnitcellCount(int nCount){ m_nHandlingUnitcellCount = nCount; }

private:
	static void									BuildRotationMatrix(double fDegree[2]); ///< Build rotation matrix for given direction
	static void									CalculateDegree(CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Calculating degree from direction information
	int											m_nHandlingUnitcellCount;
	double										m_fUnitCellLength[3];
};

