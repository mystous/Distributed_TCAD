/**
	@file		HamiltonianBuilder.h
	@date		25/July/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for Hamiltonian building
*/
#pragma once
#include "CommandFileParser.h"
#include "AtomMapInfo.h"
#include "GeometricParameter.h"
#include "MatrixOperation.h"
#include "GeometricAtom.h"
#include <map>

using namespace std;

/**
	@class		CHamiltonianBuilder
	@date		25/July/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class includes functions for Hamiltonian building
*/
class CHamiltonianBuilder
{
public:
	CHamiltonianBuilder();
	~CHamiltonianBuilder();

	static bool							 			BuildHamiltonian(CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo, CMatrixOperation::CCSR *pCSRResult, unsigned int fAtomStartID); ///< Build Hamiltonian matrxi from mapinfo data
	static void										ResetPeriodicBinding(CMatrixOperation::CCSR *pResult, LPNEIGHBOR_MAP_INFO lpMapInfo); ///< Reset Hamiltonian before applying phase
	static void										FinalizeMatrixBuffer(); ///< Release all temporary buffer

private:
	static void										BuildHccDiagonalFor10Band(CMatrixOperation::CVector *pVector, LPGEO_PARAMETER lpParameter); ///< Build cation diagonal basic element
	static void										BuildHaaDiagonalFor10Band(CMatrixOperation::CVector *pVector, LPGEO_PARAMETER lpParameter); ///< Build aion diagonal basic element
	static void										BuildHonsiteBasicMatrixFor10Band(CMatrixOperation::CDMatrix *pMatrixHonsiteAnion, CMatrixOperation::CDMatrix *pMatrixHonsiteCation, LPGEO_PARAMETER lpParameter);  ///< Build aion and cation basic element
	static void										BuildOffsiteMatrixFor10Band(GEO_PARAMETER &parameter, CMatrixOperation::CDMatrix *pMatrixACNbr, MATERIAL_INDEX materialFrom, MATERIAL_INDEX materialDest, CGeometricAtom::ATOM_TYPE type); ///< Build offdiable elements
	static bool										FillMatrixFor10Band(CMatrixOperation::CCSR *pResult, CCommandFileParser::LPINPUT_CMD_PARAM lpParam, LPNEIGHBOR_MAP_INFO lpMapInfo); ///< Fill Hamiltonian matrix
	static void										BuildACCANeighborFor10Band(CMatrixOperation::CDMatrix *pMatrixACNbr, CMatrixOperation::CDMatrix *pMatrixCANbr, CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Build aion to cation, cation to aion direction calculation elements
	static void										InitMatirxsFor10BandFillMatrix(CMatrixOperation::CDMatrix *pMatrixTransAnion, CMatrixOperation::CDMatrix *pMatrixTransAnionTranspos, CMatrixOperation::CDMatrix *pMatrixTransCation, CMatrixOperation::CDMatrix *pMatrixTransCationTranspos, CMatrixOperation::CDMatrix *pMatrixTempSpinUp, CMatrixOperation::CDMatrix *pMatrixTempSpinUpResult, CMatrixOperation::CDMatrix *pMatrixHonsiteAnion, CMatrixOperation::CDMatrix *pMatrixHonsiteCation); ///< Initializing matrix for 10 band basis Hamiltonian
	static void										RotateTransMatrixFor10Band(); ///< Rotating 10 band basis anion and cation base matrix
	static void										InitTransMatrixFor10Band(); ///< Initializing Trans matrix for 10 band basis Hamiltonian
	static unsigned int								m_fAtomIDStartIndex; ///< Start index of atom in shape, using in MPI running enviroment
	static unsigned int								m_nBandSize; ///< Band size 5, 10, 20
	static double									m_Trans_anion[4][4]; ///< Trans matrix for anion
	static double									m_Trans_cation[4][4]; ///< Trans matrix for cation


	static vector<CMatrixOperation::CDMatrix*>		m_vectMatrixNbr; ///< Hamiltonian offdiagonal elements
	static map<int, unsigned int>					m_mapMatrixIndex; ///< Hamiltonian offdiagonal elements mapper

};

