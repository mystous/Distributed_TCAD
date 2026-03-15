/**
	@file		AtomMapInfo.h
	@date		23/Jan/2015
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Structure for neighbor information
*/
#pragma once

#include "Global.h"
#include "GeometricAtom.h"

/**
	@struct		NEIGHBOR_MAP_INFO
	@brief		Structure for neighbor information
*/
typedef struct {
	double								fItemCount; ///< Item count at atom map
	double								*pfID; ///< An array of atom ID
	CGeometricAtom::ATOM_TYPE			*pAtomType; ///< An array of atom type 0:A, 1:C
	MATERIAL_INDEX						*pMaterialNumber; ///< An array of Atom number
	MATERIAL_INDEX						*pDomainMaterialNumber; ///< An array of Domain Atom number
	double								*pfX_Coordination; ///< An array of X coordination
	double								*pfY_Coordination; ///< An array of Y coordination
	double								*pfZ_Coordination; ///< An array of Z coordination
	double								*pfNeighbor[MAX_NEIGHBOR]; ///< An array of Neighbor no 1 index
	bool								*pbPeriodicCondition[MAX_NEIGHBOR]; ///< An array of Neighbor no 1 bondary condition
	MATERIAL_INDEX						*pNeighborMaterial[MAX_NEIGHBOR]; ///< An array of Neighbor material Number
	/// <Added by jhkang>
	double								*pfAtomOnGrid;                ///< An array of elec atom number on poisson grid
	/// <Added by jhkang end>
} NEIGHBOR_MAP_INFO, *LPNEIGHBOR_MAP_INFO;

