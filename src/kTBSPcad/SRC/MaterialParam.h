/**
	@file		MaterialParam.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Material Parameter
*/
#pragma once
#include <string>
#include "GeometricParameter.h"
#include "Global.h"

#define PARAM_ORDER_MAX			83	///< Parameter count
#define PARAM_DOUBLE_MAX		81	///< Double type variable count

/**
	@class		CMaterialParam
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Material Parameter
*/
class CMaterialParam
{
public:
	CMaterialParam();
	~CMaterialParam();

	GEO_PARAMETER				BuildMaterialParam(char *pszMaterialName, bool &bResult); ///< Load material parameter
	GEO_PARAMETER				BuildMaterialParam(MATERIAL_INDEX material, MATERIAL_INDEX material2, bool &bResult); ///< Load material parameter
	GEO_PARAMETER				BuildMaterialParam(MATERIAL_INDEX material, bool &bResult); ///< Load material parameter

};

