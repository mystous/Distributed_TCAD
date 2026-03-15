/**
	@file		MaterialParam.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for Material Parameter
*/
#include "MaterialParam.h"
#include "Utility.h"
#include "MeterialParameterSetting.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <algorithm>

CMaterialParam::CMaterialParam()
{
}


CMaterialParam::~CMaterialParam()
{
}

/**
	@param pszMaterialName: Material name string
	@param bResult: When operation success assigned true, else assigned false
	@return structure instance of material parameter
*/
GEO_PARAMETER CMaterialParam::BuildMaterialParam(char *pszMaterialName, bool &bResult)
{
	char				szMaterialName[1024];
	MATERIAL_INDEX		material;

	strcpy(szMaterialName, pszMaterialName);
	CUtility::ConvertLower(szMaterialName);
	
	if (!strcmp(szMaterialName, "si"))
		material = Si;
	else if (!strcmp(szMaterialName, "gaas"))
		material = GaAs;
	/*else if (!strcmp(szMaterialName, "as"))
		material = As;*/
	else if (!strcmp(szMaterialName, "inas"))
		material = InAs;
	else if (!strcmp(szMaterialName, "oxide"))
		material = Oxide;
	else
		material = ATOM_NUM_BASE;

	return BuildMaterialParam(material, bResult);;
}

/**
	@param material: Material index
	@param bResult: When operation success assigned true, else assigned false
	@return structure instance of material parameter
*/
GEO_PARAMETER CMaterialParam::BuildMaterialParam(MATERIAL_INDEX material, bool &bResult)
{
	GEO_PARAMETER		parameter;

	switch (material)
	{
	case Si:
		strcpy(parameter.strMaterialType, "Si");
		CMeterialParameterSetting::SetSiParameter(&parameter);
		bResult = true;
		break;
	case GaAs:
		strcpy(parameter.strMaterialType, "GaAs");
		parameter.feips = 12.9;
		CMeterialParameterSetting::SetGaAsParameter(&parameter);
		bResult = true;
		break;
	case InAs:
		strcpy(parameter.strMaterialType, "InAs");
		parameter.feips = 15.15;
		CMeterialParameterSetting::SetInAsParameter(&parameter);
		bResult = true;
		break;
	case Oxide:
		parameter.feips = 3.9;
		bResult = true;
		break;
	default:
		bResult = false;
		break;
	}

	return parameter;
}

/**
	@param material: Material index
	@param material: Material index 2
	@param bResult: When operation success assigned true, else assigned false
	@return structure instance of material parameter
*/
GEO_PARAMETER CMaterialParam::BuildMaterialParam(MATERIAL_INDEX material, MATERIAL_INDEX material2, bool &bResult)
{
	GEO_PARAMETER		parameter;
	MATERIAL_INDEX		multimater = (MATERIAL_INDEX)(material | material2);

	switch (multimater)
	{
	case Si:
		strcpy(parameter.strMaterialType, "Si");
		CMeterialParameterSetting::SetSiParameter(&parameter);
		bResult = true;
		break;
	case GaAs:
		strcpy(parameter.strMaterialType, "GaAs");
		CMeterialParameterSetting::SetGaAsParameter(&parameter);
		bResult = true;
		break;
	case InAs:
		strcpy(parameter.strMaterialType, "InAs");
		CMeterialParameterSetting::SetInAsParameter(&parameter);
		bResult = true;
		break;
	default:
		bResult = false;
		break;
	}

	return parameter;
}
