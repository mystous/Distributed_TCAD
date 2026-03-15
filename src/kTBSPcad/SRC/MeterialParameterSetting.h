/**
	@file		MeterialParameterSetting.h
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for material parameter setting
*/
#pragma once

#include "GeometricParameter.h"

/**
	@class		CMeterialParameterSetting
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for material parameter setting
*/
class CMeterialParameterSetting
{
public:
	CMeterialParameterSetting();
	~CMeterialParameterSetting();

	static void SetSiParameter(LPGEO_PARAMETER lpParameter); ///< Set Si material parameter
	static void SetGaAsParameter(LPGEO_PARAMETER lpParameter); ///< Set GaAs material parameter
	static void SetInAsParameter(LPGEO_PARAMETER lpParameter); ///< Set InAs material parameter
};

