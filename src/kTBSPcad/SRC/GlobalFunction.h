/**
	@file		GlobalFunction.h
	@date		05/Jan/2016
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Global function decleare
*/
#pragma once

#include "CommandFileParser.h"

CCommandFileParser::LPINPUT_CMD_PARAM InitEnvironment(char *pszCommandFileName, bool bMPI, bool bRemovePrevResult, unsigned int &nRtnCode);
