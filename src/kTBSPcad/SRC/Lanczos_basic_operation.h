
// Lanczos_basic_operation.h : main header file for the PROJECT_NAME application
//

#pragma once

#ifndef __AFXWIN_H__
	#error "include 'stdafx.h' before including this file for PCH"
#endif

#include "resource.h"		// main symbols


// CLanczos_basic_operationApp:
// See Lanczos_basic_operation.cpp for the implementation of this class
//

class CLanczos_basic_operationApp : public CWinApp
{
public:
	CLanczos_basic_operationApp();

// Overrides
public:
	virtual BOOL InitInstance();

// Implementation

	DECLARE_MESSAGE_MAP()
};

extern CLanczos_basic_operationApp theApp;