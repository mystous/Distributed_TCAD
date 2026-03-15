/**
	@file		ContactGroupInfo.h
	@date		09/Sep/2015
	@author		Jihoon Kang(jhkang@kisti.re.kr), Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Structure for Contact group information
*/
#pragma once

#include "Global.h"

/**
	@struct		CONTACT_GROUP_INFO
	@brief		Structure for contact group information
*/
typedef struct {
    double              fContactOrigin[3]; ///< For contact
    double              fContactLength[3]; ///< For contact
    char				szContactMaterial[1024]; ///< Contact Material type
	char				szContactShape[1024]; ///< Contact Shape
	int					nContactShape; ///< Contact Shape
	double              fContactBiasValue;

	int					nContactDirection; ///< Contact direction, 0: Xp, 1: Xm, 2: Yp, 3: Ym, 4: Zp, 5: Zm
	int                 nContactListSize;
	std::vector<int>    ContactList;

} CONTACT_GROUP_INFO, *LP_CONTACT_GROUP_INFO;
