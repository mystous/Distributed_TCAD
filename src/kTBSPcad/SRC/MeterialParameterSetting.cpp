/**
	@file		MeterialParameterSetting.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for material parameter setting
*/
#include "stdafx.h"
#include "MeterialParameterSetting.h"


CMeterialParameterSetting::CMeterialParameterSetting()
{
}


CMeterialParameterSetting::~CMeterialParameterSetting()
{
}

/**
	@param [out] lpParameter: Parameter setting buffer
*/
void CMeterialParameterSetting::SetInAsParameter(LPGEO_PARAMETER lpParameter)
{
	lpParameter->fEg = 0.37;
	lpParameter->fECmin = 0.59570;
	lpParameter->fEVmax = 0.22430;
	lpParameter->fa0 = 0.60583;

	lpParameter->fEsa = -5.500420;
	lpParameter->fEpa = 4.151070;
	lpParameter->fEstara = 19.710590;
	lpParameter->fEda = 13.031690;
	lpParameter->flambdaa = 0.172340;
	lpParameter->fVsssa = -1.694350;
	lpParameter->fVstarstarsa = -4.210450;
	lpParameter->fVsstarsa = -1.159870;
	lpParameter->fVspsa = 2.598230;
	lpParameter->fVstarpsa = 2.067660;
	lpParameter->fVsdsa = -2.268370;
	lpParameter->fVstardsa = -0.899370;
	lpParameter->fVppsa = 4.310640;
	lpParameter->fVpppa = -1.288950;
	lpParameter->fVpdsa = -1.731410;
	lpParameter->fVpdpa = 2.188860;
	lpParameter->fVddsa = -1.584610;
	lpParameter->fVddpa = 2.717930;
	lpParameter->fVddda = -0.505090;

	lpParameter->fCsasc = 1.258286;
	lpParameter->fCstarastarc = 2.481447;
	lpParameter->fCsastarc = 4.557774;
	lpParameter->fCsapc = 4.367575;
	lpParameter->fCstarapc = 3.298598;
	lpParameter->fCsadc = 0;
	lpParameter->fCstaradc = 1.195042;
	lpParameter->fCpapc = 4.624438;
	lpParameter->fCpadc = 0;
	lpParameter->fCdadc = 0.246999;

	lpParameter->fEsc = -0.581930;
	lpParameter->fEpc = 6.971630;
	lpParameter->fEstarc = 19.941380;
	lpParameter->fEdc = 13.307090;
	lpParameter->flambdac = 0.131200;
	lpParameter->fVsssc = -1.694350;
	lpParameter->fVstarstarsc = -4.210450;
	lpParameter->fVsstarsc = -2.426740;
	lpParameter->fVspsc = 2.809360;
	lpParameter->fVstarpsc = 0.937340;
	lpParameter->fVsdsc = -2.293090;
	lpParameter->fVstardsc = -0.488990;
	lpParameter->fVppsc = 4.310640;
	lpParameter->fVpppc = -1.288950;
	lpParameter->fVpdsc = -1.978420;
	lpParameter->fVpdpc = 2.456020;
	lpParameter->fVddsc = -1.584610;
	lpParameter->fVddpc = 2.717930;
	lpParameter->fVdddc = -0.505090;

	lpParameter->fCscsa = 1.258286;
	lpParameter->fCstarcstara = 2.481447;
	lpParameter->fCscstara = 1.086223;
	lpParameter->fCscpa = 7.029660;
	lpParameter->fCstarcpa = 7.029496;
	lpParameter->fCscda = 0.187036;
	lpParameter->fCstarcda = 1.769483;
	lpParameter->fCpcpa = 4.624438;
	lpParameter->fCpcda = 0;
	lpParameter->fCdcda = 0.246999;

	lpParameter->feta_sss = 1.924940;
	lpParameter->feta_sstars = 0.060800;
	lpParameter->feta_starstars = 0.000810;
	lpParameter->feta_sps = 1.570030;
	lpParameter->feta_starps = 1.949370;
	lpParameter->feta_sds = 1.765660;
	lpParameter->feta_stards = 2.023870;
	lpParameter->feta_pps = 2.061510;
	lpParameter->feta_ppp = 1.602470;
	lpParameter->feta_pds = 2.383820;
	lpParameter->feta_pdp = 2.455600;
	lpParameter->feta_dds = 2.322910;
	lpParameter->feta_ddp = 1.615890;
	lpParameter->feta_ddd = 2.329600;

	lpParameter->fD001 = 1.088;
	lpParameter->fD110 = 0.674;
	lpParameter->fD111 = 0.570;

	lpParameter->fEshift = 27;
}

/**
	@param [out] lpParameter: Parameter setting buffer
*/
void CMeterialParameterSetting::SetGaAsParameter(LPGEO_PARAMETER lpParameter)
{
	lpParameter->fEg = 1.424;
	lpParameter->fECmin = lpParameter->fEg;
	lpParameter->fEVmax = 0;
	lpParameter->fa0 = 0.56532;

	lpParameter->fEsa = -5.50042;
	lpParameter->fEpa = 4.15107;
	lpParameter->fEstara = 19.71059;
	lpParameter->fEda = 13.03169;
	lpParameter->flambdaa = 0.17234;
	lpParameter->fVsssa = -1.64508;
	lpParameter->fVstarstarsa = -3.67720;
	lpParameter->fVsstarsa = -1.31491;
	lpParameter->fVspsa = 2.66493;
	lpParameter->fVstarpsa = 1.97650;
	lpParameter->fVsdsa = -2.58357;
	lpParameter->fVstardsa = -0.62820;
	lpParameter->fVppsa = 4.15080;
	lpParameter->fVpppa = -1.42744;
	lpParameter->fVpdsa = -1.87428;
	lpParameter->fVpdpa = 2.52926;
	lpParameter->fVddsa = -1.26996;
	lpParameter->fVddpa = 2.50536;
	lpParameter->fVddda = -0.85174;

	lpParameter->fCsasc = 0.586960;
	lpParameter->fCstarastarc = 0.486090;
	lpParameter->fCsastarc = 0.770950;
	lpParameter->fCsapc = 0.759790;
	lpParameter->fCstarapc = 0.810790;
	lpParameter->fCsadc = 1.070150;
	lpParameter->fCstaradc = 1.032560;
	lpParameter->fCpapc = 2;
	lpParameter->fCpadc = 1.613500;
	lpParameter->fCdadc = 1.262620;

	lpParameter->fEsc = -0.24119;
	lpParameter->fEpc = 6.70776;
	lpParameter->fEstarc = 22.66352;
	lpParameter->fEdc = 12.74846;
	lpParameter->flambdac = 0.02179;
	lpParameter->fVsssc = -1.64508;
	lpParameter->fVstarstarsc = -3.67720;
	lpParameter->fVsstarsc = -2.20777;
	lpParameter->fVspsc = 2.96032;
	lpParameter->fVstarpsc = 1.02755;
	lpParameter->fVsdsc = -2.32059;
	lpParameter->fVstardsc = 0.13324;
	lpParameter->fVppsc = 4.15080;
	lpParameter->fVpppc = -1.42744;
	lpParameter->fVpdsc = -1.88964;
	lpParameter->fVpdpc = 2.54913;
	lpParameter->fVddsc = -1.26996;
	lpParameter->fVddpc = 2.50536;
	lpParameter->fVdddc = -0.85174;

	lpParameter->fCscsa = 0.586960;
	lpParameter->fCstarcstara = 0.486090;
	lpParameter->fCscstara = 0.889210;
	lpParameter->fCscpa = 1.458910;
	lpParameter->fCstarcpa = 1.212020;
	lpParameter->fCscda = 0.580530;
	lpParameter->fCstarcda = 1.323850;
	lpParameter->fCpcpa = 2;
	lpParameter->fCpcda = 1.5;
	lpParameter->fCdcda = 1.26262;

	lpParameter->feta_sss = 2.060010;
	lpParameter->feta_sstars = 0;
	lpParameter->feta_starstars = 0.212660;
	lpParameter->feta_sps = 1.384980;
	lpParameter->feta_starps = 1.399300;
	lpParameter->feta_sds = 1.898890;
	lpParameter->feta_stards = 1.785400;
	lpParameter->feta_pps = 2.684970;
	lpParameter->feta_ppp = 1.314050;
	lpParameter->feta_pds = 1.812350;
	lpParameter->feta_pdp = 2.379640;
	lpParameter->feta_dds = 1.724430;
	lpParameter->feta_ddp = 1.972530;
	lpParameter->feta_ddd = 1.896720;

	lpParameter->fD001 = 0.934;
	lpParameter->fD110 = 0.58;
	lpParameter->fD111 = 0.489;

	lpParameter->fEshift = 27;
}

/**
	@param [out] lpParameter: Parameter setting buffer
*/
void CMeterialParameterSetting::SetSiParameter(LPGEO_PARAMETER lpParameter)
{
	lpParameter->fEg = 1.13;
	lpParameter->fEVmax = 0;
	lpParameter->fa0 = 0.543;
	lpParameter->feips = 11.8;
	lpParameter->fEsa = -2.15168;
	lpParameter->fEpa = 4.22925;
	lpParameter->fEstara = 19.11650;
	lpParameter->fEda = 13.78950;
	lpParameter->flambdaa = 0.01989;
	lpParameter->fVsssa = -1.95933;
	lpParameter->fVstarstarsa = -4.24135;
	lpParameter->fVsstarsa = -1.52230;
	lpParameter->fVspsa = 3.02562;
	lpParameter->fVstarpsa = 3.15565;
	lpParameter->fVsdsa = -2.28485;
	lpParameter->fVstardsa = -0.80993;
	lpParameter->fVppsa = 4.10364;
	lpParameter->fVpppa = -1.51801;
	lpParameter->fVpdsa = -1.35554;
	lpParameter->fVpdpa = 2.38479;
	lpParameter->fVddsa = -1.68136;
	lpParameter->fVddpa = 2.58880;
	lpParameter->fVddda = -1.81400;
	lpParameter->fCsasc = 0.839421;
	lpParameter->fCstarastarc = 0.388854;
	lpParameter->fCsastarc = 0.892163;
	lpParameter->fCsapc = 0.240040;
	lpParameter->fCstarapc = 1.794403;
	lpParameter->fCsadc = 0;
	lpParameter->fCstaradc = 0.171040;
	lpParameter->fCpapc = 2.033199;
	lpParameter->fCpadc = 0;
	lpParameter->fCdadc = 2.648662;
	lpParameter->fEsc = -2.15168;
	lpParameter->fEpc = 4.22925;
	lpParameter->fEstarc = 19.11650;
	lpParameter->fEdc = 13.78950;
	lpParameter->flambdac = 0.01989;
	lpParameter->fVsssc = -1.95933;
	lpParameter->fVstarstarsc = -4.24135;
	lpParameter->fVsstarsc = -1.52230;
	lpParameter->fVspsc = 3.02562;
	lpParameter->fVstarpsc = 3.15565;
	lpParameter->fVsdsc = -2.28485;
	lpParameter->fVstardsc = -0.80993;
	lpParameter->fVppsc = 4.10364;
	lpParameter->fVpppc = -1.51801;
	lpParameter->fVpdsc = -1.35554;
	lpParameter->fVpdpc = 2.38479;
	lpParameter->fVddsc = -1.68136;
	lpParameter->fVddpc = 2.58880;
	lpParameter->fVdddc = -1.81400;
	lpParameter->fCscsa = 0.839421;
	lpParameter->fCstarcstara = 0.388854;
	lpParameter->fCscstara = 0.892163;
	lpParameter->fCscpa = 0.240040;
	lpParameter->fCstarcpa = 1.794403;
	lpParameter->fCscda = 0;
	lpParameter->fCstarcda = 0.171040;
	lpParameter->fCpcpa = 2.033199;
	lpParameter->fCpcda = 0;
	lpParameter->fCdcda = 2.648662;
	lpParameter->feta_sss = 0.562469;
	lpParameter->feta_sstars = 0.132030;
	lpParameter->feta_starstars = 0.192369;
	lpParameter->feta_sps = 2.365484;
	lpParameter->feta_starps = 0.344918;
	lpParameter->feta_sds = 2.567199;
	lpParameter->feta_stards = 1.086006;
	lpParameter->feta_pps = 0.494354;
	lpParameter->feta_ppp = 1.843851;
	lpParameter->feta_pds = 2.236358;
	lpParameter->feta_pdp = 4.512500;
	lpParameter->feta_dds = 4.668357;
	lpParameter->feta_ddp = 2.302375;
	lpParameter->feta_ddd = 0.923911;
	lpParameter->feta_const = 2.002027;
	lpParameter->fD001 = 0.776;
	lpParameter->fD110 = 0.515;
	lpParameter->fD111 = 0.444;
	lpParameter->fEshift = 27;
}