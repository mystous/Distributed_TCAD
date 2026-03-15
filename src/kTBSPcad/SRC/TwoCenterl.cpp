/**
	@file		TwoCenterl.cpp
	@date		03/Oct/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Class for calculating parameter
*/
#include "TwoCenterl.h"
#include <math.h>


CTwoCenterl::CTwoCenterl()
{
}


CTwoCenterl::~CTwoCenterl()
{
}

/**
	@param [out] paramter: Geometric parameters
	@param type: Atom type
*/
void CTwoCenterl::BuildTwoCenterlParam(GEO_PARAMETER &parameter, CGeometricAtom::ATOM_TYPE type)
{
	double				fL2 = parameter.fL * parameter.fL;
	double				fM2 = parameter.fM * parameter.fM;
	double				fN2 = parameter.fN * parameter.fN;
	double				fLMN = parameter.fL * parameter.fM * parameter.fN;
	double				fLM = parameter.fL * parameter.fM;
	double				fLN = parameter.fL * parameter.fN;
	double				fMN = parameter.fM * parameter.fN;

	switch (type)
	{
	case CGeometricAtom::A:
		//%Coupling with <sa|
		parameter.fVsasc = parameter.fVsssa;
		parameter.fVsapxc = parameter.fL * parameter.fVspsa;
		parameter.fVsapyc = parameter.fM * parameter.fVspsa;
		parameter.fVsapzc = parameter.fN * parameter.fVspsa;
		parameter.fVsastc = parameter.fVsstarsa;
		parameter.fVsad1c = sqrt(3.) * fLM * parameter.fVsdsa;
		parameter.fVsad2c = sqrt(3.) * fMN * parameter.fVsdsa;
		parameter.fVsad3c = sqrt(3.) * fLN * parameter.fVsdsa;
		parameter.fVsad4c = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsa;
		parameter.fVsad5c = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsa;

		//%Coupling with <pxa |
		parameter.fVpxasc = -parameter.fL * parameter.fVspsc;
		parameter.fVpxapxc = fL2 * parameter.fVppsa + (1 - fL2) * parameter.fVpppa;
		parameter.fVpxapyc = fLM * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpxapzc = fLN * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpxastc = -parameter.fL * parameter.fVstarpsc;
		parameter.fVpxad1c = sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsa + parameter.fM * (1 - 2 * fL2) * parameter.fVpdpa;
		parameter.fVpxad2c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
		parameter.fVpxad3c = sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsa + parameter.fN * (1 - 2 * fL2) * parameter.fVpdpa;
		parameter.fVpxad4c = sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsa + parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpa;
		parameter.fVpxad5c = parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa - sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpa;

		//%Coupling with <pya |
		parameter.fVpyasc = -parameter.fM * parameter.fVspsc;
		parameter.fVpyapxc = fLM * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpyapyc = fM2 * parameter.fVppsa + (1 - fM2) * parameter.fVpppa;
		parameter.fVpyapzc = fMN * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpyastc = -parameter.fM * parameter.fVstarpsc;
		parameter.fVpyad1c = sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsa + parameter.fL * (1 - 2 * fM2) * parameter.fVpdpa;
		parameter.fVpyad2c = sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsa + parameter.fN * (1 - 2 * fM2) * parameter.fVpdpa;
		parameter.fVpyad3c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
		parameter.fVpyad4c = sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsa - parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpa;
		parameter.fVpyad5c = parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa - sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpa;

		//%Coupling with <pza |
		parameter.fVpzasc = -parameter.fN * parameter.fVspsc;
		parameter.fVpzapxc = fLN * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpzapyc = parameter.fN * parameter.fM * (parameter.fVppsa - parameter.fVpppa);
		parameter.fVpzapzc = fN2 * parameter.fVppsa + (1 - fN2) * parameter.fVpppa;
		parameter.fVpzastc = -parameter.fN * parameter.fVstarpsc;
		parameter.fVpzad1c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
		parameter.fVpzad2c = sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsa + parameter.fM * (1 - 2 * fN2) * parameter.fVpdpa;
		parameter.fVpzad3c = sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsa + parameter.fL * (1 - 2 * fN2) * parameter.fVpdpa;
		parameter.fVpzad4c = sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsa - parameter.fN * (fL2 - fM2) * parameter.fVpdpa;
		parameter.fVpzad5c = parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa + sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpa;

		//%Coupling with <sta |
		parameter.fVstasc = parameter.fVsstarsc;
		parameter.fVstapxc = parameter.fL * parameter.fVstarpsa;
		parameter.fVstapyc = parameter.fM * parameter.fVstarpsa;
		parameter.fVstapzc = parameter.fN * parameter.fVstarpsa;
		parameter.fVstastc = parameter.fVstarstarsa;
		parameter.fVstad1c = sqrt(3.) * fLM * parameter.fVstardsa;
		parameter.fVstad2c = sqrt(3.) * fMN * parameter.fVstardsa;
		parameter.fVstad3c = sqrt(3.) * fLN * parameter.fVstardsa;
		parameter.fVstad4c = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsa;
		parameter.fVstad5c = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsa;

		//%Coupling with <d1a |
		parameter.fVd1asc = sqrt(3.) * fLM * parameter.fVsdsc;
		parameter.fVd1apxc = -sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsc - parameter.fM * (1 - 2 * fL2) * parameter.fVpdpc;
		parameter.fVd1apyc = -sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsc - parameter.fL * (1 - 2 * fM2) * parameter.fVpdpc;
		parameter.fVd1apzc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
		parameter.fVd1astc = sqrt(3.) * fLM * parameter.fVstardsc;
		parameter.fVd1ad1c = 3 * fL2 * fM2 * parameter.fVddsa + (fL2 + fM2 - 4 * fL2 * fM2) * parameter.fVddpa + (fN2 + fL2 * fM2) * parameter.fVddda;
		parameter.fVd1ad2c = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsa + fLN * (1 - 4 * fM2) * parameter.fVddpa + fLN * (fM2 - 1) * parameter.fVddda;
		parameter.fVd1ad3c = 3 * fL2 * fMN * parameter.fVddsa + fMN * (1 - 4 * fL2) * parameter.fVddpa + fMN * (fL2 - 1) * parameter.fVddda;
		parameter.fVd1ad4c = (3. / 2) * parameter.fL*parameter.fM * (fL2 - fM2) * parameter.fVddsa + 2 * fLM * (fM2 - fL2) * parameter.fVddpa + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVddda;
		parameter.fVd1ad5c = sqrt(3.) * fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpa + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVddda;

		//%Coupling with <d2a |
		parameter.fVd2asc = sqrt(3.) * fMN * parameter.fVsdsc;
		parameter.fVd2apxc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
		parameter.fVd2apyc = -sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsc - parameter.fN * (1 - 2 * fM2) * parameter.fVpdpc;
		parameter.fVd2apzc = -sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsc - parameter.fM * (1 - 2 * fN2) * parameter.fVpdpc;
		parameter.fVd2astc = sqrt(3.) * fMN * parameter.fVstardsc;
		parameter.fVd2ad1c = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsa + fLN * (1 - 4 * fM2) * parameter.fVddpa + fLN * (fM2 - 1) * parameter.fVddda;
		parameter.fVd2ad2c = 3 * fN2 * fM2 * parameter.fVddsa + (fN2 + fM2 - 4 * fN2 * fM2) * parameter.fVddpa + (fL2 + fN2 * fM2) * parameter.fVddda;
		parameter.fVd2ad3c = 3 * fN2 * fLM * parameter.fVddsa + fLM * (1 - 4 * fN2) * parameter.fVddpa + fLM * (fN2 - 1) * parameter.fVddda;
		parameter.fVd2ad4c = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsa - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpa + fMN * (1 + (1. / 2) * (parameter.fL*parameter.fL - fM2)) * parameter.fVddda;
		parameter.fVd2ad5c = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVddda;

		//%Coupling with <d3a |
		parameter.fVd3asc = sqrt(3.) * fLN * parameter.fVsdsc;
		parameter.fVd3apxc = -sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsc - parameter.fN * (1 - 2 * fL2) * parameter.fVpdpc;
		parameter.fVd3apyc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
		parameter.fVd3apzc = -sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsc - parameter.fL * (1 - 2 * fN2) * parameter.fVpdpc;
		parameter.fVd3astc = sqrt(3.) * fLN * parameter.fVstardsc;
		parameter.fVd3ad1c = 3 * fL2 * fMN * parameter.fVddsa + fMN *(1 - 4 * fL2) * parameter.fVddpa + fMN * (fL2 - 1) * parameter.fVddda;
		parameter.fVd3ad2c = 3 * fN2 * fLM * parameter.fVddsa + fLM * (1 - 4 * fN2) * parameter.fVddpa + fLM * (fN2 - 1) * parameter.fVddda;
		parameter.fVd3ad3c = 3 * fN2 * fL2 * parameter.fVddsa + (fN2 + fL2 - 4 * fN2 * fL2) * parameter.fVddpa + (fM2 + fN2 * fL2) * parameter.fVddda;
		parameter.fVd3ad4c = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsa + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpa - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
		parameter.fVd3ad5c = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVddda;

		//%Coupling with <d4a |
		parameter.fVd4asc = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsc;
		parameter.fVd4apxc = -sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsc - parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpc;
		parameter.fVd4apyc = -sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsc + parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpc;
		parameter.fVd4apzc = -sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsc + parameter.fN * (fL2 - fM2) * parameter.fVpdpc;
		parameter.fVd4astc = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsc;
		parameter.fVd4ad1c = (3. / 2) * fLM * (fL2 - fM2) * parameter.fVddsa + 2 * fLM * (fM2 - fL2) * parameter.fVddpa + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVddda;
		parameter.fVd4ad2c = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsa - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpa + fMN * (1 + (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
		parameter.fVd4ad3c = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsa + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpa - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
		parameter.fVd4ad4c = (3. / 4) * (fL2 - fM2) * (fL2 - fM2) * parameter.fVddsa + (fL2 + fM2 - (fL2 - fM2) * (fL2 - fM2)) * parameter.fVddpa + (fN2 + (1. / 4) * (fL2 - fM2) * (fL2 - fM2)) * parameter.fVddda;
		parameter.fVd4ad5c = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpa + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVddda;

		//%Coupling with <d5a |
		parameter.fVd5asc = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsc;
		parameter.fVd5apxc = -parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc + sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpc;
		parameter.fVd5apyc = -parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc + sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpc;
		parameter.fVd5apzc = -parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc - sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpc;
		parameter.fVd5astc = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsc;
		parameter.fVd5ad1c = sqrt(3.)  *fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpa + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVddda;
		parameter.fVd5ad2c = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVddda;
		parameter.fVd5ad3c = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVddda;
		parameter.fVd5ad4c = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpa + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVddda;
		parameter.fVd5ad5c = (fN2 - (1. / 2) * (fL2 + fM2)) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + 3 * fN2 * (fL2 + fM2) * parameter.fVddpa + (3. / 4) * (fL2 + fM2) * (fL2 + fM2) * parameter.fVddda;
		break;
	case CGeometricAtom::C:
		//%Coupling with <sc  |
		parameter.fVscsa = parameter.fVsssc;
		parameter.fVscpxa = parameter.fL * parameter.fVspsc;
		parameter.fVscpya = parameter.fM * parameter.fVspsc;
		parameter.fVscpza = parameter.fN * parameter.fVspsc;
		parameter.fVscsta = parameter.fVsstarsc;
		parameter.fVscd1a = sqrt(3.) * fLM * parameter.fVsdsc;
		parameter.fVscd2a = sqrt(3.) * fMN * parameter.fVsdsc;
		parameter.fVscd3a = sqrt(3.) * fLN * parameter.fVsdsc;
		parameter.fVscd4a = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsc;
		parameter.fVscd5a = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsc;

		//%Coupling with <pxc |
		parameter.fVpxcsa = -parameter.fL * parameter.fVspsa;
		parameter.fVpxcpxa = fL2 * parameter.fVppsc + (1 - fL2) * parameter.fVpppc;
		parameter.fVpxcpya = fLM * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpxcpza = fLN * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpxcsta = -parameter.fL * parameter.fVstarpsa;
		parameter.fVpxcd1a = sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsc + parameter.fM * (1 - 2 * fL2) * parameter.fVpdpc;
		parameter.fVpxcd2a = sqrt(3.) * fLMN * parameter.fVpdsc - 2 * fLMN * parameter.fVpdpc;
		parameter.fVpxcd3a = sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsc + parameter.fN * (1 - 2 * fL2) * parameter.fVpdpc;
		parameter.fVpxcd4a = sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsc + parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpc;
		parameter.fVpxcd5a = parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc - sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpc;

		//%Coupling with <pyc |
		parameter.fVpycsa = -parameter.fM * parameter.fVspsa;
		parameter.fVpycpxa = fLM * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpycpya = fM2 * parameter.fVppsc + (1 - fM2) * parameter.fVpppc;
		parameter.fVpycpza = fMN * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpycsta = -parameter.fM * parameter.fVstarpsa;
		parameter.fVpycd1a = sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsc + parameter.fL * (1 - 2 * fM2) * parameter.fVpdpc;
		parameter.fVpycd2a = sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsc + parameter.fN * (1 - 2 * fM2) * parameter.fVpdpc;
		parameter.fVpycd3a = sqrt(3.) * fLMN * parameter.fVpdsc - 2 * fLMN * parameter.fVpdpc;
		parameter.fVpycd4a = sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsc - parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpc;
		parameter.fVpycd5a = parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc - sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpc;

		//%Coupling with <pzc |
		parameter.fVpzcsa = -parameter.fN * parameter.fVspsa;
		parameter.fVpzcpxa = fLN * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpzcpya = parameter.fN * parameter.fM * (parameter.fVppsc - parameter.fVpppc);
		parameter.fVpzcpza = fN2 * parameter.fVppsc + (1 - fN2) * parameter.fVpppc;
		parameter.fVpzcsta = -parameter.fN * parameter.fVstarpsa;
		parameter.fVpzcd1a = sqrt(3.) * fLMN * parameter.fVpdsc - 2 * fLMN * parameter.fVpdpc;
		parameter.fVpzcd2a = sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsc + parameter.fM * (1 - 2 * fN2) * parameter.fVpdpc;
		parameter.fVpzcd3a = sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsc + parameter.fL * (1 - 2 * fN2) * parameter.fVpdpc;
		parameter.fVpzcd4a = sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsc - parameter.fN * (fL2 - fM2) * parameter.fVpdpc;
		parameter.fVpzcd5a = parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc + sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpc;

		//%Coupling with <stc |
		parameter.fVstcsa = parameter.fVsstarsa;
		parameter.fVstcpxa = parameter.fL * parameter.fVstarpsc;
		parameter.fVstcpya = parameter.fM * parameter.fVstarpsc;
		parameter.fVstcpza = parameter.fN * parameter.fVstarpsc;
		parameter.fVstcsta = parameter.fVstarstarsc;
		parameter.fVstcd1a = sqrt(3.) * fLM * parameter.fVstardsc;
		parameter.fVstcd2a = sqrt(3.) * fMN * parameter.fVstardsc;
		parameter.fVstcd3a = sqrt(3.) * fLN * parameter.fVstardsc;
		parameter.fVstcd4a = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsc;
		parameter.fVstcd5a = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsc;

		//%Coupling with <d1c |
		parameter.fVd1csa = sqrt(3.) * fLM * parameter.fVsdsa;
		parameter.fVd1cpxa = -sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsa - parameter.fM * (1 - 2 * fL2) * parameter.fVpdpa;
		parameter.fVd1cpya = -sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsa - parameter.fL * (1 - 2 * fM2) * parameter.fVpdpa;
		parameter.fVd1cpza = -sqrt(3.) * fLMN * parameter.fVpdsa + 2 * fLMN * parameter.fVpdpa;
		parameter.fVd1csta = sqrt(3.) * fLM * parameter.fVstardsa;
		parameter.fVd1cd1a = 3 * fL2 * fM2 * parameter.fVddsc + (fL2 + fM2 - 4 * fL2 * fM2) * parameter.fVddpc + (fN2 + fL2 * fM2) * parameter.fVdddc;
		parameter.fVd1cd2a = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsc + fLN * (1 - 4 * fM2) * parameter.fVddpc + fLN * (fM2 - 1) * parameter.fVdddc;
		parameter.fVd1cd3a = 3 * fL2 * fMN * parameter.fVddsc + fMN * (1 - 4 * fL2) * parameter.fVddpc + fMN * (fL2 - 1) * parameter.fVdddc;
		parameter.fVd1cd4a = (3. / 2) * parameter.fL*parameter.fM * (fL2 - fM2) * parameter.fVddsc + 2 * fLM * (fM2 - fL2) * parameter.fVddpc + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVdddc;
		parameter.fVd1cd5a = sqrt(3.) * fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpc + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVdddc;

		//%Coupling with <d2c |
		parameter.fVd2csa = sqrt(3.) * fMN * parameter.fVsdsa;
		parameter.fVd2cpxa = -sqrt(3.) * fLMN * parameter.fVpdsa + 2 * fLMN * parameter.fVpdpa;
		parameter.fVd2cpya = -sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsa - parameter.fN * (1 - 2 * fM2) * parameter.fVpdpa;
		parameter.fVd2cpza = -sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsa - parameter.fM * (1 - 2 * fN2) * parameter.fVpdpa;
		parameter.fVd2csta = sqrt(3.) * fMN * parameter.fVstardsa;
		parameter.fVd2cd1a = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsc + fLN * (1 - 4 * fM2) * parameter.fVddpc + fLN * (fM2 - 1) * parameter.fVdddc;
		parameter.fVd2cd2a = 3 * fN2 * fM2 * parameter.fVddsc + (fN2 + fM2 - 4 * fN2 * fM2) * parameter.fVddpc + (fL2 + fN2 * fM2) * parameter.fVdddc;
		parameter.fVd2cd3a = 3 * fN2 * fLM * parameter.fVddsc + fLM * (1 - 4 * fN2) * parameter.fVddpc + fLM * (fN2 - 1) * parameter.fVdddc;
		parameter.fVd2cd4a = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsc - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpc + fMN * (1 + (1. / 2) * (parameter.fL*parameter.fL - fM2)) * parameter.fVdddc;
		parameter.fVd2cd5a = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpc - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVdddc;

		//%Coupling with <d3c |
		parameter.fVd3csa = sqrt(3.) * fLN * parameter.fVsdsa;
		parameter.fVd3cpxa = -sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsa - parameter.fN * (1 - 2 * fL2) * parameter.fVpdpa;
		parameter.fVd3cpya = -sqrt(3.) * fLMN * parameter.fVpdsa + 2 * fLMN * parameter.fVpdpa;
		parameter.fVd3cpza = -sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsa - parameter.fL * (1 - 2 * fN2) * parameter.fVpdpa;
		parameter.fVd3csta = sqrt(3.) * fLN * parameter.fVstardsa;
		parameter.fVd3cd1a = 3 * fL2 * fMN * parameter.fVddsc + fMN *(1 - 4 * fL2) * parameter.fVddpc + fMN * (fL2 - 1) * parameter.fVdddc;
		parameter.fVd3cd2a = 3 * fN2 * fLM * parameter.fVddsc + fLM * (1 - 4 * fN2) * parameter.fVddpc + fLM * (fN2 - 1) * parameter.fVdddc;
		parameter.fVd3cd3a = 3 * fN2 * fL2 * parameter.fVddsc + (fN2 + fL2 - 4 * fN2 * fL2) * parameter.fVddpc + (fM2 + fN2 * fL2) * parameter.fVdddc;
		parameter.fVd3cd4a = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsc + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpc - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVdddc;
		parameter.fVd3cd5a = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpc - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVdddc;

		//%Coupling with <d4c |
		parameter.fVd4csa = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsa;
		parameter.fVd4cpxa = -sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsa - parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpa;
		parameter.fVd4cpya = -sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsa + parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpa;
		parameter.fVd4cpza = -sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsa + parameter.fN * (fL2 - fM2) * parameter.fVpdpa;
		parameter.fVd4csta = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsa;
		parameter.fVd4cd1a = (3. / 2) * fLM * (fL2 - fM2) * parameter.fVddsc + 2 * fLM * (fM2 - fL2) * parameter.fVddpc + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVdddc;
		parameter.fVd4cd2a = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsc - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpc + fMN * (1 + (1. / 2) * (fL2 - fM2)) * parameter.fVdddc;
		parameter.fVd4cd3a = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsc + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpc - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVdddc;
		parameter.fVd4cd4a = (3. / 4) * (fL2 - fM2) * (fL2 - fM2) * parameter.fVddsc + (fL2 + fM2 - (fL2 - fM2) * (fL2 - fM2)) * parameter.fVddpc + (fN2 + (1. / 4) * (fL2 - fM2) * (fL2 - fM2)) * parameter.fVdddc;
		parameter.fVd4cd5a = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpc + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVdddc;

		//%Coupling with <d5c |
		parameter.fVd5csa = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsa;
		parameter.fVd5cpxa = -parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa + sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpa;
		parameter.fVd5cpya = -parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa + sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpa;
		parameter.fVd5cpza = -parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa - sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpa;
		parameter.fVd5csta = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsa;
		parameter.fVd5cd1a = sqrt(3.)  *fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpc + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVdddc;
		parameter.fVd5cd2a = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpc - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVdddc;
		parameter.fVd5cd3a = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpc - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVdddc;
		parameter.fVd5cd4a = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpc + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVdddc;
		parameter.fVd5cd5a = (fN2 - (1. / 2) * (fL2 + fM2)) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsc + 3 * fN2 * (fL2 + fM2) * parameter.fVddpc + (3. / 4) * (fL2 + fM2) * (fL2 + fM2) * parameter.fVdddc;

		break;
	}/*
	//%Coupling with <sa|
	parameter.fVsasc = parameter.fVsssa;
	parameter.fVsapxc = parameter.fL * parameter.fVspsa;
	parameter.fVsapyc = parameter.fM * parameter.fVspsa;
	parameter.fVsapzc = parameter.fN * parameter.fVspsa;
	parameter.fVsastc = parameter.fVsstarsa;
	parameter.fVsad1c = sqrt(3.) * fLM * parameter.fVsdsa;
	parameter.fVsad2c = sqrt(3.) * fMN * parameter.fVsdsa;
	parameter.fVsad3c = sqrt(3.) * fLN * parameter.fVsdsa;
	parameter.fVsad4c = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsa;
	parameter.fVsad5c = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsa;

	//%Coupling with <pxa |
	parameter.fVpxasc = -parameter.fL * parameter.fVspsc;
	parameter.fVpxapxc = fL2 * parameter.fVppsa + (1 - fL2) * parameter.fVpppa;
	parameter.fVpxapyc = fLM * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpxapzc = fLN * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpxastc = -parameter.fL * parameter.fVstarpsc;
	parameter.fVpxad1c = sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsa + parameter.fM * (1 - 2 * fL2) * parameter.fVpdpa;
	parameter.fVpxad2c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
	parameter.fVpxad3c = sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsa + parameter.fN * (1 - 2 * fL2) * parameter.fVpdpa;
	parameter.fVpxad4c = sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsa + parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpa;
	parameter.fVpxad5c = parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa - sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpa;

	//%Coupling with <pya |
	parameter.fVpyasc = -parameter.fM * parameter.fVspsc;
	parameter.fVpyapxc = fLM * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpyapyc = fM2 * parameter.fVppsa + (1 - fM2) * parameter.fVpppa;
	parameter.fVpyapzc = fMN * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpyastc = -parameter.fM * parameter.fVstarpsc;
	parameter.fVpyad1c = sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsa + parameter.fL * (1 - 2 * fM2) * parameter.fVpdpa;
	parameter.fVpyad2c = sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsa + parameter.fN * (1 - 2 * fM2) * parameter.fVpdpa;
	parameter.fVpyad3c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
	parameter.fVpyad4c = sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsa - parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpa;
	parameter.fVpyad5c = parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa - sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpa;

	//%Coupling with <pza |
	parameter.fVpzasc = -parameter.fN * parameter.fVspsc;
	parameter.fVpzapxc = fLN * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpzapyc = parameter.fN * parameter.fM * (parameter.fVppsa - parameter.fVpppa);
	parameter.fVpzapzc = fN2 * parameter.fVppsa + (1 - fN2) * parameter.fVpppa;
	parameter.fVpzastc = -parameter.fN * parameter.fVstarpsc;
	parameter.fVpzad1c = sqrt(3.) * fLMN * parameter.fVpdsa - 2 * fLMN * parameter.fVpdpa;
	parameter.fVpzad2c = sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsa + parameter.fM * (1 - 2 * fN2) * parameter.fVpdpa;
	parameter.fVpzad3c = sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsa + parameter.fL * (1 - 2 * fN2) * parameter.fVpdpa;
	parameter.fVpzad4c = sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsa - parameter.fN * (fL2 - fM2) * parameter.fVpdpa;
	parameter.fVpzad5c = parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsa + sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpa;

	//%Coupling with <sta |
	parameter.fVstasc = parameter.fVsstarsc;
	parameter.fVstapxc = parameter.fL * parameter.fVstarpsa;
	parameter.fVstapyc = parameter.fM * parameter.fVstarpsa;
	parameter.fVstapzc = parameter.fN * parameter.fVstarpsa;
	parameter.fVstastc = parameter.fVstarstarsa;
	parameter.fVstad1c = sqrt(3.) * fLM * parameter.fVstardsa;
	parameter.fVstad2c = sqrt(3.) * fMN * parameter.fVstardsa;
	parameter.fVstad3c = sqrt(3.) * fLN * parameter.fVstardsa;
	parameter.fVstad4c = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsa;
	parameter.fVstad5c = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsa;

	//%Coupling with <d1a |
	parameter.fVd1asc = sqrt(3.) * fLM * parameter.fVsdsc;
	parameter.fVd1apxc = -sqrt(3.) * fL2 * parameter.fM * parameter.fVpdsc - parameter.fM * (1 - 2 * fL2) * parameter.fVpdpc;
	parameter.fVd1apyc = -sqrt(3.) * fM2 * parameter.fL * parameter.fVpdsc - parameter.fL * (1 - 2 * fM2) * parameter.fVpdpc;
	parameter.fVd1apzc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
	parameter.fVd1astc = sqrt(3.) * fLM * parameter.fVstardsc;
	parameter.fVd1ad1c = 3 * fL2 * fM2 * parameter.fVddsa + (fL2 + fM2 - 4 * fL2 * fM2) * parameter.fVddpa + (fN2 + fL2 * fM2) * parameter.fVddda;
	parameter.fVd1ad2c = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsa + fLN * (1 - 4 * fM2) * parameter.fVddpa + fLN * (fM2 - 1) * parameter.fVddda;
	parameter.fVd1ad3c = 3 * fL2 * fMN * parameter.fVddsa + fMN * (1 - 4 * fL2) * parameter.fVddpa + fMN * (fL2 - 1) * parameter.fVddda;
	parameter.fVd1ad4c = (3. / 2) * parameter.fL*parameter.fM * (fL2 - fM2) * parameter.fVddsa + 2 * fLM * (fM2 - fL2) * parameter.fVddpa + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVddda;
	parameter.fVd1ad5c = sqrt(3.) * fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpa + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVddda;

	//%Coupling with <d2a |
	parameter.fVd2asc = sqrt(3.) * fMN * parameter.fVsdsc;
	parameter.fVd2apxc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
	parameter.fVd2apyc = -sqrt(3.) * fM2 * parameter.fN * parameter.fVpdsc - parameter.fN * (1 - 2 * fM2) * parameter.fVpdpc;
	parameter.fVd2apzc = -sqrt(3.) * fN2 * parameter.fM * parameter.fVpdsc - parameter.fM * (1 - 2 * fN2) * parameter.fVpdpc;
	parameter.fVd2astc = sqrt(3.) * fMN * parameter.fVstardsc;
	parameter.fVd2ad1c = 3 * parameter.fL * fM2 * parameter.fN * parameter.fVddsa + fLN * (1 - 4 * fM2) * parameter.fVddpa + fLN * (fM2 - 1) * parameter.fVddda;
	parameter.fVd2ad2c = 3 * fN2 * fM2 * parameter.fVddsa + (fN2 + fM2 - 4 * fN2 * fM2) * parameter.fVddpa + (fL2 + fN2 * fM2) * parameter.fVddda;
	parameter.fVd2ad3c = 3 * fN2 * fLM * parameter.fVddsa + fLM * (1 - 4 * fN2) * parameter.fVddpa + fLM * (fN2 - 1) * parameter.fVddda;
	parameter.fVd2ad4c = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsa - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpa + fMN * (1 + (1. / 2) * (parameter.fL*parameter.fL - fM2)) * parameter.fVddda;
	parameter.fVd2ad5c = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVddda;

	//%Coupling with <d3a |
	parameter.fVd3asc = sqrt(3.) * fLN * parameter.fVsdsc;
	parameter.fVd3apxc = -sqrt(3.) * fL2 * parameter.fN * parameter.fVpdsc - parameter.fN * (1 - 2 * fL2) * parameter.fVpdpc;
	parameter.fVd3apyc = -sqrt(3.) * fLMN * parameter.fVpdsc + 2 * fLMN * parameter.fVpdpc;
	parameter.fVd3apzc = -sqrt(3.) * fN2 * parameter.fL * parameter.fVpdsc - parameter.fL * (1 - 2 * fN2) * parameter.fVpdpc;
	parameter.fVd3astc = sqrt(3.) * fLN * parameter.fVstardsc;
	parameter.fVd3ad1c = 3 * fL2 * fMN * parameter.fVddsa + fMN *(1 - 4 * fL2) * parameter.fVddpa + fMN * (fL2 - 1) * parameter.fVddda;
	parameter.fVd3ad2c = 3 * fN2 * fLM * parameter.fVddsa + fLM * (1 - 4 * fN2) * parameter.fVddpa + fLM * (fN2 - 1) * parameter.fVddda;
	parameter.fVd3ad3c = 3 * fN2 * fL2 * parameter.fVddsa + (fN2 + fL2 - 4 * fN2 * fL2) * parameter.fVddpa + (fM2 + fN2 * fL2) * parameter.fVddda;
	parameter.fVd3ad4c = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsa + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpa - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
	parameter.fVd3ad5c = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVddda;

	//%Coupling with <d4a |
	parameter.fVd4asc = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVsdsc;
	parameter.fVd4apxc = -sqrt(3.) / 2 * parameter.fL * (fL2 - fM2) * parameter.fVpdsc - parameter.fL * (1 - fL2 + fM2) * parameter.fVpdpc;
	parameter.fVd4apyc = -sqrt(3.) / 2 * parameter.fM * (fL2 - fM2) * parameter.fVpdsc + parameter.fM * (1 - fM2 + fL2) * parameter.fVpdpc;
	parameter.fVd4apzc = -sqrt(3.) / 2 * parameter.fN * (fL2 - fM2) * parameter.fVpdsc + parameter.fN * (fL2 - fM2) * parameter.fVpdpc;
	parameter.fVd4astc = sqrt(3.) / 2 * (fL2 - fM2) * parameter.fVstardsc;
	parameter.fVd4ad1c = (3. / 2) * fLM * (fL2 - fM2) * parameter.fVddsa + 2 * fLM * (fM2 - fL2) * parameter.fVddpa + (1. / 2) * fLM * (fL2 - fM2) * parameter.fVddda;
	parameter.fVd4ad2c = (3. / 2) * fMN * (fL2 - fM2) * parameter.fVddsa - fMN * (1 + 2 * (fL2 - fM2)) * parameter.fVddpa + fMN * (1 + (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
	parameter.fVd4ad3c = (3. / 2) * fLN * (fL2 - fM2) * parameter.fVddsa + fLN * (1 - 2 * (fL2 - fM2)) * parameter.fVddpa - fLN * (1 - (1. / 2) * (fL2 - fM2)) * parameter.fVddda;
	parameter.fVd4ad4c = (3. / 4) * (fL2 - fM2) * (fL2 - fM2) * parameter.fVddsa + (fL2 + fM2 - (fL2 - fM2) * (fL2 - fM2)) * parameter.fVddpa + (fN2 + (1. / 4) * (fL2 - fM2) * (fL2 - fM2)) * parameter.fVddda;
	parameter.fVd4ad5c = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpa + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVddda;

	//%Coupling with <d5a |
	parameter.fVd5asc = (fN2 - (fL2 + fM2) / 2) * parameter.fVsdsc;
	parameter.fVd5apxc = -parameter.fL * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc + sqrt(3.) * parameter.fL * fN2 * parameter.fVpdpc;
	parameter.fVd5apyc = -parameter.fM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc + sqrt(3.) * parameter.fM * fN2 * parameter.fVpdpc;
	parameter.fVd5apzc = -parameter.fN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVpdsc - sqrt(3.) * parameter.fN * (fL2 + fM2) * parameter.fVpdpc;
	parameter.fVd5astc = (fN2 - (fL2 + fM2) / 2) * parameter.fVstardsc;
	parameter.fVd5ad1c = sqrt(3.)  *fLM * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa - 2 * sqrt(3.) * fLM * fN2 * parameter.fVddpa + sqrt(3.) / 2 * fLM * (1 + fN2) * parameter.fVddda;
	parameter.fVd5ad2c = sqrt(3.) * fMN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fMN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fMN * (fL2 + fM2) * parameter.fVddda;
	parameter.fVd5ad3c = sqrt(3.) * fLN * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fLN * (fL2 + fM2 - fN2) * parameter.fVddpa - sqrt(3.) / 2 * fLN * (fL2 + fM2) * parameter.fVddda;
	parameter.fVd5ad4c = sqrt(3.) / 2 * (fL2 - fM2) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + sqrt(3.) * fN2 * (fM2 - fL2) * parameter.fVddpa + sqrt(3.) / 4 * (1 + fN2) * (fL2 - fM2) * parameter.fVddda;
	parameter.fVd5ad5c = (fN2 - (1. / 2) * (fL2 + fM2)) * (fN2 - (1. / 2) * (fL2 + fM2)) * parameter.fVddsa + 3 * fN2 * (fL2 + fM2) * parameter.fVddpa + (3. / 4) * (fL2 + fM2) * (fL2 + fM2) * parameter.fVddda;
	*/
}
