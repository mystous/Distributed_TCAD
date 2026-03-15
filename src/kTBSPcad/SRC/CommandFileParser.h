/**
	@file		CommandFileParser.h
	@date		2014/9/30
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class for parsing input command file
*/
#pragma once

#include "Global.h"
/**
	@class		CCommandFileParser
	@date		2014/9/30
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		This class for parsing input command file
*/
class CCommandFileParser
{
public:
	CCommandFileParser();
	~CCommandFileParser();

	/**
		@struct INPUT_CMD_PARAM
		@brief Structure for save input command file parsing result 
	*/
	typedef struct{
		double				fUnitcellLength[3]; ///< Unitcell length x, y, z direction
		double				fDirection[3]; ///< Direction x, y, z
		int					nDirectionSingle; ///< Direction xyz
		bool				bNeedRotate; ///< Calculation parameter that need to apply rotation matrix
		bool				bConsiderBoundaryCondition[3]; ///< Considering bondary condition or not x, y, z direction
		int					nSubDomainNumber; ///< Numbers of Subdomain, except main domain
		double				fShapeLength[NMAXDOMAIN][3]; ///< Shap length x, y, z, direction
		double				fOrigin[NMAXDOMAIN][3]; ///< Coordinator original coordinate
		double				fevMin; ///< Eigen value minimun value boundary
		double				fevMax; ///< Eigen value maximun value boundary
		double				fConvergeceCriteria; ///< Eigen value convergence criteria
		int					nLanczosIterationCount; ///< A counts of lanczos interation
		int					nCheckEigenvalueInterval; ///< A interval for checking T matrix eigenvlaue
		int					nFindingEigenValueCount; ///< Eigen value count for want to find
		unsigned int		nFindingDegeneratedEVCount; ///< Degenerated eigenvalue count for want to find
///<Added by jhkang>
        bool                bConsiderNeumannBoundaryCondition[3]; ///<Neumann bc in xyz direction
        double              fCGConvergenceCriteria; ///< CG convergence criteria
        int                 nCGIterationCount; ///< A counts of conjugate gradient interation
        int                 nCheckCGInterval; ///< A interval for checking CG
        double              fContactOrigin[NMAXCONTACT][3]; ///< For contact
        double              fContactLength[NMAXCONTACT][3]; ///< For contact
		char				szContactMaterial[NMAXCONTACT][1024]; ///< Contact Material type
		char				szContactShape[NMAXCONTACT][1024]; ///< Contact Shape
		int					nContactShape[NMAXCONTACT]; ///< Contact Shape
		double				fContactBias[NMAXCONTACT]; ///< Contact bias
        int                 nContactNumber;
        bool                bSaveContactBiasVector; ///<Save contact bias vector or not
        bool                bSaveWaveVector; ///<Save wave vector or not
        bool                bMappingZBtoCB;
///<Added by jhkang end>
		bool				bDoSelectiveReorthogonalization; ///< Option for doing selective reorthogonalization or not
		bool				bCalculateEigenVectors; ///< Option for doing calculating eigen vectors or not
		bool				bCalculateWaveFunction; ///< Option for doing calculating wave function or not
		bool				bUsingCubeModel; ///< Option for using cube model or not
		char				szDataFileName[1024]; ///< Hamiltonian data file name only for calculating eigen value from file
		int					nMatrixDemension; ///< Hamiltonian matrix demension
		int					nMatrixNonzeroElementCount; ///< Non zero count in Hamiltonian matrix only for calculating eigen value from file
		bool				bSortBeforeCSRBuilding; ///< When solve lanczos without geometric building, determine sorting data before building CSR
		char				szDomainMat[NMAXDOMAIN][1024]; ///< Material type
		char				szShape[NMAXDOMAIN][1024]; ///< Geometric Shape
		int					nShape[NMAXDOMAIN]; ///< Geometric Shape
		char				szStructureType[1024]; ///< Structure type
		double				fKPoints; ///< K point count
		double				fKValueInit[3]; ///< Init k point value
		double				fKValueFinal[3]; ///< Final k point value
		bool				bSaveMapFile; ///< Save atom map or not
		bool				bSaveHamiltonian; ///< Save Hamiltonian matrix or not
		double				fDegree[2]; ///< Rotation degree, this variable isn't input by command file. It is calculated by module
		unsigned int		nBandSize; ///< Band basis size
		unsigned int		nMPILevel; ///< MPI Grouping level
		double				load_in_MIC;
	} INPUT_CMD_PARAM, *LPINPUT_CMD_PARAM;

	static LPINPUT_CMD_PARAM ParsingInputCommand(char *pszInputCommnadFileName); ///< Parsing Commaind file

private:
	static void GetValueAfterEqualString(char *pszOption, char *pszValue); ///< Extracting string after equal charater postion
	static void SetOptionParam(LPINPUT_CMD_PARAM lpParam, char *pszOption, int nHash, int nOptIndex); ///< Setting option variable
	static void TrimString(char *pszBuffer); ///< Trim string using white spapce including ' '
	static void TrimStringEx(char *pszBuffer); ///< Trim string using white spapce not including ' '
	static void TrimSpaceEdge(char *pszBuffer); ///< Trim space both side of string
	static void ExtractParam(char *pszBuffer, double *pParam, int nParamSize); ///< Extracing paramter in string
	static void InitData(LPINPUT_CMD_PARAM lpParam); ///< Initialize some default parameter
	static unsigned int ExtractOptionIndex(char *pszBuffer, int nHash, int nOptIndex); ///< Get Number of Index. ex) Geometry_Origin(1)=[ 0 0 0 ], -> Get '1' from option string
};

