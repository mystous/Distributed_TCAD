/**
	@file		Global.h
	@date		20/Jun/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Common definition for Solver
	@remark		All source code best view with tab size: 4
*/
#pragma once

///< Macro for exception throw than exit program
#define THROW_END_EXIT(EXCEPTION_NAME)	\
	throw EXCEPTION_NAME;				\
	return

///< Macro for memory free and assign null value
#define FREE_MEM(pointer)\
if (NULL != pointer)\
	{\
	free(pointer); \
	pointer = NULL; \
	}

///< Macro for memory allocation and assign null value
#define ALLOC_WITH_NULL_INIT(pointer, data_type, data_size)\
	pointer = NULL;\
	pointer = (data_type*)malloc(sizeof(data_type)*data_size);\
	if (NULL == pointer)\
	return bRtn

#define SHOW_SIMPLE_MSG(message)\
if (CMPIManager::IsRootRank())\
	CUtility::ShowMsg(message);


#define DO_NOT_CONVERGENCE_CHECKING			999999999 ///< Convergernece checking option default value
#define MECHINE_ERROR						0.0000000000000002 ///< Machine Error 2e-16
#define GENERAL_TOLERANCE					1e-8 ///< General tolerance definition
#define TOLERANE_M_10_9						1e-9 ///< 10^-9
#define SELECTIVE_GENERAL_TOLERANCE			1e-12 ///< General tolerance definition for selective reorthogonalization
#define DO_ORTHGONAL_TOLERANCE				1e-2

#define ATOM_DEFAULT_INDEX					-1 ///< Atom index default value that empty atom instance
#define ATOM_CONTACT_INDEX					-2 ///< Atom index default value that contact atom instance
#define ORBITALS							10 ///< At Hamiltonian matrix one atom inserted 10 * 10

#define DEGENERATED_INDEX					-1

#ifdef _WIN32
#define NOMINMAX							///< For window min, max redefinition
#endif //_WIN32

const unsigned long							ERROR_MALLOC = 9999; ///< Error code that means error occur during memory allocation
const unsigned long							ERROR_OUT_OF_RANGE = 9998; ///< Error code that means during access vector or matrix input index out of range
const unsigned long							ERROR_WRONG_ORDER_OPERATION = 9997; ///< Error code that means during operation between vector & vector, matrix & vector order don't match

#define UNITCELL_WRITING_BLOCK_SIZE			8 ///< When serialize or deserialize how many data block converting

#define GEO_OUTPUT_FILE_NAME				"GeometricConstructionResult" ///< Atom map save file name

#define CALCULATION_SUCCESS					0 ///< Return code at main loop, every steps completed
#define CAN_NOT_ALLOC_RANK					1 ///< Return code at main loop, there is fail assign unit cell to MPI ranks
#define CAN_NOT_LOAD_METERIAL_PARAM			2 ///< Return code at main loop, there is no material param information file
#define CAN_NOT_LOAD_DIRECTION_INFO			3 ///< Return code at main loop, there is no direction information for initial configuration file
#define CAN_NOT_FIND_COMMAND_FILE			4 ///< Return code at main loop, there is no command file for option
#define NEED_TO_ADJUST_MPI_CONFIG			5 ///< Return code at main loop, there is need to adjusting mpi level and mpi node count
#define CAN_MAPPING_ZB_TO_CB				6 ///< Return code at main loop, there is no mapping between zb and cb

#define PI_VALUE							3.141592653589793238462643383279502884197169399375105820974944592307816406286 ///< Pi definition
#define Qo                                  1.602189e-19
#define EPSILON0                            8.854187817e-12
#define NM                                  1.0e-9

#define THETA_DEGREE						0
#define PHI_DEGREE							1

#define ZB									"zb"
#define CUBIC								"cubic"

#define NMAXDOMAIN							10 ///< For multi material
#define NMAXCONTACT                         10 ///< For contact bias
#define MAX_NEIGHBOR						10

#define BOX_SHAPE							1
#define CYLINDER_SHAPE						2

#define BOX_CONTACT							1
#define CIRCLE_CONTACT						2

/**
	@brief Command for Deflation Lanczos
*/
#define EXIT_MPI_WAIT						0
#define CHECK_EV_ORTH						1
#define DO_ORTHGONAL						2
#define SEND_BACK_EV						3
#define NOT_SEND_BACK_EV					4
#define SEND_EV_TO_MASTER					5
#define CHECK_EV_ORTH_SIMPLE				6

#define COMMAND_SIZE						4


enum AXIS_DEFINE { _X = 0, _Y, _Z }; ///< Length axis
enum MATERIAL_INDEX { ATOM_NUM_BASE = 0, Si = 1, Ga = 2, As = 4, GaAs = 6, In = 8, InAs = 12, Oxide = 16 }; ///< Atom material type, Single material index should be 2^n. Multi material index should be a | b
#define MATERIAL_COUNT	4

