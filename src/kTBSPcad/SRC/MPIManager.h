/**
	@file		MPIManager.h
	@date		2014/8/25
	@author		Kyu Nam Cho(mystous@gmail.com)
	@brief		MPI Mangement class
*/
#pragma once

#include "MatrixOperation.h"
#include "LanczosMethod.h"
#include "TimeMeasurement.h"
#include "CommandFileParser.h"
#include <mpi.h>

/**
	@class		CMPIManager
	@date		2014/8/25
	@author		Kyu Nam Cho(mystous@gmail.com)
	@brief		MPI Mangement class
*/
class CMPIManager
{
	/**
		@struct COMPLEX_NUMBER
		@brief Complex number
	*/
	typedef struct{
		double		fReal;
		double		fImginary;
	} COMPLEX_NUMBER, *LPCOMPLEX_NUMBER;

public:
	CMPIManager(); ///< Constructor
	~CMPIManager(); ///< Destructor

	static bool 				InitLevel(int nMPILevel, int nFindingDegeneratedEVCount); ///< Init MPI Level, most low level is for multi node cacluation for Lanczos
	static bool					CheckDeflationNodeCount(int nNeedNodeCount); ///< Checking node counts fix to deflation group
	static void					SetMPIEnviroment(int nRank, int nTotalNode); ///< Set MPI Enviroment
	static void					LoadBlancing(int nElementCount); ///< Load blancing for MPI, This function for lanczos solving with geometric constrcution
	static int					GetCurrentLoadBalanceCount(int nLBIndex); ///< Get Current node's rank load balancing number
	static int					GetLoadBalanceCount(int nRank, int nLBIndex); ////< Get Load balncing count
	static int					GetCurrentRank() { return m_nCurrentRank;}; ///< Get Current node's rank number
	static int					GetCurrentRank(MPI_Comm comm); ///< Get Current node's rank number
	static int					GetTotalNodeCount() { return m_nTotalNode; }; ///< Get Total node count
	static bool					IsRootRank(); ///< Check this node is root rank?
	static bool					IsRootRank(MPI_Comm comm); ///< Check this node is root rank in 'comm' MPI_Comm
	static bool					IsInMPIRoutine(){ return m_bStartMPI; }; ///< Check this processing running on MPI Enviorment
	static void					BroadcastVector(CMatrixOperation::CVector *pVector); ///< Broadcast vector to sub rank
	static void					BroadcastBool(bool *boolValue, int nRootRank = 0); ///< Broadcst boolean value
	static void					BroadcastDouble(double *pValue, unsigned int nSize, int nRootRank = 0, MPI_Comm comm = MPI_COMM_NULL); ///< Broadcst boolean value
	static void					BroadcastInt(int *pValue, unsigned int nSize, int nRootRank = 0, MPI_Comm comm = MPI_COMM_NULL); ///< Broadcst boolean value
	static void					BroadcastLanczosResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, int nIterationCount); ///< Broadcast Lanczos result
	static void					MergeVector(CMatrixOperation::CVector *pVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, int nLBIndex); ///< Merge vector to sub rank
	static void					MergeVector(CMatrixOperation::CVector *pVector, unsigned int nMergeSize, int nLBIndex); ///< Merge vector to sub rank
	static void					MergeVectorOptimal(CMatrixOperation::CVector *pSrcVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, double fFirstIndex, int nLBIndex); ///< Merge vector to sub rank, operated without vector class member function call
	static void 				MergeVectorEx_Optimal(CMatrixOperation::CVector *pVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, double fFirstIndex, unsigned int nSizeFromPrevRank, unsigned int nSizeFromNextRank, unsigned int nSizetoPrevRank, unsigned int nSizetoNextRank, unsigned int *mPos, int nLBIndex); ///< Merge vector for 1 layer exchanging
	static void					AllReduceComlex(CComplex *pNumber, CTimeMeasurement::MEASUREMENT_INDEX INDEX = CTimeMeasurement::COMM); ///< Do all reduce function with CKNComplex
	static double				AllReduceDouble(double fNumber); ///< Do all reduce function with CKNComplex
	static int					GetRootRank(){ return 0;}; ///< Get Root rank
	static void					FinalizeManager(); ///< Release all memory
	static int					InitCommunicationBufferMetric(); ///< Initializing MPI Communication buffer for MVMul 
	static void					SendDoubleBufferSync(int nTargetRank, double *pBuffer, int nSize, MPI_Request *req, MPI_Comm commWorld = MPI_COMM_NULL); ///< Sending buffer for double data array with sync
	static void					WaitSendDoubleBufferSync(MPI_Request *req); ///< Waiting sending double buffer sync function
	static void					ReceiveDoubleBufferSync(int nSourceRank, double *pBuffer, int nSize, MPI_Request *req, MPI_Comm commWorld = MPI_COMM_NULL); ///< Receivinging buffer for double data array with sync
	static void					WaitReceiveDoubleBufferAsync(MPI_Request *req); ///< Waiting recevinging double buffer sync function
	static MPI_Comm				GetMPIComm(){ return m_mpiCommIndex; }; ///< Get MPI_Comm
	static bool					IsMultiLevelMPI(){ return m_bMultiLevel; }; ///< Is Multilevel MPI Setting
	static void					BarrierAllComm(); ///< Barrier MPI_COMM_WORLD
	static void					Barrier(){ MPI_Barrier(m_mpiCommIndex); }; ///< Barrier current deflation group
	static bool					IsLanczosComputeRoot(){ return IsRootRank(m_mpiCommIndex);}; ///< Checking is root rank of Lanczos computation
	static bool					IsDeflationRoot(){ return IsRootRank(m_deflationComm); }; ///< Checking is root rank of Deflation computation
	static int*					GetEigenvalueCountFromDeflationGroup(int nDeflationGroupCount, int nLocalEVCount); ///< Collecting total eigenvalue count from All deflation group
	static void					GatherVDouble(int nSourceCount, double *pReceiveBuffer, int *pSourceCount, double *pSendBuffer, int nSendCount, MPI_Comm comm = MPI_COMM_NULL); ///< GatherV for double wrapping function
	static void					GatherVInt(int nSourceCount, int *pReceiveBuffer, int *pSourceCount, int *pSendBuffer, int nSendCount, MPI_Comm comm = MPI_COMM_NULL); ///< GahterV for int wrapping function
	static void					GatherEVFromDeflationGroup(int nSourceCount, double *pReceiveBuffer, int *pSourceCount, double *pSendBuffer, int nSendCount){ GatherVDouble(nSourceCount, pReceiveBuffer, pSourceCount, pSendBuffer, nSendCount, m_deflationComm); }; ///< Gather eigenvalue from deflation group
	static void					GatherEVIterationFromDeflationGroup(int nSourceCount, int *pReceiveBuffer, int *pSourceCount, int *pSendBuffer, int nSendCount){ GatherVInt(nSourceCount, pReceiveBuffer, pSourceCount, pSendBuffer, nSendCount, m_deflationComm); }; ///< Gather eigenvalue finding iteration number from deflation group
	static void					ExchangeCommand(double *pfCommand, MPI_Comm comm); ///< Exchanging command between MPI_Comm
	static MPI_Comm				GetLanczosComputComm(){ return m_mpiCommIndex; }; ///< Getting Lanczos computing group MPI_Comm
	static MPI_Comm				GetDeflationComm(){ return m_deflationComm; }; ///< Getting Deflation computing group MPI_Comm
	static void					SendVectorSync(int nTargetRank, CMatrixOperation::CVector *pVector, int nSize, MPI_Request *req, MPI_Comm commWorld = MPI_COMM_NULL); ///< Sending Vector with sync
	static void					ReceiveVectorSync(int nSourceRank, CMatrixOperation::CVector *pVector, int nSize, MPI_Request *req, MPI_Comm commWorld = MPI_COMM_NULL); ///< Receiving Vector with sync
	static unsigned int			GetLanczosGroupIndex(){ return m_nLanczosGroupIndex; }; ///< Getting Lanczos group index
	static bool 				InitMPIEnv(bool &bMPI, CCommandFileParser::LPINPUT_CMD_PARAM lpParam); ///< Initialization of MPI environment
	static void					SetPhiTid(int *tid);	

private:
	static int					m_nCurrentRank; ///< MPI Rank
	static int					m_nCommWorldRank; ///< MPI Rank before split
	static int					m_nTotalNode; ///< Total node count
	static bool					m_bStartMPI; ///< MPI_Init call or not
	static std::vector<int*>	m_vectLoadBalance; ///< Load blancing for MPI Communication
	static LPCOMPLEX_NUMBER		m_pCommBuffer; ///< Data buffer for MPI Communication
	static LPCOMPLEX_NUMBER		m_pConvertingBuffer; ///< Data buffer for Vector converting
	static std::vector<int*>	m_vectRecvCount; ///< Reciving count variable for MPI comminication
	static std::vector<int*>	m_vectSendCount; ///< Sending count variable for MPI comminication
	static int					*m_pBankInfo; ///< After MPI Split bank infomation
	static std::vector<int*>	m_vectDispls; ///< Displ for MPI comminication
	static MPI_Request			m_SendDoubleAsyncRequest; ///< Request for sending double 
	static MPI_Request			m_ReceiveDoubleAsyncRequest; ///< Request for receving double 
	static unsigned int			m_nMPILevel;  ///< MPI Level
	static bool					m_bNeedPostOperation[10]; ///< MPI Level 
	static MPI_Comm				m_mpiCommIndex; ///< Lanczos Method MPI_Comm
	static MPI_Comm				m_deflationComm; ///< Deflation computing MPI_Comm
	static MPI_Group			m_lanczosGroup; ///< MPI Group for Lanczos computation
	static MPI_Group			m_deflationGroup; ///< MPI Group for Deflation computation
	static unsigned int			m_nLanczosGroupIndex; ///< MPI Group index for Lanczos group
	static bool					m_bMultiLevel; ///< Flag for Multilevel MPI group
	static int					m_nLBCount;
};
