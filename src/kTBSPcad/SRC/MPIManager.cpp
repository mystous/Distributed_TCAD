/**
	@file		MPIManager.cpp
	@date		2014/8/25
	@author		Kyu Nam Cho(mystous@gmail.com)
	@brief		MPI Mangement class
*/
#include "stdafx.h"
#include "Global.h"
#include "MPIManager.h"
#include "Utility.h"
#include "TimeMeasurement.h"
#include <math.h>
#include <string.h>
#include <algorithm>

int CMPIManager::m_nCurrentRank = 0; ///< MPI Rank
int CMPIManager::m_nCommWorldRank = 0;
int CMPIManager::m_nTotalNode = 1; ///< Total node count
bool CMPIManager::m_bStartMPI = false; ///< MPI_Init call or not
//int *CMPIManager::m_pLoadBalance = NULL;; ///< Load blancing for MPI Communication
std::vector<int*> CMPIManager::m_vectLoadBalance;
CMPIManager::LPCOMPLEX_NUMBER CMPIManager::m_pCommBuffer = NULL; ///< Data buffer for MPI Communication
CMPIManager::LPCOMPLEX_NUMBER CMPIManager::m_pConvertingBuffer = NULL; ///< Data buffer for Vector converting
std::vector<int*> CMPIManager::m_vectRecvCount; ///< Reciving count variable for MPI comminication
std::vector<int*> CMPIManager::m_vectSendCount; ///< Sending count variable for MPI comminication
int*  CMPIManager::m_pBankInfo = NULL;
std::vector<int*> CMPIManager::m_vectDispls; ///< Displ for MPI comminication
MPI_Request CMPIManager::m_SendDoubleAsyncRequest = MPI_REQUEST_NULL; ///< Request for sending double 
MPI_Request CMPIManager::m_ReceiveDoubleAsyncRequest = MPI_REQUEST_NULL; ///< Request for receving double 
unsigned int CMPIManager::m_nMPILevel = 1; ///< MPI Level
bool CMPIManager::m_bNeedPostOperation[10] = { false, false, false, false, false, false, false, false, false, false };
MPI_Comm CMPIManager::m_mpiCommIndex = MPI_COMM_WORLD;
MPI_Comm CMPIManager::m_deflationComm = MPI_COMM_NULL;
MPI_Group CMPIManager::m_lanczosGroup = MPI_GROUP_EMPTY;
MPI_Group CMPIManager::m_deflationGroup = MPI_GROUP_EMPTY;
bool CMPIManager::m_bMultiLevel = false;
unsigned int CMPIManager::m_nLanczosGroupIndex = 0;
int	CMPIManager::m_nLBCount = 0;

CMPIManager::CMPIManager()
{
	
}

CMPIManager::~CMPIManager()
{
}

/**
	@param nMPILevel: MPI level count
	@param nFindingDegeneratedEVCount: Deflation group count
	@return Spliting MPI Group success or not
*/
bool CMPIManager::InitLevel(int nMPILevel, int nFindingDegeneratedEVCount)
{
	bool				bRtn = true;
	int					nNeedNodeCount = 1;
	int					world_size, rank;
	int					nPerGroupNode;
	int					nLanczosGroupIndex;
	int					*pNewGroupRank = NULL;
	unsigned int		i;
	MPI_Group			commWorldGroup;


	if( 1 == nMPILevel )
	{
		m_mpiCommIndex = MPI_COMM_WORLD;
		return bRtn;
	}

	if( nFindingDegeneratedEVCount > 1 )
	{
		m_bNeedPostOperation[1] = true;
		nNeedNodeCount *= nFindingDegeneratedEVCount;
		nMPILevel--;
	}

	///< This part is checking multi level possibility. If  0 != nTotalNode % lv 2 * lv 3 * lv 4 ...., exit program with message for adjust mpi node count
	if( nMPILevel == 1 )
	{
		bRtn = CheckDeflationNodeCount(nNeedNodeCount);
		if( !bRtn )
			return bRtn;
	}
	
	m_nCommWorldRank = GetCurrentRank();
	nPerGroupNode = GetTotalNodeCount() / nNeedNodeCount;
	nLanczosGroupIndex = GetCurrentRank() / nPerGroupNode;
	pNewGroupRank  = (int*)malloc(sizeof(int)*nPerGroupNode);

	///< First make group for lanczos method
	for( i = 0; i < nPerGroupNode ; ++i)
		pNewGroupRank [i] = nLanczosGroupIndex * nPerGroupNode + i;

	MPI_Comm_group(MPI_COMM_WORLD,&commWorldGroup);
	MPI_Group_incl(commWorldGroup,nPerGroupNode,pNewGroupRank ,&m_lanczosGroup);
	MPI_Comm_create(MPI_COMM_WORLD,m_lanczosGroup,&m_mpiCommIndex);
	MPI_Comm_size(m_mpiCommIndex, &world_size);
	MPI_Comm_rank(m_mpiCommIndex, &rank);
	SetMPIEnviroment(rank, world_size);
	m_nLanczosGroupIndex = nLanczosGroupIndex;

	///< Second make group for deflation lanczos - vertical connected group
	pNewGroupRank  = (int*)realloc(pNewGroupRank , sizeof(int)*nFindingDegeneratedEVCount);
	for( i = 0; i < nFindingDegeneratedEVCount ; ++i)
		pNewGroupRank [i] = i * nPerGroupNode + GetCurrentRank();

	MPI_Comm_group(MPI_COMM_WORLD,&commWorldGroup);
	MPI_Group_incl(commWorldGroup,nFindingDegeneratedEVCount,pNewGroupRank ,&m_deflationGroup);
	MPI_Comm_create(MPI_COMM_WORLD,m_deflationGroup,&m_deflationComm);
	MPI_Comm_rank(m_deflationComm, &rank);
	MPI_Comm_size(m_mpiCommIndex, &world_size);

	m_bMultiLevel = true;

	FREE_MEM(pNewGroupRank );

	if (false == CMPIManager::IsDeflationRoot() || false == CMPIManager::IsLanczosComputeRoot())
		CUtility::SetShow(false);

	bRtn = true;
	return bRtn;
}

/**
	@param nNeedNodeCount: Deflation group count
	@return Can make defaltion group or not
*/
bool CMPIManager::CheckDeflationNodeCount(int nNeedNodeCount)
{
	if( 0 == m_nTotalNode % nNeedNodeCount )
		return true;
	else
		return false;
}

/**
	@param nRank: Current rank index
	@param nTotalNode: Total rank count
*/
void CMPIManager::SetMPIEnviroment(int nRank, int nTotalNode)
{
	m_nCurrentRank = nRank;
	m_nTotalNode = nTotalNode;
	m_bStartMPI = true;
}

/**
	@param nElementCount: Load balancing count
	@remark This function for lanczos solving with geometric constrcution
*/
void CMPIManager::LoadBlancing(int nElementCount)
{
	int				*pLoadBalance = (int *)malloc(sizeof(int)*(m_nTotalNode)); // For communication size

	m_vectLoadBalance.push_back(pLoadBalance);

#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	MPI_Allgather(&nElementCount, 1, MPI_INTEGER, m_vectLoadBalance[m_nLBCount], 1, MPI_INTEGER, m_mpiCommIndex);
}

/**
	@param nRank: Target rank index
*/
int CMPIManager::GetLoadBalanceCount(int nRank, int nLBIndex)
{
#ifdef DISABLE_MPI_ROUTINE
	return 0;
#endif
	if (nRank > m_nTotalNode)
		return 0;

	return m_vectLoadBalance[nLBIndex][nRank];
}

/**
	@return Root rank or not
*/
bool CMPIManager::IsRootRank()
{
	bool			bRtn = true;

#ifdef DISABLE_MPI_ROUTINE
	return bRtn; ///< If processing doesn't running on MPI enviroment this is only one process so it is root
#endif

	if (0 == GetCurrentRank())
		return bRtn;

	bRtn = false;
	return bRtn;
}

/**
	@param comm: MPI_Comm
	@return Root rank or not in 'comm' MPI_Comm
*/
bool CMPIManager::IsRootRank(MPI_Comm comm)
{
	if (MPI_COMM_NULL == comm)
		return true;

	if( 0 == GetCurrentRank(comm) )
		return true;
	else
		return false;
}

/**
	@param comm: MPI_Comm
	@return Current rank in 'comm' MPI_Comm
*/
int CMPIManager::GetCurrentRank(MPI_Comm comm)
{
	int				rank;

	MPI_Comm_rank(comm, &rank);
	return rank;
}

/**
	@param pVector: Vector for want to broadcast
	@remark This function currently not used 2/Feb/2015
*/
void CMPIManager::BroadcastVector(CMatrixOperation::CVector *pVector)
{
#ifdef DISABLE_MPI_ROUTINE
	if (!IsInMPIRoutine())
		return;
#endif
}

/**
	@param pVector: Vector for sharing
	@param [out] pResultVector: Vector for saving merging result
	@param nMergeSize: Vector size that after mergsing 
*/
void CMPIManager::MergeVector(CMatrixOperation::CVector *pVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, int nLBIndex)
{
	LPCOMPLEX_NUMBER	lpSendBuffer = NULL;
	unsigned int		i;

#ifdef DISABLE_MPI_ROUTINE
	return;
#endif


	double					*pBuffer = (double*)malloc(sizeof(double)*nMergeSize);
	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	MPI_Allgatherv(pVector->m_vectValueRealBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pBuffer, m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
	
	for (i = 0; i < nMergeSize; i++)
		pResultVector->m_vectValueRealBuffer[i] = pBuffer[i];

	MPI_Allgatherv(pVector->m_vectValueImaginaryBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pBuffer, m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
	
	for (i = 0; i < nMergeSize; i++)
		pResultVector->m_vectValueImaginaryBuffer[i] = pBuffer[i];

	FREE_MEM(pBuffer);

	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);

}

/**
	@param [in, out] pVector: Vector for sharing and merging
	@param nMergeSize: Vector size that after mergsing
*/
void CMPIManager::MergeVector(CMatrixOperation::CVector *pVector, unsigned int nMergeSize, int nLBIndex)
{
	LPCOMPLEX_NUMBER	lpSendBuffer = NULL;
	unsigned int		i;

#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	/// <Modified by jhkang, previous version has an error>
	double                  *pRealBuffer = (double*)malloc(sizeof(double)*nMergeSize);
	double                  *pImagBuffer = (double*)malloc(sizeof(double)*nMergeSize);

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);

	MPI_Allgatherv(pVector->m_vectValueRealBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pRealBuffer, m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, MPI_COMM_WORLD);
	MPI_Allgatherv(pVector->m_vectValueImaginaryBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pImagBuffer, m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, MPI_COMM_WORLD);

	pVector->SetSize(nMergeSize);

	for (i = 0; i < nMergeSize; i++)
	{
		pVector->m_vectValueRealBuffer[i] = pRealBuffer[i];
		pVector->m_vectValueImaginaryBuffer[i] = pImagBuffer[i];
	}
	FREE_MEM(pRealBuffer);
	FREE_MEM(pImagBuffer);

	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);
	/// <Modified by jhkang end>
}

/**
	@param pSrcVector: Vector for sharing
	@param [out] pResultVector: Vector for saving merging result
	@param nMergeSize: Vector size that after mergsing
	@param fFirstIndex: First index for local vector index
	@param nSizeFromPrevRank: Exchanging size from previous node
	@param nSizeFromNextRank: Exchanging size from next node
	@param nSizetoPrevRank: Exchanging size to previous node
	@param nSizetoNextRank: Exchanging size to next node
	@param mPos: Previous, local, next node start index
*/
void CMPIManager::MergeVectorEx_Optimal(CMatrixOperation::CVector *pSrcVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, double fFirstIndex, unsigned int nSizeFromPrevRank, unsigned int nSizeFromNextRank, unsigned int nSizetoPrevRank, unsigned int nSizetoNextRank, unsigned int *mPos, int nLBIndex)
{
	if (m_nTotalNode <= 3)
	{
		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
		MPI_Allgatherv(pSrcVector->m_vectValueRealBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE, pResultVector->m_vectValueRealBuffer.data(), m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
		MPI_Allgatherv(pSrcVector->m_vectValueImaginaryBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE, pResultVector->m_vectValueImaginaryBuffer.data(), m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);
		mPos[0] = -1; mPos[1] = -1; mPos[2] = -1;
	}
	else
	{
		long long		fCurrentRankPos = fFirstIndex;
		int			nPrevRank = (m_nCurrentRank - 1 + m_nTotalNode) % m_nTotalNode;
		int			nNextRank = (m_nCurrentRank + 1) % m_nTotalNode;
		long long		fPrevRankPos = -1, fNextRankPos = -1;
		double			*pSendBuffer = NULL, *pRecvBuffer = NULL;
		MPI_Request		req[2];
		MPI_Status		status[2];

		if (0 == m_nCurrentRank)
			fPrevRankPos = nMergeSize - nSizeFromPrevRank;
		else
			fPrevRankPos = fFirstIndex - nSizeFromPrevRank;

		if (m_nCurrentRank == m_nTotalNode - 1)
			fNextRankPos = 0;
		else
			fNextRankPos = fFirstIndex + GetLoadBalanceCount(m_nCurrentRank, nLBIndex);

		mPos[0] = (unsigned int)fPrevRankPos; mPos[1] = (unsigned int)fCurrentRankPos; mPos[2] = (unsigned int)fNextRankPos;

		//printf("Rank %d: myload=%d, nSizeFromPrevRank=%d, nSizeFromNextRank=%d, nSizetoPrevRank=%d, nSizetoNextRank=%d, fPrevRankPos=%d, fNextRankPos=%d\n", m_nCurrentRank, GetLoadBalanceCount(m_nCurrentRank), nSizeFromPrevRank, nSizeFromNextRank, nSizetoPrevRank, nSizetoNextRank, fPrevRankPos, fNextRankPos); 

		pSendBuffer = pSrcVector->m_vectValueRealBuffer.data();
		pRecvBuffer = pResultVector->m_vectValueRealBuffer.data();

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
		MPI_Irecv(pRecvBuffer + fPrevRankPos, nSizeFromPrevRank, MPI_DOUBLE, nPrevRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer + GetLoadBalanceCount(m_nCurrentRank, nLBIndex) - nSizetoNextRank, nSizetoNextRank, MPI_DOUBLE, nNextRank, nNextRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);

		MPI_Irecv(pRecvBuffer + fNextRankPos, nSizeFromNextRank, MPI_DOUBLE, nNextRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer, nSizetoPrevRank, MPI_DOUBLE, nPrevRank, nPrevRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);

		pSendBuffer = pSrcVector->m_vectValueImaginaryBuffer.data();
		pRecvBuffer = pResultVector->m_vectValueImaginaryBuffer.data();

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
		MPI_Irecv(pRecvBuffer + fPrevRankPos, nSizeFromPrevRank, MPI_DOUBLE, nPrevRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer + GetLoadBalanceCount(m_nCurrentRank, nLBIndex) - nSizetoNextRank, nSizetoNextRank, MPI_DOUBLE, nNextRank, nNextRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);

		MPI_Irecv(pRecvBuffer + fNextRankPos, nSizeFromNextRank, MPI_DOUBLE, nNextRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer, nSizetoPrevRank, MPI_DOUBLE, nPrevRank, nPrevRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);

		memcpy(pResultVector->m_vectValueRealBuffer.data() + (long long)fFirstIndex, pSrcVector->m_vectValueRealBuffer.data(), GetLoadBalanceCount(m_nCurrentRank, nLBIndex) * sizeof(double));
		memcpy(pResultVector->m_vectValueImaginaryBuffer.data() + (long long)fFirstIndex, pSrcVector->m_vectValueImaginaryBuffer.data(), GetLoadBalanceCount(m_nCurrentRank, nLBIndex) * sizeof(double));

	}
}

/**
	@param pSrcVector: Vector for sharing
	@param [out] pResultVector: Vector for saving merging result
	@param nMergeSize: Vector size that after mergsing
	@param fFirstIndex: First index for local vector index
*/
void CMPIManager::MergeVectorOptimal(CMatrixOperation::CVector *pSrcVector, CMatrixOperation::CVector *pResultVector, unsigned int nMergeSize, double fFirstIndex, int nLBIndex)
{
	if( m_nTotalNode <= 3 )
	{
		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
	MPI_Allgatherv(pSrcVector->m_vectValueRealBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pResultVector->m_vectValueRealBuffer.data(), m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
	MPI_Allgatherv(pSrcVector->m_vectValueImaginaryBuffer.data(), GetCurrentLoadBalanceCount(nLBIndex), MPI_DOUBLE,
		pResultVector->m_vectValueImaginaryBuffer.data(), m_vectRecvCount[nLBIndex], m_vectDispls[nLBIndex], MPI_DOUBLE, m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);
	}
	else
	{
		double			fCurrentRankPos = fFirstIndex;
		long long		fPrevRankPos = -1, fNextRankPos = -1;
		int				nPrevRank = (m_nCurrentRank-1+m_nTotalNode)%m_nTotalNode;
		int				nNextRank = (m_nCurrentRank+1)%m_nTotalNode;
		long long		nMax;
		double			*pSendBuffer = NULL, *pRecvBuffer = NULL;
		MPI_Request		req[2];
		MPI_Status		status[2];

		if( 0 == m_nCurrentRank )
			fPrevRankPos = nMergeSize - GetLoadBalanceCount(nPrevRank, nLBIndex);
		else
			fPrevRankPos = fFirstIndex - GetLoadBalanceCount(nPrevRank, nLBIndex);

		if (m_nCurrentRank == m_nTotalNode - 1)
			fNextRankPos = 0;
		else
			fNextRankPos = fCurrentRankPos + GetCurrentLoadBalanceCount(nLBIndex);

#ifdef _WIN32
			nMax = max(GetLoadBalanceCount(nPrevRank, nLBIndex), GetLoadBalanceCount(nNextRank, nLBIndex));
#else //_WIN32
			nMax = std::max(GetLoadBalanceCount(nPrevRank, nLBIndex), GetLoadBalanceCount(nNextRank, nLBIndex));
#endif//

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_MALLOC);
		pRecvBuffer = (double*)malloc(sizeof(double)*nMax*2);
		pSendBuffer = (double*)malloc(sizeof(double)*GetLoadBalanceCount(m_nCurrentRank, nLBIndex)*2);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_MALLOC);


		memcpy(pSendBuffer, pSrcVector->m_vectValueRealBuffer.data(), sizeof(double)*GetLoadBalanceCount(m_nCurrentRank, nLBIndex));
		memcpy(pSendBuffer+ GetLoadBalanceCount(m_nCurrentRank, nLBIndex), pSrcVector->m_vectValueImaginaryBuffer.data() , sizeof(double)*GetLoadBalanceCount(m_nCurrentRank, nLBIndex));

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
		MPI_Irecv(pRecvBuffer, 2 * GetLoadBalanceCount(nPrevRank, nLBIndex), MPI_DOUBLE, nPrevRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer, 2 * GetLoadBalanceCount(m_nCurrentRank, nLBIndex), MPI_DOUBLE, nNextRank, nNextRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);
		
		memcpy(pResultVector->m_vectValueRealBuffer.data() + fPrevRankPos, pRecvBuffer, GetLoadBalanceCount(nPrevRank, nLBIndex) * sizeof(double));
		memcpy(pResultVector->m_vectValueImaginaryBuffer.data() + fPrevRankPos, pRecvBuffer + GetLoadBalanceCount(nPrevRank, nLBIndex), GetLoadBalanceCount(nPrevRank, nLBIndex) * sizeof(double));

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_COMM);
		MPI_Irecv(pRecvBuffer, 2 * GetLoadBalanceCount(nNextRank, nLBIndex), MPI_DOUBLE, nNextRank, m_nCurrentRank, m_mpiCommIndex, &req[0]);
		MPI_Isend(pSendBuffer, 2 * GetLoadBalanceCount(m_nCurrentRank, nLBIndex), MPI_DOUBLE, nPrevRank, nPrevRank, m_mpiCommIndex, &req[1]);
		MPI_Waitall(2, req, status);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_COMM);
		memcpy(pResultVector->m_vectValueRealBuffer.data() + fNextRankPos, pRecvBuffer, GetLoadBalanceCount(nNextRank, nLBIndex) * sizeof(double));
		memcpy(pResultVector->m_vectValueImaginaryBuffer.data() + fNextRankPos, pRecvBuffer + GetLoadBalanceCount(nNextRank, nLBIndex), GetLoadBalanceCount(nNextRank, nLBIndex) * sizeof(double));

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MV_FREE_MEM);
		FREE_MEM(pRecvBuffer);
		FREE_MEM(pSendBuffer);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MV_FREE_MEM);
		
		memcpy(pResultVector->m_vectValueRealBuffer.data() + (long long)fFirstIndex, pSrcVector->m_vectValueRealBuffer.data(), GetLoadBalanceCount(m_nCurrentRank, nLBIndex) * sizeof(double));
		memcpy(pResultVector->m_vectValueImaginaryBuffer.data() + (long long)fFirstIndex, pSrcVector->m_vectValueImaginaryBuffer.data(), GetLoadBalanceCount(m_nCurrentRank, nLBIndex) * sizeof(double));
	}
}

/**
	@param boolValue: bool variable for want to broadcasting
	@param nRootRank: Root rank index
*/
void CMPIManager::BroadcastBool(bool *boolValue, int nRootRank)
{
#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	MPI_Bcast(boolValue, 1, MPI_C_BOOL, nRootRank, m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);
}

/**
	@param pValue: double data buffer for want to broadcasting
	@param nSize: Data buffer size
	@param nRootRank: Root rank index
*/
void CMPIManager::BroadcastDouble(double *pValue, unsigned int nSize, int nRootRank, MPI_Comm comm)
{
#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	if( MPI_COMM_NULL == comm )
		MPI_Bcast(pValue, nSize, MPI_DOUBLE, nRootRank, m_mpiCommIndex);
	else
		MPI_Bcast(pValue, nSize, MPI_DOUBLE, nRootRank, comm);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);
}

/**
	@param [in, out] pValue: Broadcasting variable
	@param nSize: Broadcasting variable size
	@param nRootRank: Root rank number
	@param comm: Broadcating MPI_Comm range
*/
void CMPIManager::BroadcastInt(int *pValue, unsigned int nSize, int nRootRank, MPI_Comm comm)
{
#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	if( MPI_COMM_NULL == comm )
		MPI_Bcast(pValue, nSize, MPI_INT, nRootRank, m_mpiCommIndex);
	else
		MPI_Bcast(pValue, nSize, MPI_INT, nRootRank, comm);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);
}

/**
	@param lpResult: Lanczos method result that want to boardcasting
	@param nIterationCount: Current iteration count
*/
void CMPIManager::BroadcastLanczosResult(CLanczosMethod::LPEIGENVALUE_RESULT lpResult, int nIterationCount)
{
	unsigned int		nCastData[4];
	unsigned int		i;

#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	if( IsRootRank() )
	{
		nCastData[0] = lpResult->nEigenValueCount;
		nCastData[1] = lpResult->nEigenValueCountForMemeory;
		nCastData[2] = lpResult->nMaxEigenValueFoundIteration;
		nCastData[3] = lpResult->nEigenVectorSize;
	}

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	MPI_Bcast(nCastData, 4, MPI_INT, GetRootRank(), m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);

	if( !IsRootRank() )
	{
		lpResult->nEigenValueCount = nCastData[0];
		lpResult->nEigenValueCountForMemeory = nCastData[1];
		lpResult->nMaxEigenValueFoundIteration = nCastData[2];
		lpResult->nEigenVectorSize = nCastData[3];

		CTimeMeasurement::MeasurementStart(CTimeMeasurement::MALLOC);
		lpResult->pEigenValueFoundIteration = (unsigned int*)malloc(sizeof(unsigned int)*lpResult->nEigenValueCount);
		lpResult->pEigenVectors = (double**)malloc(sizeof(double*)*lpResult->nEigenValueCount);
		for (i = 0; i < lpResult->nEigenValueCount; ++i)
			lpResult->pEigenVectors[i] = (double*)malloc(sizeof(double)*lpResult->nEigenVectorSize);
		CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MALLOC);
	}

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	MPI_Bcast(lpResult->pEigenValueFoundIteration, lpResult->nEigenValueCount, MPI_INT, GetRootRank(), m_mpiCommIndex);
	for (i = 0; i < lpResult->nEigenValueCount; ++i)
		MPI_Bcast(lpResult->pEigenVectors[i], lpResult->nEigenVectorSize, MPI_DOUBLE, GetRootRank(), m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);
}

/**
	@param pNumber: Variable that want to sum
	@param INDEX: Time measurement index
*/
void CMPIManager::AllReduceComlex(CComplex *pNumber, CTimeMeasurement::MEASUREMENT_INDEX INDEX)
{
#ifdef DISABLE_MPI_ROUTINE
	return;
#endif

	double			fSend[2], fRecv[2];

	fSend[0] = pNumber->GetRealNumber();
	fSend[1] = pNumber->GetImaginaryNumber();

	CTimeMeasurement::MeasurementStart(INDEX);
	MPI_Allreduce(fSend, fRecv, 2, MPI_DOUBLE, MPI_SUM, m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(INDEX);

	pNumber->SetComplexNumber(fRecv[0], fRecv[1]);
}

/**
	@param fNumber: Variable that want to sum
	@return Reducing result
*/
double CMPIManager::AllReduceDouble(double fNumber)
{
#ifdef DISABLE_MPI_ROUTINE
	return fNumber;
#endif

	double			fRecv;

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::COMM);
	MPI_Allreduce(&fNumber, &fRecv, 1, MPI_DOUBLE, MPI_SUM, m_mpiCommIndex);
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::COMM);

	return fRecv;
}

int CMPIManager::GetCurrentLoadBalanceCount(int nLBIndex)
{
#ifdef DISABLE_MPI_ROUTINE
	return 0;
#endif

	return m_vectLoadBalance[nLBIndex][m_nCurrentRank];
}

void CMPIManager::FinalizeManager()
{
	int				i, nSize;

	m_bStartMPI = false;
	m_nCurrentRank = 0;
	m_nTotalNode = 1;
	CTimeMeasurement::MeasurementStart(CTimeMeasurement::FREE_MEM);
	
	
	for( i = 0 ;i < m_nLBCount ; ++ i )
	{
		FREE_MEM(m_vectLoadBalance[i]);
		FREE_MEM(m_vectRecvCount[i]);
		FREE_MEM(m_vectSendCount[i]);
		FREE_MEM(m_vectDispls[i]);
	}
	m_vectLoadBalance.clear();
	m_vectRecvCount.clear();
	m_vectSendCount.clear();
	m_vectDispls.clear();

	FREE_MEM(m_pBankInfo);
	
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::FREE_MEM);
	if( MPI_GROUP_EMPTY != m_lanczosGroup )
		MPI_Group_free(&m_lanczosGroup);
	if( MPI_GROUP_EMPTY != m_deflationGroup )
		MPI_Group_free(&m_deflationGroup);
	if( MPI_COMM_NULL != m_mpiCommIndex && MPI_COMM_WORLD != m_mpiCommIndex)
		MPI_Comm_free(&m_mpiCommIndex);
	if( MPI_COMM_NULL != m_deflationComm )
		MPI_Comm_free(&m_deflationComm);
}

/**
	@param nMatrixSize: Matrix size that want to solving
*/
int CMPIManager::InitCommunicationBufferMetric()
{
	unsigned int				i;
	int							*pRecvCount = (int*)malloc(sizeof(int)*GetTotalNodeCount());
	int							*pSendCount = (int*)malloc(sizeof(int)*GetTotalNodeCount());
	int							*pDispls = (int*)malloc(sizeof(int)*GetTotalNodeCount());

	CTimeMeasurement::MeasurementStart(CTimeMeasurement::MALLOC);
	pDispls[0] = 0;
	pRecvCount[0] = GetLoadBalanceCount(0, m_nLBCount);
	for (i = 1; i < (unsigned int)GetTotalNodeCount(); i++)
	{
		pRecvCount[i] = GetLoadBalanceCount(i, m_nLBCount);
		pDispls[i] = pDispls[i - 1] + GetLoadBalanceCount(i - 1, m_nLBCount);
	}
	CTimeMeasurement::MeasurementEnd(CTimeMeasurement::MALLOC);

	m_vectRecvCount.push_back(pRecvCount);
	m_vectSendCount.push_back(pSendCount);
	m_vectDispls.push_back(pDispls);

	return m_nLBCount++;
}

/**
	@param nTargetRank: Target rank index
	@param pBuffer: Data buffer that want to send
	@param nSize: Data buffer size
	@param req: MPI request parameter
*/
void CMPIManager::SendDoubleBufferSync(int nTargetRank, double *pBuffer, int nSize, MPI_Request *req, MPI_Comm commWorld)
{
	int nRank = CMPIManager::GetCurrentRank();
	if( MPI_COMM_NULL == commWorld)
		//MPI_Send(pBuffer, nSize, MPI_DOUBLE, nTargetRank, 0, m_mpiCommIndex);
		MPI_Send(pBuffer, nSize, MPI_DOUBLE, nTargetRank, nTargetRank, m_mpiCommIndex);
	else
		if( MPI_SUCCESS != MPI_Send(pBuffer, nSize, MPI_DOUBLE, nTargetRank, nTargetRank, commWorld) )
		//if( MPI_SUCCESS != MPI_Send(pBuffer, nSize, MPI_DOUBLE, nTargetRank, 0, commWorld) )
			printf("Oh my god!\n");
}

/**
	@param req: MPI request parameter
*/
void CMPIManager::WaitSendDoubleBufferSync(MPI_Request *req)
{
	MPI_Status		status;

	MPI_Wait(&m_SendDoubleAsyncRequest, &status);
}

/**
	@param nSourceRank: Source rank index
	@param pBuffer: Data buffer that want to receive
	@param nSize: Data buffer size
	@param req: MPI request parameter
*/
void CMPIManager::ReceiveDoubleBufferSync(int nSourceRank, double *pBuffer, int nSize, MPI_Request *req, MPI_Comm commWorld)
{
	MPI_Status status;
	if( MPI_COMM_NULL == commWorld)
		//MPI_Recv(pBuffer, nSize, MPI_DOUBLE, nSourceRank, 0, m_mpiCommIndex, &status);
		MPI_Recv(pBuffer, nSize, MPI_DOUBLE, nSourceRank, CMPIManager::GetCurrentRank(), m_mpiCommIndex, &status);
	else
		//MPI_Recv(pBuffer, nSize, MPI_DOUBLE, nSourceRank, 0, commWorld, &status);
		MPI_Recv(pBuffer, nSize, MPI_DOUBLE, nSourceRank, CMPIManager::GetCurrentRank(commWorld), commWorld, &status);
}

/**
	@param req: MPI request parameter
*/
void CMPIManager::WaitReceiveDoubleBufferAsync(MPI_Request *req)
{
	MPI_Status		status;

	MPI_Wait(&m_ReceiveDoubleAsyncRequest, &status);
}

void CMPIManager::BarrierAllComm()
{
	///< Caution! This function wait all rank even if Comm split into several colors
	MPI_Barrier(MPI_COMM_WORLD);
}

/**
	@param nDeflationGroupCount: Deflation group counts
	@param nLocalEVCount: Local deflation group eigenvalue counts
	@return Merged eigenvalue counts
*/
int* CMPIManager::GetEigenvalueCountFromDeflationGroup(int nDeflationGroupCount, int nLocalEVCount)
{
	int				*pEVCount = NULL;

	if( IsRootRank(m_deflationComm ) )
		pEVCount = (int*)malloc(sizeof(int)*nDeflationGroupCount);

	MPI_Gather(&nLocalEVCount, 1, MPI_INT, pEVCount, 1, MPI_INT, 0, m_deflationComm);

	return pEVCount;
}

/**
	@param nSourceCount: Gather double buffer source count
	@param [out] pReceiveBuffer: Saving buffer
	@param pSourceCount: Srouce counts (ref. MPI_Gatherv)
	@param pSendBuffer: Sending buffer
	@param nSendCount: Sending counts
	@param comm: MPI_Comm for gather data
*/
void CMPIManager::GatherVDouble(int nSourceCount, double *pReceiveBuffer, int *pSourceCount, double *pSendBuffer, int nSendCount, MPI_Comm comm)
{
	int				*pReceiveCount = NULL;
	int				*pDisp = NULL;
	unsigned int	i;

	if( IsDeflationRoot() )
	{
		pDisp = (int*)malloc(sizeof(int)*nSourceCount);
		pDisp[0] = 0;
		for( i = 1; i < nSourceCount ; ++i)
			pDisp[i] = pDisp[i-1] + pSourceCount[i-1];
	}

	if( MPI_COMM_NULL == comm )
		MPI_Gatherv(pSendBuffer, nSendCount, MPI_DOUBLE, pReceiveBuffer, pSourceCount, pDisp, MPI_DOUBLE, 0, m_mpiCommIndex);
	else
		MPI_Gatherv(pSendBuffer, nSendCount, MPI_DOUBLE, pReceiveBuffer, pSourceCount, pDisp, MPI_DOUBLE, 0, comm);

	FREE_MEM(pDisp);
}

/**
	@param nSourceCount: Gather double buffer source count
	@param [out] pReceiveBuffer: Saving buffer
	@param pSourceCount: Srouce counts (ref. MPI_Gatherv)
	@param pSendBuffer: Sending buffer
	@param nSendCount: Sending counts
	@param comm: MPI_Comm for gather data
*/
void CMPIManager::GatherVInt(int nSourceCount, int *pReceiveBuffer, int *pSourceCount, int *pSendBuffer, int nSendCount, MPI_Comm comm)
{
	int				*pReceiveCount = NULL;
	int				*pDisp = NULL;
	unsigned int	i;

	if( IsDeflationRoot() )
	{
		pDisp = (int*)malloc(sizeof(int)*nSourceCount);
		pDisp[0] = 0;
		for( i = 1; i < nSourceCount ; ++i)
			pDisp[i] = pDisp[i-1] + pSourceCount[i-1];
	}

	if( MPI_COMM_NULL == comm )
		MPI_Gatherv(pSendBuffer, nSendCount, MPI_INT, pReceiveBuffer, pSourceCount, pDisp, MPI_INT, 0, m_mpiCommIndex);
	else
		MPI_Gatherv(pSendBuffer, nSendCount, MPI_INT, pReceiveBuffer, pSourceCount, pDisp, MPI_INT, 0, comm);

	FREE_MEM(pDisp);
}

/**
	@param pfCommand: Command buffer
	@param comm: MPI_Comm for exchaning command
*/
void CMPIManager::ExchangeCommand(double *pfCommand, MPI_Comm comm)
{
	BroadcastDouble(pfCommand, COMMAND_SIZE, 0, comm);
}

/**
	@param nTargetRank: Sending target rank
	@param pVector: Sending buffer
	@param nSize: Sending size
	@param req: MPI_Request for MPI_Send
	@param commWorld: MPI_Comm for sending data
*/
void CMPIManager::SendVectorSync(int nTargetRank, CMatrixOperation::CVector *pVector, int nSize, MPI_Request *req, MPI_Comm commWorld)
{
	double				*pBuffer = NULL;

	pBuffer = (double*)malloc(sizeof(double)*nSize*2);
	pVector->Serialize(pBuffer, false);

	SendDoubleBufferSync(nTargetRank, pBuffer, nSize * 2, req, commWorld);


	FREE_MEM(pBuffer);
}

/**
	@param nSourceRank: Source rank for receiving data
	@param pVector: Receiving buffer
	@param nSize: Receiving size
	@param req: MPI_Request for MPI_Recv
	@param commWorld: MPI_Comm for Receiving data
*/
void CMPIManager::ReceiveVectorSync(int nSourceRank, CMatrixOperation::CVector *pVector, int nSize, MPI_Request *req, MPI_Comm commWorld)
{
	double				*pBuffer = NULL;

	pBuffer = (double*)malloc(sizeof(double)*nSize*2);

	ReceiveDoubleBufferSync(nSourceRank, pBuffer, nSize * 2, req, commWorld);

	pVector->Serialize(pBuffer, true);

	FREE_MEM(pBuffer);
}

/**
	@param bMPI: Running with MPI enviroment or not
	@param lpParam: Option parameters for program launching
*/
bool CMPIManager::InitMPIEnv(bool &bMPI, CCommandFileParser::LPINPUT_CMD_PARAM lpParam)
{
	int							rank;
	int							world_size;
	bool						bRtn = true;

	if (!bMPI)
		return bRtn;

	MPI_Init(NULL, NULL);
	MPI_Comm_size(MPI_COMM_WORLD, &world_size);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);

	CMPIManager::SetMPIEnviroment(rank, world_size);
	bRtn = CMPIManager::InitLevel(lpParam->nMPILevel, lpParam->nFindingDegeneratedEVCount);

	return bRtn;
}

void CMPIManager::SetPhiTid(int *tid)
{
#ifndef DISABLE_MPI_ROUTINE
        tid[0] = GetCurrentRank() % 2;
// FIXME test code
#ifndef _WIN32
        char host_name[256];
        gethostname(host_name, 256);
        printf("-[Host:%s] (MPI:%03d) mapped to (MIC:%03d)\n", host_name, GetCurrentRank(), tid[0]);
#endif //_WIN32
#else
        tid[0] = 0;
#endif
}
