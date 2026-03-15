/**
	@file		TimeMeasurement.cpp
	@date		28/Sep/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Time measurement class
*/
#include "TimeMeasurement.h"
#include <time.h>

double CTimeMeasurement::m_fTotalTimeStart = 0.;
double CTimeMeasurement::m_fTotalTimeEnd = 0.;
double CTimeMeasurement::m_fTakeTime[MEASUREMENT_COUNT];
double CTimeMeasurement::m_fStartTime[MEASUREMENT_COUNT];


CTimeMeasurement::CTimeMeasurement()
{
}

CTimeMeasurement::~CTimeMeasurement()
{
}

void CTimeMeasurement::InitTimer()
{
	int					i;

	for( i = 0; i < MEASUREMENT_COUNT ; i ++ )
	{
		m_fStartTime[i] = 0.;
		m_fTakeTime[i] = 0.;
	}
}

void CTimeMeasurement::TotalMeasurementStart()
{
#ifdef DOING_MEASUREMENT
#ifdef DISABLE_MPI_ROUTINE
	m_fTotalTimeStart = clock() / CLOCKS_PER_SEC;;
#else //DISABLE_MPI_ROUTINE
	m_fTotalTimeStart = MPI_Wtime();
#endif //DISABLE_MPI_ROUTINE
#endif
}

void CTimeMeasurement::TotalMeasurementEnd()
{
#ifdef DOING_MEASUREMENT
#ifdef DISABLE_MPI_ROUTINE
	m_fTotalTimeEnd = clock() / CLOCKS_PER_SEC;;
#else //DISABLE_MPI_ROUTINE
	m_fTotalTimeEnd = MPI_Wtime();
#endif //DISABLE_MPI_ROUTINE
#endif
}

/**
	@param index: Part index
	@return Taken time
*/
double CTimeMeasurement::GetTakeTime(MEASUREMENT_INDEX index)
{
#ifdef DOING_MEASUREMENT
	return m_fTakeTime[index];
#else //DOING_MEASUREMENT
	return 0;
#endif ////DOING_MEASUREMENT
}

/**
	@param index: Part index
*/
void CTimeMeasurement::MeasurementStart(MEASUREMENT_INDEX index)
{
#ifdef DOING_MEASUREMENT
#ifdef DISABLE_MPI_ROUTINE
	m_fStartTime[index] = clock();
#else //DISABLE_MPI_ROUTINE
	m_fStartTime[index] = MPI_Wtime();
#endif //DISABLE_MPI_ROUTINE
#endif
}

/**
	@param index: Part index
*/
void CTimeMeasurement::MeasurementEnd(MEASUREMENT_INDEX index)
{
#ifdef DOING_MEASUREMENT
#ifdef DISABLE_MPI_ROUTINE
	m_fTakeTime[index] += (clock() - m_fStartTime[index])/CLOCKS_PER_SEC;;
#else //DISABLE_MPI_ROUTINE
	m_fTakeTime[index] += (MPI_Wtime() - m_fStartTime[index]);
#endif //DISABLE_MPI_ROUTINE
#endif
}