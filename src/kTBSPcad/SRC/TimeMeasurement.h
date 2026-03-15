/**
	@file		TimeMeasurement.h
	@date		28/Sep/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Time measurement class
*/
#pragma once
#include "mpi.h"

#define MEASUREMENT_COUNT			13 ///< Part numbers

/**
	@class		CTimeMeasurement
	@date		28/Sep/2014
	@author		Kyu Nam Cho(mystous@korea.ac.kr), Hoon Ryu(elec1020@gmail.com)
	@brief		Time measurement class
*/
class CTimeMeasurement
{
public:
	CTimeMeasurement();
	~CTimeMeasurement();

	enum MEASUREMENT_INDEX { EVALUE = 0, MALLOC, FREE_MEM, COMM, FILEIO, MVMUL, VVDOT, EVALUE_MALLOC, EVALUE_FREE_MEM, MV_MALLOC, MV_FREE_MEM, MV_COMM, VV_COMM}; ///< Measurement part name

	static void				MeasurementStart(MEASUREMENT_INDEX index); ///< Measurement start for part
	static void				MeasurementEnd(MEASUREMENT_INDEX index); ///< Measurement end for part
	static double			GetTakeTime(MEASUREMENT_INDEX index); ///< Get taken time for part
	static void				TotalMeasurementStart(); ///< Measurement start for total taken time
	static void				TotalMeasurementEnd(); ///< Measurement end for total taken time
	static void				InitTimer(); ///< Init time related variable
	static double			GetTotalTakeTime(){ return m_fTotalTimeEnd - m_fTotalTimeStart; }; ///< Get total taken time

private:
	static double			m_fTotalTimeStart; ///< Start time for total
	static double			m_fTotalTimeEnd; ///< End time for total
	static double			m_fStartTime[MEASUREMENT_COUNT]; ///< Start time for part
	static double			m_fTakeTime[MEASUREMENT_COUNT]; ///< End time for part
};

