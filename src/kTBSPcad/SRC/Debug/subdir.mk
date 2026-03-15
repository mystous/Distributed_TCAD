-include ../../make.inc

CPP_SRCS += \
	Project_main.cpp \
	Complex.cpp \
	LanczosMethod.cpp \
	Utility.cpp \
	MatrixOperation.cpp \
	MPIManager.cpp \
	TimeMeasurement.cpp \
	LanczosResultAudit.cpp \
	CommandFileParser.cpp \
	GeometricAtomFactory.cpp \
	GeometricAtom.cpp \
	GeometricCoordination.cpp \
	GeometricDirection.cpp \
	GeometricShape.cpp \
	GeometricUnitCell.cpp \
	TBMS_Solver.cpp \
	TwoCenterl.cpp \
	MaterialParam.cpp \
	IGeometricUnitCellInfo.cpp \
	GeometricUnitCellInfo_cubic.cpp \
	GeometricUnitCellInfo_zincblende.cpp \
	MeterialParameterSetting.cpp \
	LanczosLaunching \
	HamiltonianBuilder.cpp \
	csr_double.cpp \
	Solver.cpp \
	ConjugateGradientMethod.cpp \
	GlobalFunction.cpp \
	SPLoop.cpp


C_SRCS += 

OBJS += \
	Complex.o \
	LanczosMethod.o \
	Utility.o \
	MatrixOperation.o \
	MPIManager.o \
	TimeMeasurement.o \
	LanczosResultAudit.o \
	CommandFileParser.o \
	GeometricAtomFactory.o \
	GeometricAtom.o \
	GeometricCoordination.o \
	GeometricDirection.o \
	GeometricShape.o \
	GeometricUnitCell.o \
	TBMS_Solver.o \
	TwoCenterl.o \
	MaterialParam.o \
	IGeometricUnitCellInfo.o \
	GeometricUnitCellInfo_cubic.o\
	GeometricUnitCellInfo_zincblende.o\
	MeterialParameterSetting.o  \
	LanczosLaunching.o \
	HamiltonianBuilder.o \
	csr_double.o \
	Solver.o \
	ConjugateGradientMethod.o \
	GlobalFunction.o \
	SPLoop.o


MAIN_OBJS += \
	Project_main.o

CPP_DEPS += \
	Project_main.d \
	Complex.d \
	LanczosMethod.d \
	Utility.d \
	MatrixOperation.d \
	MPIManager.d \
	TimeMeasurement.d \
	LanczosResultAudit.d \
	CommandFileParser.d \
	GeometricAtomFactory.d \
	GeometricAtom.d \
	GeometricCoordination.d \
	GeometricDirection.d \
	GeometricShape.d \
	GeometricUnitCell.d \
	TBMS_Solver.d \
	TwoCenterl.d \
	MaterialParam.d \
	IGeometricUnitCellInfo.d \
	GeometricUnitCellInfo_cubic.d\
	GeometricUnitCellInfo_zincblende.d\
	MeterialParameterSetting.d  \
	LanczosLaunching.d \
	HamiltonianBuilder.d \
	csr_double.d \
	Solver.d \
	ConjugateGradientMethod.d \
	GlobalFunction.d \
	SPLoop.d

# Each subdirectory must supply rules for building sources it contributes
%.o: ../%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: MPI/C++ Compiler'
	$(MPICXX) $(OMEN_FLAGS) $(CXXFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) -c $<
	$(MPICXX) $(OMEN_FLAGS) -MM $(CXXFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) ../$*.cpp > $*.d
	@echo 'Finished building: $<'
	@echo ' '

%.o: ../%.c
	@echo 'Building file: $<'
	@echo 'Invoking: MPI/C Compiler'
	$(MPICC) $(OMEN_FLAGS) $(CCFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) -c $<
	$(MPICC) $(OMEN_FLAGS) -MM $(CCFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) ../$*.c > $*.d
	@echo 'Finished building: $<'
	@echo ' '
