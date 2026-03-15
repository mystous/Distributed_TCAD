-include ../../make.inc

CPP_SRCS += \
	Api_main.cpp \
	Complex.cpp \
	LanczosMethod.cpp \
	Utility.cpp \
	MatrixOperation.cpp \
	MPIManager.cpp \
	TimeMeasurement.cpp \
	LanczosResultAudit.cpp \
	CommandFileParser.cpp \
	LanczosLaunching \
	csr_double.cpp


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
	LanczosLaunching.o \
	csr_double.o


MAIN_OBJS += \
	Api_main.o

CPP_DEPS += \
	Api_main.d \
	Complex.d \
	LanczosMethod.d \
	Utility.d \
	MatrixOperation.d \
	MPIManager.d \
	TimeMeasurement.d \
	LanczosResultAudit.d \
	CommandFileParser.d \
	LanczosLaunching.d \
	csr_double.d

# Each subdirectory must supply rules for building sources it contributes
%.o: ../%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: intel C++ Compiler'
	$(MPICXX) $(OMEN_FLAGS) $(CXXFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) -c $<
	$(MPICXX) $(OMEN_FLAGS) -MM $(CXXFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) ../$*.cpp > $*.d
	@echo 'Finished building: $<'
	@echo ' '

%.o: ../%.c
	@echo 'Building file: $<'
	@echo 'Invoking: intel C Compiler'
	$(MPICC) $(OMEN_FLAGS) $(CCFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) -c $<
	$(MPICC) $(OMEN_FLAGS) -MM $(CCFLAGS) -UHAM_CSR -D__CSR -UCOMPLEX_C_STYLE -DLINEAR_SOLVER -DUSE_MPI -UMPI_DEBUG -DLATERAL_GROUPING -DDOING_MEASUREMENT $(TOB_BUILD) $(HETERO_BUILD) -I$(MPIHOME)/include $(INCUFC) $(INCAMD) $(INCUMF) $(INCMPS) $(INCAZT) $(INCQHU) $(INCSLU) ../$*.c > $*.d
	@echo 'Finished building: $<'
	@echo ' '
