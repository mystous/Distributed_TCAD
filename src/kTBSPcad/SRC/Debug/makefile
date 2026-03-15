################################################################################
# Automatically-generated file. Do not edit!
################################################################################
-include ../../make.inc

# All of the sources participating in the build are defined here
-include sources.mk
-include subdir.mk
-include object.mk

ifneq ($(MAKECMDGOALS),clean)
ifneq ($(strip $(C++_DEPS)),)
-include $(C++_DEPS)
endif
ifneq ($(strip $(C_DEPS)),)
-include $(C_DEPS)
endif
ifneq ($(strip $(CC_DEPS)),)
-include $(CC_DEPS)
endif
ifneq ($(strip $(CPP_DEPS)),)
-include $(CPP_DEPS)
endif
ifneq ($(strip $(CXX_DEPS)),)
-include $(CXX_DEPS)
endif
ifneq ($(strip $(C_UPPER_DEPS)),)
-include $(C_UPPER_DEPS)
endif
endif

# Add inputs and outputs from these tool invocations to the build variables 

# All Target
all: ktbsp

# Tool invocations
ktbsp: $(OBJS) $(MAIN_OBJS)
	@echo 'Building target: $@_$(BUILD_TYPE)'
	@echo 'Invoking: MPI/C++ Linker'
	$(LOADER) $(LOADFLAGS) $(OBJS) $(MAIN_OBJS) $(LIBS) -o $@cad
	cp $@cad ../../Runs/
	@echo 'Finished building target: $@'
	@echo ' '

inputdeck: y.tab.c lex.yy.c
	@echo 'Building input parser'

so: $(OBJS) $(SHARED_OBJS)
	@echo 'Building shared object: libktbsp'
	@echo 'Invoking: MPI/C++ Linker'
	$(LOADER) $(LOADFLAGS) $(OBJS) $(SHARED_OBJS) $(LIBS) -o libktbsp.so.$(SOMAJOR).$(SOMINOR).$(SOVERSION)
	ln -fs libktbsp.so.$(SOMAJOR).$(SOMINOR).$(SOVERSION) libktbsp.so 
	@echo 'Finished building target: libktbsp.so'
	@echo ' '	
# Other Targets
clean:
	-$(RM) $(RMFLAGS)  $(OBJS) $(MAIN_OBJS) $(SHARED_OBJS) ktbspcad ../../Runs/ktbspcad ../../Runs/result
	-$(RM) $(RMFLAGS) $(C_DEPS) $(CPP_DEPS) 
	-@echo ' '

.PHONY: all clean dependents
.SECONDARY:

