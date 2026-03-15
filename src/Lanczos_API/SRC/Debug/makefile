################################################################################
# Automatically-generated file. Do not edit!
################################################################################
-include ../../make.inc
-include ../makefile.init

RM := rm -rf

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

-include ../makefile.defs

# Add inputs and outputs from these tool invocations to the build variables 

# All Target
all: api

# Tool invocations
api: $(OBJS) $(MAIN_OBJS)
	@echo 'Building target: $@_$(BUILD_TYPE)'
	@echo 'Invoking: C++ Linker'
	$(LOADER) $(LOADFLAGS) $(OBJS) $(MAIN_OBJS) $(LIBS) -o $@_runs
	cp $@_runs ../../Runs/
	@echo 'Finished building target: $@'
	@echo ' '

inputdeck: y.tab.c lex.yy.c
	@echo 'Building input parser'

so: $(OBJS) $(SHARED_OBJS)
	@echo 'Building shared object: libipcc'
	@echo 'Invoking: C++ Linker'
	$(LOADER) $(LOADFLAGS) $(OBJS) $(SHARED_OBJS) $(LIBS) -o libipcc.so.$(SOMAJOR).$(SOMINOR).$(SOVERSION)
	ln -fs libipcc.so.$(SOMAJOR).$(SOMINOR).$(SOVERSION) libipcc.so 
	@echo 'Finished building target: libipcc.so'
	@echo ' '	
# Other Targets
clean:
	-$(RM) $(OBJS) $(MAIN_OBJS) $(SHARED_OBJS) $@_runs
	-$(RM) $(C_DEPS) $(CPP_DEPS) 
	-@echo ' '

.PHONY: all clean dependents
.SECONDARY:

-include ../makefile.targets

#-$(RM) $(OBJS) $(MAIN_OBJS) $(SHARED_OBJS) $(C++_DEPS)$(C_DEPS)$(CC_DEPS)$(CPP_DEPS)$(EXECUTABLES)$(CXX_DEPS)$(C_UPPER_DEPS) ipcc_$(BUILD_TYPE)
