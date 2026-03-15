
#############################################################################
# Set the following options
#############################################################################

# Top directory

# Default values which might be overridden
MAKE      = make
AR        = ar
ARFLAGS   = ruv
AR_FLAGS  = ruv
RANLIB    = ranlib

#PAPI_DIR     = /opt/papi-5.4.1-icc-build
#PAPI_INC     = $(PAPI_DIR)/include
#PAPI_LNK     = $(PAPI_DIR)/lib/libpapi.a
#MIC_OPENMP    = -openmp -no-offload
MIC_OPENMP   = -openmp
MPIHOME       = /opt/intel/impi/5.0.2.044/intel64
CC            = icc
CXX           = icpc
MPICC         = mpiicc
MPICXX        = mpiicpc
GCC           = gcc
F90           = ifort
F77           = $(F90)
MPIF77	      = mpiifort
MPIF90        = mpiifort
LOADER        = $(MPICXX)
O_LEVEL       = -O3
GCCFLAGS      = $(O_LEVEL) $(PICFLAG) -fopenmp
CC_FLAGS      = $(O_LEVEL) $(GEN_FLAGS) $(PICFLAG)
CCFLAGS       = $(CC_FLAGS)
CXXFLAGS      = -std=c++11 $(CCFLAGS) -UUSE_XEONPHI -DMPICH_IGNORE_CXX_SEEK $(PICFLAG) $(MIC_OPENMP) 
F90FLAGS      = $(O_LEVEL) $(GEN_FLAGS) $(PICFLAG)
F77_FLAGS     = $(F90FLAGS)
F77FLAGS      = $(F90FLAGS)
LOADFLAGS     = $(CCFLAGS)
F90_LIBS      = -lifcore -lifport -lsvml
LAPACK        = -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
LINKS         = -lpthread -openmp
BLACS         = -lmkl_blacs_lp64

# Top library directory, relative to OMEN
LIB_TOP       = 

# Common include paths
INCMPI        = -I$(MPIHOME)/include/

# Common library paths

# Common link options
MPI           = -L$(MPIHOME)/lib

# Conditional link options

# Common definitions
CD            = cd
ECHO          = echo
LN            = ln
LNFLAGS       = -s
RM            = rm
RMFLAGS       = -rf
MV            = mv
MVFLAGS       = -f
SHELL         = sh
LIB           = -lm
LEX           = flex
YACC          = bison
