# gfortran options


GF_VER=$(shell eval gfortran  -dumpversion)

ifeq ($(GF_VER),6.2.0)
C13_ARGS=
$(info $(GF_VER) "found" )
else
$(info $(GF_VER) "newer gcc" )
C13_ARGS= -fallow-argument-mismatch
endif

COMMON_OPTION  = -cpp -fno-automatic -fdefault-real-8 -fdefault-double-8 --param=max-vartrack-size=1600000
COMMON_OPTION2 = -fdefault-real-8 -fdefault-double-8 
COMMON_OPTION3 = 
COMMON_OPTION4 = -fdefault-real-8 -fdefault-double-8  
#WARNING_FLAGS = -Wall -Wuninitialized -Wline-truncation  -Wcharacter-truncation  -Wsurprising  -Waliasing  -Wimplicit-interface  -Wno-unused-parameter  -fwhole-file -finit-real=snan -fcheck=all -ffpe-trap=invalid,zero  -fbacktrace -Wno-implicit-interface -Wno-conversion -fno-align-commons -fno-automatic -Wno-unused -Wno-unused-dummy-argument $(C13_ARGS) -Wno-compare-reals

#-fno-align-commons -Wno-unused -Wno-unused-dummy-argument
# -std=legacy -fdefault-real-8 -fdefault-double-8 
MOD_DIR_FLAG = -J $(MOD_DIR)
F90FLAGS += 

ORBIT_F_WARNING_FLAGS += -ffpe-trap=invalid 

