#pragma once

#define ALLOC alloc_if(1) free_if(0)
#define REUSE alloc_if(0) free_if(0)
#define FREE  alloc_if(0) free_if(1)
#define LOCAL alloc_if(1) free_if(1)

extern int phi_tid;
extern unsigned int X_largest;

#ifdef _ENABLE_PAPI
#include "papi.h"
extern int papi_event_set;
#endif
