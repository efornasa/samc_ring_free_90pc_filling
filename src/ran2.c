/////////////////////////////
// efornasa, November 2026 //
/////////////////////////////

#include "inttypes.h"

#include "ran2.h"


// RAN2 RANDOM GENERATOR
float ran2(long *idum) { /* implementation */ }

int64_t rand_int(int64_t max_value, long *idum) {
	return (int64_t)(max_value * ran2(idum));
}
