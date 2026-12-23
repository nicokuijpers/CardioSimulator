#ifndef _DEFINITIONS_
#define _DEFINITIONS_

#include <cmath>

/*---------------------------------------------------------------+
| Definition of Pi.                                              |
| Definitions of inline functions for minimum and maximum.       |
|                                                                |
| Nico Kuijpers, September 2, 2008                               |
| Maastricht University                                          |
+---------------------------------------------------------------*/

// Definition of PI = 3.14 = acos(-1)
const double PI = acos(-1.0);

// Integer inline functions to compute minimum and maximum
inline int max (int a, int b) { return a > b ? a : b; }
inline int min (int a, int b) { return a < b ? a : b; }

// Double inline functions to compute minimum and maximum
inline double max (double a, double b) { return a > b ? a : b; }
inline double min (double a, double b) { return a < b ? a : b; }

// Double inline function to compute sign
inline double sign (double a) { return a > 0 ? 1.0 : a < 0 ? -1.0 : 0.0; }

// Double inline function to compute absolute value
inline double absval (double a) { return a >= 0 ? a : -a; }

// Double inline function to compute median value from three values
inline double median (double a, double b, double c)
{
	if ((b <= a && a <= c) || (c <= a && a <= b)) { return a; }
	else if ((a <= b && b <= c) || (c <= b && b <= a)) { return b; }
	else { return c; }
}

#endif
