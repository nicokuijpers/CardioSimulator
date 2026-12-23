#ifndef _RANDOM_CLASS_
#define _RANDOM_CLASS_

#include <iostream>
#include "settings.h"

/*---------------------------------------------------------------+
| Class: Random                                                  |
| Class to generate random numbers.                              |
|                                                                |
| Nico Kuijpers, January 23, 2001.                               |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class to generate random numbers. 
Uniform, normal and exponential distribuation are supported.
*/
class Random {

public:
    /// Constructor: initialize by using given random seed
    Random(int seed = RANDOMSEED);

    /// Destructor
    ~Random();

    /// Initialize random number generator
    void initialize (int seed);

    /// Draw random number uniform distribution between 0 and 1
    double uniform();

    /// Draw random number uniform distribution
    int uniform (int m);

    /// Draw random number Gaussian (or normal) distribution
    double gaussian ();

    /// Draw random number exponential distribution (not tested)
    double exponential (int mu);

private:
    int gb_flip_cycle ( void );

    // static int A[56] = { -1 }; // Stores 55 pseudo-random values
    int A[56];              // Stores 55 pseudo-random values
    int   *gb_fptr;         // The next value of A to be exported
    bool   odd;             // Gaussian random generates two values at once
    double nmb;             // Remember second Gaussian random value

};

#endif
