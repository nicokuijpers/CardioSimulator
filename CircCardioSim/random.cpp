#include <iostream>
#include <cmath>
#include "random.h"
#include "settings.h"
#include "error.h"

/*---------------------------------------------------------------+
| Class: Random                                                  |
| Class to generate random numbers.                              |
|                                                                |
| Random generator module for:                                   |
|     Uniform distribution                                       |
|     Gaussian distribution                                      |
|                                                                |
| Source code for random generator described in                  |
|                                                                |
|     The Stanford GraphBase,                                    |
|     A platform for Combinatorial Computing,                    |
|     by Donald Knuth.                                           |
|                                                                |
|     The Art of Computer Programming,                           |
|     by Donald Knuth, Stanford University,                      |
|     third edition, Addison-Wesley, p.119 - p.148               |
|                                                                |
| Uniform distribution implemented by Johan J. Lukkien           |
| Gaussian distribution implemented by Rudolf H. Mak             |
|                                                                |
| Nico Kuijpers, January 23, 2001                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

#define two_to_the_31 ((unsigned int) 0x80000000)

/*-- Macro for difference modulo 2^31: --*/
#define mod_diff( x, y ) (((x) - (y)) & 0x7fffffff)
#define random()   ( *gb_fptr >= 0 ? *gb_fptr-- : gb_flip_cycle () )


// Constructor
Random::Random(int seed) 
{
    // Initialize fields
    for (int i = 0; i < 56; i++)
    {
         A[i] = -1;
    }
    gb_fptr = A;
    odd = true;

    // Initialize random number generator
    initialize (seed);
}


// Destructor
Random::~Random() 
{
    // Nothing
}


// Method to initialize random number generator
void Random::initialize (int seed)
{
    int i;
int prev = seed, next = 1;

    seed = prev = mod_diff (prev, 0);  // Strip off the sign
    A[55] = prev;
    for (i = 21; i; i = (i+21) % 55)
    {
         A[i] = next;

         // Compute a new next value, based on next, prev, and seed
         next = mod_diff (prev, next);
         if (seed & 1)
         {
	     seed = 0x40000000 + (seed >> 1);
         }
         else
         {
	     seed >>= 1;
         }
         next = mod_diff (next, seed);
         prev = A[i];
    }

    // Get the array values "warmed up"
    (void) gb_flip_cycle ();
    (void) gb_flip_cycle ();
    (void) gb_flip_cycle ();
    (void) gb_flip_cycle ();
    (void) gb_flip_cycle ();
}


// Method to draw random number uniform distribution between 0 and 1
double Random::uniform ()
{
    return (((double) random()) / two_to_the_31);
}


// Method to draw random number uniform distribution
int Random::uniform (int m)
{
    unsigned int t = two_to_the_31 - (two_to_the_31 % m);
    int r;

    do
    {
        r = random ();
    }
    while (t <= (unsigned int) r);

    return r % m;
}


// Method to draw random number Gaussian (or normal) distribution
double Random::gaussian ()
{
    double g, r, s, w;

    odd = !odd;
    if (odd) 
    { 
        return (nmb); 
    }
    else 
    {
        do 
        {
            g = ((((double) random ()) / two_to_the_31) - 0.5) * 2;
            r = ((((double) random ()) / two_to_the_31) - 0.5) * 2;
            s = g * g + r * r;
        }
        while (s > 1);

        w = sqrt (-2 * log (s) / s);
        nmb = r * w;

        return (g * w);
    }
}


// Method to draw random number exponential distribution
double Random::exponential (int mu)
{
    /*----------------------------------------------+
    |  Exponential distribution defined by          |
    |                                               |
    |      F(x) = 1 - exp(-x/mu), where x >=0       |
    |                                               |
    |  The Art of Computer Programming,             |
    |  by Donald Knuth, Third Edition, page 133.    |
    |                                               |
    |  The correctness of this method is not        |
    |  guaranteed !!                                |
    |                                               |
    |  Nico Kuijpers, 25 augustus 1999.             |
    +----------------------------------------------*/

    double r;

    do 
    {
        r = ((double) random ()) / two_to_the_31; // uniform distribution
    } 
    while (r==0.0);

    // r > 0 
    return (-mu * log(r));    // exponential distribution
}


// Private method
int Random::gb_flip_cycle ( void )
{
    int *ii, *jj;

    for ( ii = &A[1], jj = &A[32]; jj <= &A[55]; ii++, jj++ )
    {
         *ii = mod_diff( *ii, *jj );
    }
    for ( jj = &A[1]; ii <= &A[55]; ii++, jj++ )
    {
         *ii = mod_diff ( *ii, *jj );
    }
    gb_fptr = &A[54];

    return A[55];
}

