#ifndef _SIMULATION_ERRORS_
#define _SIMULATION_ERRORS_

#include <iostream>
#include <string>


/************************************************************************/
/*                                                                      */
/* errors.h:   	Include file for simulation specific error codes        */
/*              and logging facilities                                  */
/*                                                                      */
/* Nico Kuijpers, August 12, 1999                                       */
/* Eindhoven University of Technology                                   */
/*                                                                      */
/* Updated for C++ implementation: October 22,  2000.                   */
/* Last update: May 11, 2007.                                           */
/*                                                                      */
/************************************************************************/

/*----- Define different kinds of errors -----*/
const int ERR_FUNCERROR         =  0;   // Method call failed
const int     SUCCESS           =  1;   // Method call succeeded
const int ERR_UNSOLVABLE        =  2;   // Unsolvable matrix
const int ERR_OPENERR           =  3;   // Cannot open file
const int ERR_READERR           =  4;   // Cannot read file
const int ERR_WRONGTYPE         =  5;   // Wrong type
const int ERR_ZERODIVISION      =  6;   // Division by zero or nearly zero
const int ERR_CANNOTALLOCATE    =  7;   // Cannot allocate memory
const int ERR_NOTALLOCATED      =  8;   // Memory not allocated
const int ERR_WRITEERR          =  9;   // Cannot write data
const int ERR_SAVEERR           = 10;   // Cannot save data
const int ERR_INVALIDCALL       = 11;   // Invalid method call
const int ERR_SYNTAXERROR       = 12;   // Syntax error
const int ERR_PARAMETER	       	= 13;   // Invalid parameter
const int ERR_NOTINITIALIZED    = 14;   // Not initialized
const int ERR_OUT_OF_DISPLAY    = 15;   // Out of display
const int ERR_OUT_OF_AREA       = 16;   // Out of simulation area
const int ERR_NODISPLAY         = 17;   // No simulation display
const int ERR_MAXNRNODES        = 18;   // Maximum number of nodes
const int ERR_MAXNREDGES        = 19;   // Maximum number of edges
const int ERR_MAXNREVENTS       = 20;   // Maximum number of events
const int ERR_OUT_OF_RANGE      = 21;   // Out of range
const int ERR_SETTINGS          = 22;   // Wrong simulation settings
const int ERR_SDL               = 23;   // Fatal error in SDL
const int ERR_FATAL             = 24;   // Fatal error in error function

/*----- Macros to simplify method calls -----*/
#define CALL(func,errorout) try { func; } catch (Error error) \
        { error.print(); throw Error(errorout); }

/*----- Main program: all processors call method -----*/
#define CALLM(func, errstr) try { func; } catch (Error error) \
        { error.print(); if (communicator == NULL) \
        { string input; \
		  cerr << "CARDIO: " << errstr << "\n"; \
		  cerr << "Press enter\n"; \
		  cin >> input; exit(10); } else \
        { cerr << "PROCESSOR " << communicator->getProcId() << ": "; \
          cerr << errstr << "\n"; exit(10); } }

/*----- Main program: root processor calls method -----*/
#define CALLROOT(func, errstr) \
        if (communicator == NULL || communicator->isRoot()) \
        try { func; } catch (Error error) \
        { string input; \
          error.print(); cerr << "CARDIO: " << errstr << "\n"; \
		  cerr << "Press enter\n"; cin >> input; exit(10); }
#endif
