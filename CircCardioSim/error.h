#ifndef _ERROR_CLASS_
#define _ERROR_CLASS_

#include <iostream>
#include <string>
#include "circsettings.h"
#include "errors.h"

/*---------------------------------------------------------------+
| Class: Error                                                   |
| Class to generate error messages on screen.                    |
|                                                                |
| Nico Kuijpers                                                  |
| August 29, 2008                                                |
| Maastricht University                                          |
+---------------------------------------------------------------*/

/*----- Definition of error messages -----*/
const string ERRORMESSAGES [] = {
        "Function call failed",
        "Function call succeeded",
        "Unsolvable matrix",
        "Cannot open file",
        "Cannot read file",
        "Wrong type",
        "Division by zero or nearly zero",
        "Cannot allocate memory",
        "Memory not allocated",
        "Cannot write data",
        "Cannot save data",
        "Invalid method call",
        "Syntax error",
        "Invalid parameter",
        "Not initialized",
        "Out of display",
        "Out of simulation area",
        "No simulation display",
        "Maximum number of nodes",
        "Maximum number of edges",
        "Maximum number of events",
        "Out of range",
        "Wrong simulation settings",
        "Fatal error in SDL",
        "Fatal error in error function"
};

/*----- Number of error messages defined -----*/
const int NR_ERRORMESSAGES = ERR_FATAL+1;

/**
Class to generate error messages on screen.                    |
*/
class Error {

public:
    /// Constructor: error message depends on error code
    Error(int c = ERR_FUNCERROR);

    /// Destructor
    ~Error();

    /// Get error code
    int getCode() const { return code; }

    /// Print error message on screen
    void print();

private:
    // Error code
    int code;

    // Error mesage
    string message;
};

#endif
