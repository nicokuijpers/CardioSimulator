#include <iostream>
#include "errors.h"
#include "error.h"

/*---------------------------------------------------------------+
| Class: Error                                                   |
| Class to generate error messages on screen.                    |
|                                                                |
| Nico Kuijpers, October 22, 2000                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Constructor
Error::Error(int c) 
{
    // Consistency check
    if (c < 0 || c >= NR_ERRORMESSAGES) 
    {
        throw Error(ERR_FATAL);
    }

    // Initialize error code
    code = c;

    // Initialize error message
    message = ERRORMESSAGES[code];
}


// Destructor
Error::~Error() 
{
}


// Method to print error message
void Error::print() 
{
    cerr << "ERROR: " << message << "\n";
}
