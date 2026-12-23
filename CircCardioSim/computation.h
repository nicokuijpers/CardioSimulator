#ifndef _COMPUTATION_CLASS_
#define _COMPUTATION_CLASS_

#include <iostream>
#include <string>
#include "scheduler.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: Computation                                             |
| Class to generate computation data file.                       |
|                                                                |
| Nico Kuijpers, August 22, 2002.                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Scheduler;

class Tissue;

/**
Class to generate computation data file.
*/
class Computation {

public:
    /// Constructor: initialization only
    Computation ();

    /// Constructor: initialization, set tissue and set scheduler
    Computation (Tissue *tis, Scheduler *sched);

    /// Constructor: initialization, set tissue and set scheduler, open file
    Computation (Tissue *tis, Scheduler *sched, string filename);

    /// Destructor
    ~Computation ();

    /// Method to set reference to scheduler
    void setScheduler (Scheduler *sched);

    /// Method to set reference to tissue
    void setTissue (Tissue *tis);

    /// Method to start measuring computation time
    void startMeasuring();

    /// Method to stop measuring computation time
    void stopMeasuring();

    /// Method to get computation time
    long getComputationTime() const 
    { return (stopcomputationtime - startcomputationtime); }

    /// Method to open computation data file
    void openFile (string filename);

    /// Method to update computation data file
    void updateFile (Time simtime);

    /// Method to close computation data file
    void closeFile();

private:
    // Method for default initialization
    void initialize();

    // Measuring computation time
    long startcomputationtime;
    long stopcomputationtime;

    // Pointer to tissue
    Tissue *tissue;

    // Pointer to scheduler
    Scheduler *scheduler;

    // File pointer to computation data file
    ofstream *compfile;
};

#endif
