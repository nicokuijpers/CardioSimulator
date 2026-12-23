#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#ifdef LINUX
#include <sys/time.h>
#include <sys/resource.h>
#include <unistd.h>
#endif
#include "settings.h"
#include "error.h"
#include "tissue.h"
#include "scheduler.h"
#include "computation.h"


/*---------------------------------------------------------------+
| Class: Computation                                             |
| Class to generate computation data file.                       |
|                                                                |
| Nico Kuijpers, August 22, 2002                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Measuring of used computation time is implemented for Linux    |
| when LINUX is defined (#define LINUX).                         |
|                                                                |
| Nico Kuijpers, June 22, 2008                                   |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor: initialization only
Computation::Computation ()
{
    // Default initialization
    initialize();
}


// Constructor: initialization, set tissue and set scheduler
Computation::Computation (Tissue *tis, Scheduler *sched)
{
    // Default initialization
    initialize();

    // Set tissue
    CALL(setTissue(tis),ERR_FUNCERROR);

    // Set scheduler
    CALL(setScheduler(sched),ERR_FUNCERROR);
}


// Constructor: initialization, set tissue and set scheduler, open file
Computation::Computation (Tissue *tis, Scheduler *sched, string filename)
{
    // Default initialization
    initialize();

    // Set tissue
    CALL(setTissue(tis),ERR_FUNCERROR);

    // Set scheduler
    CALL(setScheduler(sched),ERR_FUNCERROR);

    // Open computation data file
    CALL(openFile(filename),ERR_OPENERR);
}


// Private method for default initialization
// This method should be called by constructors only
void Computation::initialize()
{

    // Initialize computation times
    startcomputationtime = 0;
    stopcomputationtime = 0;

    // Initialize pointer to tissue
    tissue = NULL;

    // Initialize pointer to scheduler
    scheduler = NULL;

    // Initialize file pointer to computation data file
    compfile = NULL;
}


// Destructor
Computation::~Computation()
{
    // Close computation data file
    CALL(closeFile(),ERR_FUNCERROR);
}


// Method to set reference to scheduler
void Computation::setScheduler (Scheduler *sched)
{
    // Consistency check
    if (sched == NULL)
    {
        // Scheduler does not exist
        throw Error (ERR_NOTINITIALIZED);
    }
    else
    {
         // Set pointer to scheduler
         scheduler = sched;
    }
}


// Method to set reference to tissue
void Computation::setTissue (Tissue *tis)
{
    // Consistency check
    if (tis == NULL)
    {
        // Tissue does not exist
        throw Error (ERR_NOTINITIALIZED);
    }
    else
    {
         // Set pointer to tissue
         tissue = tis;
    }
}


// Method to start measuring computation time
void Computation::startMeasuring()
{
#ifdef LINUX
    // Computation resources
    struct rusage resources;

    // Obtain resource usage for this process
    if (getrusage(RUSAGE_SELF, &resources) != -1)
    {
        // Determine computation time from resources
        startcomputationtime = 1000 * resources.ru_utime.tv_sec +
                               resources.ru_utime.tv_usec / 1000;
    }
    else
    {
        // Function call to getrusage() failed
        throw Error (ERR_INVALIDCALL);
    }
#endif
}


// Method to stop measuring computation time
void Computation::stopMeasuring()
{
#ifdef LINUX
    // Computation resources
    struct rusage resources;

    // Obtain resource usage for this process
    if (getrusage(RUSAGE_SELF, &resources) != -1)
    {
        // Determine computation time from resources
        stopcomputationtime = 1000 * resources.ru_utime.tv_sec +
                              resources.ru_utime.tv_usec / 1000;
    }
    else
    {
        // Function call to getrusage() failed
        throw Error (ERR_INVALIDCALL);
    }
#endif
}


// Method to open computation data file
void Computation::openFile (string filename)
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

    // Write message to screen
    cout << "Write computation data to file " << filename << "\n";

    // Open computation data file to write
    compfile = new ofstream (filename.c_str());
    if (!*compfile) 
    {
       cerr << "Cannot open file " << filename << "\n";
       throw Error (ERR_OPENERR);
    }

    // Set precision for computation data file
    compfile->precision(PRECISION);

    // Determine date and time
    datetime[0] = '\0';
    if (time(&timestamp) != -1)
    {
        char *timeString = std::ctime(&timestamp);
        if (timeString != NULL)
        {
            std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
        }
    }

    // Write computation data file header
    *compfile << "% Computation data file: " << filename << "\n";
    *compfile << "% Created by CardioSimulator\n";
	*compfile << "% " << datetime << "\n";

    // Write general information in computation data file
    *compfile << "% The columns contain the following information:\n";
    *compfile << "%    1. Simulation time (microseconds)\n";
    *compfile << "%    2. Elapsed computation time (microseconds)\n";
    *compfile << "%    3. Number of high accuracy nodes\n";
    *compfile << "%    4. Number of medium accuracy nodes\n";
    *compfile << "%    5. Number of large time step updates\n";
    *compfile << "%    6. Number of small time step updates\n";
    *compfile << "%    7. Weigthed average of internal potential (mV)\n";
    *compfile << "%    8. Weighted average of external potential (mV)\n";
    *compfile << "%    9. Total current (electrophysiology)\n";
    *compfile << "%   10. Total error (electrophysiology)\n";
    *compfile << "%   11. Number of iterations (electrophysiology)\n";
    *compfile << "%   12. Maximum error of single node (electrophysiology)\n";
    *compfile << "%   13. Average error of single node (electrophysiology)\n";
    *compfile << "%   14. Tissue force (mN) (cardiomechanics)\n";
    *compfile << "%   15. Tissue stretch (cardiomechanics)\n";
    *compfile << "%   16. Average error of single node (cardiomechanics)\n";
    *compfile << "%   17. Active tissue work (cardiomechanics)\n";
    *compfile << "%   18. Total tissue work (cardiomechanics)\n";
    *compfile << "%   19. Average active work per node (cardiomechanics)\n";
    *compfile << "%   20. Average total work per node (cardiomechanics)\n";
    *compfile << "%   21. Isometric (1) or isotonic (0) simulation\n";
    *compfile << "%   22. Cardiac cycle phase (1,2,3,4,5)\n";
    *compfile << "\n";

    // Reset number of large and small time step updates
    tissue->resetNrLargeUpdates();
    tissue->resetNrSmallUpdates();

    // Leave computation data file open
}


// Method to update computation data file
void Computation::updateFile (Time simtime)
{
    // Consistency check
    if (!*compfile)
    {
        throw Error (ERR_OPENERR);
    }
    else
    {
        // Write computation data to file
        *compfile << simtime << "\t";
        *compfile << (stopcomputationtime - startcomputationtime) << "\t";
        *compfile << scheduler->getNrHighAccuracy() << "\t";
        *compfile << scheduler->getNrMediumAccuracy() << "\t";
        *compfile << tissue->getNrLargeUpdates() << "\t";
        *compfile << tissue->getNrSmallUpdates() << "\t";
        *compfile << tissue->getAverageInternalPotential() << "\t";
        *compfile << tissue->getAverageExternalPotential() << "\t";
        *compfile << tissue->totalCurrent() << "\t";
        *compfile << tissue->totalError()<< "\t";
        *compfile << tissue->getNrIterations() << "\t";
        *compfile << tissue->getMaxNodeError() << "\t";
        *compfile << tissue->getAverNodeError() << "\t";
        *compfile << tissue->getForce() << "\t";
        *compfile << tissue->getStretch() << "\t";
        *compfile << tissue->getMechanicsError() << "\t";
        *compfile << tissue->getActiveTissueWork() << "\t";
        *compfile << tissue->getTotalTissueWork() << "\t";
        *compfile << tissue->getAverageActiveWork() << "\t";
        *compfile << tissue->getAverageTotalWork() << "\t";

        // Distinguish between isometric and isotonic simulation
        if (tissue->isometricSimulation())
        {
            // Isometric simulation: write 1 to file
            *compfile << "1\t";
        }
        else
        {
            // Isotonic simulation: write 0 to file
            *compfile << "0\t";
        }

        // Cardiac cycle state
        *compfile << tissue->getCardiacCycleState() << "\n";

        // Reset number of large and small time step updates
        tissue->resetNrLargeUpdates();
        tissue->resetNrSmallUpdates();

        // Leave computation data file open
    }
}


// Method to close computation data file
void Computation::closeFile ()
{
    // Close computation data file
    if (*compfile)
    {
        compfile->close();
    }
}

