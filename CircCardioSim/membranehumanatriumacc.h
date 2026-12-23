#ifndef _MEMBRANE_HUMAN_ATRIUM_ACC_CLASS
#define _MEMBRANE_HUMAN_ATRIUM_ACC_CLASS

#include <iostream>
#include <string>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "lookuptable.h"
#include "membrane.h"
#include "membranehumanatrium.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumAcc                                  |
| Membrane behaviour for the human atrial action potential       |
| to update look-up tables.                                      |
| Depends on MembraneHumanAtrium class for creation of tables.   |
| Inherits from Membrane class.                                  |
|                                                                |
| Membrane capacitance    : 100 pF                               |
| Length of atrium cell   : 100 micrometer                       |
| Diameter of atrium cell :  16 micrometer                       |
|                                                                |`
| Literature:                                                    |
| Ionic mechanisms underlying human atrial action potential      |
| properties: insights from a mathematical model                 |
| Marc Courtemanche, Rafael J. Ramirez, and Stanley Nattel       |
| Am. J. Physiol. 275 (Heart Circ. Physiol. 44): H301-H321, 1998 |
|                                                                |
| Nico Kuijpers, December 12, 2002                               |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Membrane behaviour for the human atrial action potential to update look-up 
tables.
Depends on MembraneHumanAtrium class for creation of look-up tables.
*/
class MembraneHumanAtriumAcc: public Membrane {

public:
    /// Constructor
    MembraneHumanAtriumAcc();

    /// Destructor
    ~MembraneHumanAtriumAcc();

    /// Override method to set last update time
    void setLastUpdateTime (Time time);

    /// Override method to set look-up table manager for action potential
    void setLookupTableManager (LookupTableManager *ltm);

    /// Override method to update look-up table
    void updateLookupTable (double mempotin, double mempot);

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other accurate membrane
    void copyState (MembraneHumanAtriumAcc *membrane);

    /// Override method to print state
    void print();

    /// Override method to write membrane information to file
    void writeInfo (ostream *file);

    /// Override method to write membrane state to file
    void writeState (ostream *file);

    /// Override method to write entire membrane state to log file
    void writeLogFile (ostream *file);
 
    /// Override method to read entire membrane state from log file
    void readLogFile (Scanner *scanner);

private:
    /// Override method to update simulation accuracy
    void updateAccuracy (double mempot, Time time);

    /// Override method to update membrane state and ion currents
    // Updated membrane current will be returned
    // Input : membrane potential in mV
	// Input : stimulus current in pA/pF or microA/cm2
    // Input : simulation time step in microseconds
    // Output: membrane current in pA/pF or microA/cm2 (microseconds)
    double updateIonCurrents (double Vmem, double Istim, Time timestep);

    // Membrane currents of actual and isolated membrane behaviour
    double actual_memcur;
    double isolated_memcur;

    // Action potential times for actual and isolated membrane behaviour
    Time actual_aptime;
    Time isolated_aptime;

    // Action potential numbers for actual and isolated membrane behaviour
    int actual_apnumber;
    int isolated_apnumber;

    // Number of stimulations for actual and isolated membrane behaviour
    int actual_nrstim;
    int isolated_nrstim;

    // Stimulation intervals for actual and isolated membrane behaviour
    Time actual_intervaltime;
    Time isolated_intervaltime;

    // Pointers to look-up tables for actual and isolated membrane behaviour
    LookupTable *actual_aplut;
    LookupTable *isolated_aplut;

    // Membrane potentials for isolated membrane behaviour
    double mempot_old;
    double mempot_new;

    // Actual membrane behaviour
    MembraneHumanAtrium *actual_membrane;

    // Isolated membrane behaviour
    MembraneHumanAtrium *isolated_membrane;
};

#endif
