#ifndef _MEMBRANE_HUMAN_ATRIUM_LUT_CLASS_
#define _MEMBRANE_HUMAN_ATRIUM_LUT_CLASS_

#include <iostream>
#include <string>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "lookuptable.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumLut                                  |
| Membrane behaviour for the human atrial action potential       |
| using look-up tables.                                          |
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
| Nico Kuijpers, August 6, 2001                                  |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
+---------------------------------------------------------------*/

class LookupTable;

/**
Membrane behaviour for the human atrial action potential using look-up tables.
Depends on MembraneHumanAtrium class for creation of look-up tables.
*/
class MembraneHumanAtriumLut: public Membrane {

public:
    /// Constructor
    MembraneHumanAtriumLut();

    /// Destructor
    ~MembraneHumanAtriumLut();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other human atrium LUT membrane
    void copyState (MembraneHumanAtriumLut *membrane);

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

    // Action potential time
    Time aptime;

    // Action potential number
    int apnumber;

    // Number of stimulations
    int nr_stim;

    // Interval time between last two stimulations
    Time interval_time;

    // Membrane potential at end of refractory period
    double mempot_refrac;

    // Pointer to look-up table for action potential
    LookupTable *aplut;
};

#endif
