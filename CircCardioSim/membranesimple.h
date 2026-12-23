#ifndef _MEMBRANE_SIMPLE_CLASS_
#define _MEMBRANE_SIMPLE_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneSimple                                          |
| Class for the simulation of simple membrane behavior.          |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, January 26, 2001                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2,  2002                                |
+---------------------------------------------------------------*/

/**
Class for the simulation of simple membrane behavior.
*/
class MembraneSimple: public Membrane {

public:
    /// Constructor
    MembraneSimple();

    /// Destructor
    ~MembraneSimple();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other simple membrane
    void copyState (MembraneSimple *membrane);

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
    /// Override method to update membrane state and ion currents
    // Updated membrane current will be returned
    // Input : membrane potential in mV
	// Input : stimulus current in pA/pF or microA/cm2
    // Input : simulation time step in microseconds
    // Output: membrane current in pA/pF or microA/cm2 (microseconds)
    double updateIonCurrents (double Vmem, double Istim, Time timestep);

    // Membrane state
    int  memstate;
    Time activetime;
};

#endif
