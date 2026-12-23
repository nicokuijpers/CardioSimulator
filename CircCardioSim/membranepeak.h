#ifndef _MEMBRANE_PEAK_CLASS_
#define _MEMBRANE_PEAK_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembranePeak                                            |
| Class for simulation of simple membrane behavior with membrane |
| current during one simulation step.                            |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, February 21, 2001                               |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2,  2002                                |
+---------------------------------------------------------------*/

/**
Class for simulation of simple membrane behaviour with membrane
current during one simulation step.
*/
class MembranePeak: public Membrane {

public:
    /// Constructor
    MembranePeak();

    /// Destructor
    ~MembranePeak();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other peak membrane
    void copyState (MembranePeak *membrane); 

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

    // Determines whether membrane behaviour is excitable
    bool excitable;

};

#endif
