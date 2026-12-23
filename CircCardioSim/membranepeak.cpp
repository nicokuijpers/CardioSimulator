#include <iostream>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranepeak.h"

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
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/

// Constructor
MembranePeak::MembranePeak() 
{
    // Default initialization
    initialize();

    // Set membrane type to peak membrane behaviour
    setMembraneType(MEM_PEAK);

    // Membrane behaviour is excitable
    excitable = true;
}


// Destructor
MembranePeak::~MembranePeak() 
{
    // Nothing
}


// Override method to update simulation accuracy
void MembranePeak::updateAccuracy (double mempot, Time time)
{
    // Membrane peak behaviour requires at least high accuracy
    setAccuracy(HIGHACCURACY);

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}
 
 
// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembranePeak::updateIonCurrents 
               (double Vmem, double Istim, Time timestep)
{
    // Membrane behaviour excites when threshold is reached
    if (excitable && Vmem >= THRESHOLDVAL)
    {
        // Membrane behaviour excites only ones
        excitable = false;

        // Large membrane current (in pA/pF or microA/cm2)
        return (1000000.0);
    }
    else
    {
        // Stimulus current (in pA/pF or microA/cm2)
        return (Istim);
    }
}


// Override method to copy state from other membrane
void MembranePeak::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembranePeak*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other peak membrane
void MembranePeak::copyState (MembranePeak *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy boolean which indicates whether membrane is excitable
    excitable = membrane->excitable;
}

