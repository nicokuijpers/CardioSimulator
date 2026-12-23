#ifndef _MEMBRANE_SINUS_CLASS_
#define _MEMBRANE_SINUS_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneSinus                                           |
| Class for simulation of sinoatrial node membrane behaviour     |
| using the YNI model. See pp 148 - 149 of                       |
| Mathematical Physiology by Keener and Sneyd.                   |
|                                                                |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, June 1, 2001                                    |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/

/**
Class for the simulation of sino-atrial node membrane behaviour
using the YNI model. See pp 148 - 149 of
Mathematical Physiology by Keener and Sneyd.
*/
class MembraneSinus: public Membrane {

public:
    /// Constructor
    MembraneSinus();

    /// Destructor
    ~MembraneSinus();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other sinus membrane
    void copyState (MembraneSinus *membrane);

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

    // Sino-atrial ion currents
    double Ina;     // Fast inward sodium current
    double Ik;      // Potassium current
    double Is;      // Slow inward current
    double Ih;      // Delayed inward current activated by hyperpolarization
    double Ileak;   // Time-independent leak current
    double Isa;     // Sino-atrial node membrane current

    // Sino-atrial state variables
    double m, h, p, d, f, q;

};

#endif
