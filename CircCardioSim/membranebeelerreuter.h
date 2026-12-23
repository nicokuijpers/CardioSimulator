#ifndef _MEMBRANE_BEELER_REUTER_CLASS_
#define _MEMBRANE_BEELER_REUTER_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneBeelerReuter                                    |
| Class for simulation of ventricle membrane behavior based on   |
| the Beeler-Reuter model.                                       |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, February 15, 2001                               |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/

/**
Class for simulation of ventricle membrane behavior based on
the Beeler-Reuter model.
*/
class MembraneBeelerReuter: public Membrane {

public:
    /// Constructor
    MembraneBeelerReuter();

    /// Destructor
    ~MembraneBeelerReuter();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other Beeler-Reuter membrane
    void copyState (MembraneBeelerReuter *membrane);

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

    // Beeler-Reuter currents
    double Ina;     // Fast inward sodium current
    double Ik;      // Transient outward potassium current
    double Ix;      // Time-activated outward potassium current
    double Is;      // Slow inward calcium current
    double Ibr;     // Beeler-Reuter current

    // Beeler-Reuter state variables
    double m, h, j, x, d, f, c;

    // Beeler-Reuter constants
    static const double gNa;  // gNa  = 4
    static const double gNaC; // gNaC = 0.003
    static const double gS;   // gS   = 0.09
    static const double ENa;  // ENa  = 50

};

#endif
