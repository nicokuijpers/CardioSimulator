#ifndef _MEMBRANE_SINUS_LUT_CLASS_
#define _MEMBRANE_SINUS_LUT_CLASS_

#include <iostream>
#include <string>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneSinusLut                                        |
| Membrane behaviour for sinoatrial node using look-up tables.   |
| Depends on MembraneSinus class for creation of tables.         |
| Inherits from Membrane class.                                  |
|                                                                |
| Literature:                                                    |
| Mathematical Physiology by Keener and Sneyd, pp 148 - 149.     |
|                                                                |
| Nico Kuijpers, August 23, 2001                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/

/**
Membrane behaviour for sino-atrial node using look-up tables.
Depends on MembraneSinus class for the creation of look-up tables.
*/
class MembraneSinusLut: public Membrane {

public:
    /// Constructor
    MembraneSinusLut();

    /// Destructor
    ~MembraneSinusLut();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other sinus lut membrane
    void copyState (MembraneSinusLut *membrane);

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

    // Private method to initialize look-up table
    void initLookupTable ();

    // Private method to delete look-up table
    void deleteLookupTable ();

    // Private method to create look-up table
    void createLookupTable ();

    // Private method to write look-up table to file
    void writeLookupTable (string filename);

    // Private method to read look-up table from file
    void readLookupTable (string filename);

    // Action potential time
    Time aptime;

    // Number of instances of class MembraneSinusLut
    static int nr_instances;

    // Filename for look-up table file
    static string lut_filename;

    // Look-up table for action potential (membrane potential)
    static vector<double> *sinus_mempot;

    // Look-up table for action potential (membrane current)
    static vector<double> *sinus_memcur;

};

#endif
