#ifndef _LOOKUP_TABLE_CLASS_
#define _LOOKUP_TABLE_CLASS_

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include "settings.h"
#include "specification.h"

/*---------------------------------------------------------------+
| Class: LookupTable                                             |
| Class to store look-up table for membrane behaviour.           |
| Inherits from SimElt.                                          |
|                                                                |
| Nico Kuijpers, August 16, 2002                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Specification;

/**
Class to store look-up table for membrane behaviour.
*/
class LookupTable {

public:
    /// Constructor: initialization only
    LookupTable();

    /// Constructor: initialize nr of stimulations and stimulation interval
    LookupTable (int nr_stimulations, Time stimulation_interval);

    /// Constructor: read look-up table from file
    LookupTable (string filename);

    /// Constructor: create look-up table for membrane behaviour
    LookupTable (Specification *spec, MemType memtype);

    /// Constructor: create look-up table or read from file
    LookupTable (Specification *spec, MemType memtype, string filename);

    /// Destructor
    ~LookupTable();

    /// Set initial values in look-up table
    void setInitValues();

    /// Set number of stimulations
    void setNrStimulations (int nr_stimulations);

    /// Get number of stimulations
    int getNrStimulations() const { return nr_stim; }

    /// Set stimulation interval
    void setStimulationInterval (Time stimulation_interval);

    /// Get stimulation interval
    Time getStimulationInterval() const { return stim_interval; }

    /// Generate new action potential number
    int newApNumber();

    /// Set input and output membrane potential and AP number for certain AP time
    void setMemPot (Time aptime, double mempotin, double mempotout, int apnumber);

    /// Get membrane input potential for certain AP time (without range check)
    double getMemPotIn (Time aptime) const 
            { return (*ap_lut_in)[aptime / AP_LUT_TIMESTEP]; }

    /// Get membrane output potential for certain AP time (without range check)
    double getMemPotOut (Time aptime) const 
            { return (*ap_lut_out)[aptime / AP_LUT_TIMESTEP]; }

    /// Get action potential number for certain AP time (without range check)
    int getApNumber (Time aptime) const
            { return (*ap_number)[aptime / AP_LUT_TIMESTEP]; }

    /// Print state of look-up table
    void print();

    /// Create look-up table for certain membrane behaviour
    void create (Specification *spec, MemType memtype);

    /// Write look-up table to file
    void write (string filename);

    /// Read look-up table from file
    void read (string filename);

private:
    // Default initialization
    void initialize();

    // Number of stimulations
    int nr_stim;

    // Stimulation interval
    Time stim_interval;

    // Look-up table for input membrane potential
    vector<double> *ap_lut_in;

    // Look-up table for output membrane potential
    vector<double> *ap_lut_out;

    // Action potential number for each time step
    vector<int> *ap_number;

    // Maximum action potential number in look-up table
    int max_apnumber;
};

#endif
