#ifndef _LOOKUP_TABLE_MANAGER_CLASS_
#define _LOOKUP_TABLE_MANAGER_CLASS_

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <list>
#include "settings.h"
#include "specification.h"
#include "lookuptable.h"

/*---------------------------------------------------------------+
| Class: LookupTableManager                                      |
| Class to manage look-up tables for membrane behaviour.         |
|                                                                |
| Nico Kuijpers, August 21, 2002                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Specification;

class LookupTable;

/**
Class to manage look-up tables for membrane behaviour.
*/
class LookupTableManager {

public:
    /// Constructor: initialization only
    LookupTableManager();

    /// Constructor: read look-up tables from file
    LookupTableManager (string filename);

    /// Constructor: create look-up tables for membrane behaviour
    LookupTableManager (Specification *spec, MemType memtype);

    /// Constructor: create look-up tables or read from file
    LookupTableManager (Specification *spec, MemType memtype, string filename);

    /// Destructor
    ~LookupTableManager();

    /// Get pointer to look-up table to write
    LookupTable *getLookupTableWrite (int nr_stim, Time stim_interval);

    /// Get pointer to look-up table to read
    LookupTable *getLookupTableRead (int nr_stim, Time stim_interval);

    /// Print state of look-up table manager
    void print();

    /// Create look-up tables for certain membrane behaviour
    void create (Specification *spec, MemType memtype);

    /// Write look-up tables to file
    void write (string filename);

    /// Read look-up tables from file
    void read (string filename);

private:
    // Default initialization
    void initialize();

    // Minimum and maximum number of stimulations
    int nr_stim_min;
    int nr_stim_max;

    // Number of stimulations to warn for
    int nr_stim_warn;

    // Vector of lists of pointers to look-up tables
    // vector<LookupTable*> *lookuptables;
    vector< list<LookupTable*>* > *lookuptables;
};

#endif
