#ifndef _MONITOR_CLASS_
#define _MONITOR_CLASS_

#include <iostream>
#include <string>
#include <list>
#include "node.h"
#include "configuration.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: Monitor                                                 |
| Class to generate monitor files.                               |
|                                                                |
| Nico Kuijpers, January 24, 2001                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Node;

class Tissue;

class Configuration;

/**
Class to generate monitor files.
*/
class Monitor {

public:
    /// Constructor: initialization only
    Monitor ();

    /// Constructor: initialize list of monitor nodes
    Monitor (Tissue *tissue, Configuration *config);

    /// Constructor: initialize list of monitor nodes and open monitor files
    Monitor (Tissue *tissue, Configuration *config, string filename);

    /// Destructor
    ~Monitor ();

    /// Method to initialize list of monitor nodes
    void initList (Tissue *tissue, Configuration *config);

    /// Method to open monitor files
    void openFiles (string filename);

    /// Method to update monitor files
    void updateFiles();

    /// Method to close monitor files
    void closeFiles();

private:
    // Method for default initialization
    void initialize();
    
    // List of pointers to monitor nodes
    list<Node *> *monitornodes;

    // List of pointers to monitor files
    list<ofstream *> *monfiles;

};

#endif
