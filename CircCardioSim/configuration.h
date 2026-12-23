#ifndef _CONFIG_CLASS_
#define _CONFIG_CLASS_

#include <iostream>
#include <fstream>
#include <cstdio>
#include <string>
#include <list>
#include "settings.h"
#include "node.h"
#include "scanner.h"

/*---------------------------------------------------------------+
| Class: Config                                                  |
| Class to store configuraton settings for tissue.               |
|                                                                |
| Nico Kuijpers, October 12, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| List of sinus nodes added.                                     |
| Nico Kuijpers, January 7, 2002                                 |
|                                                                |
| Three lists of stimulation nodes (A, B, C)                     |
| Nico Kuijpers, May 10, 2007                                    |
+---------------------------------------------------------------*/

class Node;

/**
Class to store configuration settings for tissue.
Supported are stimulation nodes, dead nodes, refractory nodes,
monitor nodes, sinus nodes and accurate nodes.
*/
class Configuration {

public:
    /// Constructor: initialization only
    Configuration();

    /// Constructor: read configuration settings from file
    Configuration (string filename);

    /// Destructor
    ~Configuration();

    /// Add stimulation node A to configuration
    void addStimnodeA (Node *node, int layer);

    /// Add stimulation node B to configuration
    void addStimnodeB (Node *node, int layer);

    /// Add stimulation node C to configuration
    void addStimnodeC (Node *node, int layer);

    /// Add semi-dead node to configuration
    void addSemiDeadnode (Node *node, int layer);

    /// Add full-dead node to configuration
    void addFullDeadnode (Node *node, int layer);

    /// Add refractory node to configuration
    void addRefracnode (Node *node, int layer);

    /// Add reentry node to configuration
    void addReentrynode (Node *node, int layer);

    /// Add monitor node to configuration
    void addMonitornode (Node *node, int layer);

    /// Add sinus node to configuration
    void addSinusnode (Node *node, int layer);

    /// Add accurate node to configuration
    void addAccuratenode (Node *node, int layer);

    /// Add anodal node to configuration
    void addAnodalnode (Node *node, int layer);

    /// Add cathodal node to configuration
    void addCathodalnode (Node *node, int layer);

    /// Get pointer to list of stimulation node A id's
    list<NodeId> *getStimnodesA(int layer) const 
                  { return stimnodesA[layer]; }

    /// Get pointer to list of stimulation node B id's
    list<NodeId> *getStimnodesB(int layer) const 
                  { return stimnodesB[layer]; }

    /// Get pointer to list of stimulation node C id's
    list<NodeId> *getStimnodesC(int layer) const 
                  { return stimnodesC[layer]; }

    /// Get pointer to list of semi-dead node id's
    list<NodeId> *getSemiDeadnodes(int layer) const 
                  { return semideadnodes[layer]; }

    /// Get pointer to list of full-dead node id's
    list<NodeId> *getFullDeadnodes(int layer) const 
                  { return fulldeadnodes[layer]; }

    /// Get pointer to list of refractory node id's
    list<NodeId> *getRefracnodes(int layer) const 
                  { return refracnodes[layer]; }

    /// Get pointer to list of reentry node id's
    list<NodeId> *getReentrynodes(int layer) const 
                  { return reentrynodes[layer]; }

    /// Get pointer to list of monidor node id's
    list<NodeId> *getMonitornodes(int layer) const 
                  { return monitornodes[layer]; }

    /// Get pointer to list of sinus node id's
    list<NodeId> *getSinusnodes(int layer) const 
                  { return sinusnodes[layer]; }

    /// Get pointer to list of accurate node id's
    list<NodeId> *getAccuratenodes(int layer) const 
                  { return accuratenodes[layer]; }

    /// Get pointer to list of anodal node id's
    list<NodeId> *getAnodalnodes(int layer) const 
                  { return anodalnodes[layer]; }

    /// Get pointer to list of cathodal node id's
    list<NodeId> *getCathodalnodes(int layer) const 
                  { return cathodalnodes[layer]; }

    /// Print configuration parameters on screen
    void print();

    /// Write configuration parameters to file
    void write(string filename, int nr_layers);

    /// Read configuration parameters from file
    void read(string filename);

private:
    /// Default initialization
    void initialize();

    /// Print id list on screen
    void printIdlist (list<NodeId> *idlist);

    /// Write id list to file
    void writeIdlist (ofstream *file, list<NodeId> *idlist);

    /// Read id list from file
    void readIdlist (Scanner *scanner, list<NodeId> *idlist);

    // Configuration for each layer
    list<NodeId> *stimnodesA[MAXNRLAYERS];    // Stimulation node A id's
    list<NodeId> *stimnodesB[MAXNRLAYERS];    // Stimulation node B id's
    list<NodeId> *stimnodesC[MAXNRLAYERS];    // Stimulation node C id's
    list<NodeId> *semideadnodes[MAXNRLAYERS]; // Semi-dead node id's
    list<NodeId> *fulldeadnodes[MAXNRLAYERS]; // Full-dead node id's
    list<NodeId> *refracnodes[MAXNRLAYERS];   // Refractory node id's
    list<NodeId> *reentrynodes[MAXNRLAYERS];  // Reentry node id's
    list<NodeId> *monitornodes[MAXNRLAYERS];  // Monitor node id's
    list<NodeId> *sinusnodes[MAXNRLAYERS];    // Sinus node id's
    list<NodeId> *accuratenodes[MAXNRLAYERS]; // Accurate node id's
    list<NodeId> *anodalnodes[MAXNRLAYERS];   // Anodal node id's
    list<NodeId> *cathodalnodes[MAXNRLAYERS]; // Cathodal node id's

};

#endif
