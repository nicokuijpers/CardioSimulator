#include <iostream>
#include <string>
#include <list>
#include <ctime>
#include "settings.h"
#include "error.h"
#include "node.h"
#include "membrane.h"
#include "mechanics.h"
#include "tissue.h"
#include "configuration.h"
#include "monitor.h"


/*---------------------------------------------------------------+
| Class: Monitor                                                 |
| Class to generate monitor files.                               |
|                                                                |
| Nico Kuijpers, January 24, 2001                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Constructor
Monitor::Monitor ()
{
    // Default initialization
    initialize();
}


// Constructor
Monitor::Monitor (Tissue *tissue, Configuration *config)
{
    // Default initialization
    initialize();

    // Initialize list of monitor nodes
    CALL (initList(tissue,config),ERR_FUNCERROR);
}


// Constructor
Monitor::Monitor (Tissue *tissue, Configuration *config, string filename)
{
    // Default initialization
    initialize();

    // Initialize list of monitor nodes
    CALL (initList(tissue,config),ERR_FUNCERROR);

    // Open monitor files
    CALL (openFiles(filename),ERR_OPENERR);
}


// Private method for default initialization
// This method should be called by constructors only
void Monitor::initialize()
{
    // Initialize list of pointers to monitor nodes
    monitornodes = new list<Node *>();

    // Initialize list of pointers to monitor files;
    monfiles = new list<ofstream *>();
}


// Destructor
Monitor::~Monitor()
{
    // Destroy list of pointers to monitor nodes
    delete monitornodes;

    // Close monitor files
    CALL (closeFiles(),ERR_FUNCERROR);

    // Destroy list of pointers to monitor files
    delete monfiles;
}


// Method to initialize list of monitor nodes
void Monitor::initList (Tissue *tissue, Configuration *config)
{
    // Declarations
    list<NodeId> *idlist;
    Node         *node;

    // Consistency check: check if tissue exists
    if (tissue == NULL)
    {
        // Error: tissue not initialized
        cerr << "ERROR: No tissue\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check if configuration exists
    if (config == NULL)
    {
        // Error: configuration not initialized
        cerr << "ERROR: No configuration\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Initialize list with monitor nodes of all layers
    for (int layer = 0; layer < tissue->getNrLayers(); layer++)
    {
        idlist = config->getMonitornodes(layer);
        list<NodeId>::iterator i = idlist->begin();
        while (i != idlist->end())
        {
            // Recover pointer to monitor node on level 0
            CALL (node = tissue->getNode(*i,layer,0),ERR_FUNCERROR);

            // Add monitor node on all levels
            while (node != NULL)
            {
                // Open monitor file if node is simulated by this processor
                if (node->isLocal())
                {
                    // Add node to list of monitor nodes
                    monitornodes->insert(monitornodes->end(),node);
                }

                // Recover pointer to center child node (if exists)
                // NULL pointer will be returned when center child node 
                // does not exist
                node = node->getCenterChildNode();
            }

            // Next node id in list of monitor nodes
            i++;
        }
    }
}


// Method to open monitor files
void Monitor::openFiles (string filename)
{
    // Declarations
    string     monfilename;               // Monitor file name (C++)
    char       c_monfilename[MAXNAMLEN];  // Monitor file name (C)
    char       c_basefilename[MAXNAMLEN]; // Monitor file base name (C)
    time_t     timestamp;                 // Date and time
    char       datetime[MAXNAMLEN];       // String to store date and time
    NodeId     node_id;                   // Node id number
    int        layer;                     // Layer of node in simulation graph
    int        level;                     // Level of node in simulation graph
    ofstream  *monfile;                   // Monitor file pointer

    // Construct monitor file base name (C style)
	snprintf(c_basefilename, sizeof(c_basefilename), "%s", filename.c_str());  // C style

    // Determine date and time
    datetime[0] = '\0';
    if (time(&timestamp) != -1)
    {
        char *timeString = std::ctime(&timestamp);
        if (timeString != NULL)
        {
            std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
        }
    }

    // Open one monitor file for each monitor node
    list<Node *>::iterator monnode = monitornodes->begin();
    while (monnode != monitornodes->end())
    {
        // Construct monitor file name using filename, layer, level and id
        node_id = (*monnode)->getId();
        layer = (*monnode)->getLayer();
        level = (*monnode)->getLevel();
        snprintf(c_monfilename, sizeof(c_monfilename), "%s-layer%d-level%d_%lu%s", 
                    c_basefilename, layer, level, node_id, MONEXT);
        monfilename = string(c_monfilename);          // C++ style

        // Write message to screen
        cout << "Open monitor file " << monfilename << "\n";

        // Open monitor file to write
        monfile = new ofstream (monfilename.c_str());
        if (!*monfile) 
        {
           cerr << "Cannot open file " << monfilename << "\n";
           throw Error (ERR_OPENERR);
        }

        // Set precision for monitor file
        monfile->precision(PRECISION);

        // Write monitor file header
        *monfile << "% Monitor file: " << monfilename << "\n";
        *monfile << "% Created by CardioSimulator\n";
        *monfile << "% " << datetime << "\n";

        // Write some explanation in the monitor file
        *monfile << "% Monitor information for";
        *monfile << " monitor node " << node_id;
        *monfile << " on layer " << layer;
        *monfile << " and level " << level << ".\n";
        *monfile << "%\n";

        // Write information on monitor node to file
        (*monnode)->writeInfo(monfile);
        *monfile << "\n";

        // Apend new pointer to monitor file to list of monitor files
        monfiles->insert(monfiles->end(),monfile);

        // Next monitor node
        monnode++;
    }

    // Leave monitor files open
}


// Method to update monitor files
void Monitor::updateFiles ()
{
    list<Node *>::iterator monnode = monitornodes->begin();
    list<ofstream *>::iterator monfile = monfiles->begin();
    while (monfile != monfiles->end())
    {
        // Consistency check
        if (!**monfile)
        {
            throw Error (ERR_OPENERR);
        }
        else
        {
            // Write state of monitor node to file
            (*monnode)->writeState(*monfile);

            // Write state of membrane to file
            if ((*monnode)->getMembrane() != NULL)
            {
                // Write state of membrane to file
                ((*monnode)->getMembrane())->writeState(*monfile);
            }

            // Write mechanical state of node to file
            if ((*monnode)->getMechanics() != NULL)
            {
                // Write mechanical state of node to file
                ((*monnode)->getMechanics())->writeState(*monfile);
            }

            // New line
            **monfile << "\n";
        }

        // Next monitor file
        monfile++;

        // Next monitor node
        monnode++;
    }
}


// Method to close monitor files
void Monitor::closeFiles ()
{
    // Close all monitor files
    list<ofstream *>::iterator monfile = monfiles->begin();
    while (monfile != monfiles->end())
    {
        // Close monitor file when open
        if (**monfile)
        {
            // Close monitor file
            (*monfile)->close();
        }

        // Next monitor file
        monfile++;
    }
}

