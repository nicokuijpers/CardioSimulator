#include <iostream>
#include <fstream>
#include <string>
#include <list>
#include <ctime>
#include "configuration.h"
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "node.h"

/*---------------------------------------------------------------+
| Class: Configuration                                           |
| Class to store configuration parameters.                       |
|                                                                |
| Nico Kuijpers, October 12, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Three lists of stimulation nodes (A, B, C)                     |
| Nico Kuijpers, May 10, 2007                                    |
+---------------------------------------------------------------*/

// Constructor
Configuration::Configuration() 
{
    // Default initialization
    initialize();
}


// Constructor
Configuration::Configuration (string filename)
{
    // Default initialization
    initialize();

    // Read configuration parameters from file
    CALL (read(filename),ERR_READERR);
}


// Private method to initialize lists of node ids
// This method should be called by constructors only
void Configuration::initialize()
{
    // Initialize lists of stim nodes, semi-dead nodes, full-dead nodes,
    // refractory nodes, reentry nodes, monitor nodes, sinus nodes,
    // accuratenodes, anodal nodes and cathodal nodes for all layers
    // for all layers
    for (int layer = 0; layer < MAXNRLAYERS; layer++)
    {
        stimnodesA[layer]    = new list<NodeId>();
        stimnodesB[layer]    = new list<NodeId>();
        stimnodesC[layer]    = new list<NodeId>();
        semideadnodes[layer] = new list<NodeId>();
        fulldeadnodes[layer] = new list<NodeId>();
        refracnodes[layer]   = new list<NodeId>();
        reentrynodes[layer]  = new list<NodeId>();
        monitornodes[layer]  = new list<NodeId>();
        sinusnodes[layer]    = new list<NodeId>();
        accuratenodes[layer] = new list<NodeId>();
        anodalnodes[layer]    = new list<NodeId>();
        cathodalnodes[layer]  = new list<NodeId>();
    }
}


// Destructor
Configuration::~Configuration() 
{
    // Destroy lists of stim nodes, semi-dead nodes, full-dead nodes,
    // refractory nodes, reentry nodes, monitor nodes, sinus nodes,
    // accuratenodes, anodal nodes and cathodal nodes for all layers
    // for all layers
    for (int layer = 0; layer < MAXNRLAYERS; layer++)
    {
        delete stimnodesA[layer];
        delete stimnodesB[layer];
        delete stimnodesC[layer];
        delete semideadnodes[layer];
        delete fulldeadnodes[layer];
        delete refracnodes[layer];
        delete reentrynodes[layer];
        delete monitornodes[layer];
        delete sinusnodes[layer];
        delete accuratenodes[layer];
        delete anodalnodes[layer];
        delete cathodalnodes[layer];
    }
}


// Method to add stimulation node A to configuration
void Configuration::addStimnodeA (Node *node, int layer)
{
    stimnodesA[layer]->insert(stimnodesA[layer]->end(),node->getId());
}


// Method to add stimulation node B to configuration
void Configuration::addStimnodeB (Node *node, int layer)
{
    stimnodesB[layer]->insert(stimnodesB[layer]->end(),node->getId());
}


// Method to add stimulation node C to configuration
void Configuration::addStimnodeC (Node *node, int layer)
{
    stimnodesC[layer]->insert(stimnodesC[layer]->end(),node->getId());
}


// Method to add semi-dead node to configuration
void Configuration::addSemiDeadnode (Node *node, int layer)
{
    semideadnodes[layer]->insert(semideadnodes[layer]->end(),node->getId());
}


// Method to add full-dead node to configuration
void Configuration::addFullDeadnode (Node *node, int layer)
{
    fulldeadnodes[layer]->insert(fulldeadnodes[layer]->end(),node->getId());
}


// Method to add refractory node to configuration
void Configuration::addRefracnode (Node *node, int layer)
{
    refracnodes[layer]->insert(refracnodes[layer]->end(),node->getId());
}


// Method to add reentry node to configuration
void Configuration::addReentrynode (Node *node, int layer)
{
    reentrynodes[layer]->insert(reentrynodes[layer]->end(),node->getId());
}


// Method to add monitor node to configuration
void Configuration::addMonitornode (Node *node, int layer)
{
    monitornodes[layer]->insert(monitornodes[layer]->end(),node->getId());
}


// Method to add sinus node to configuration
void Configuration::addSinusnode (Node *node, int layer)
{
    sinusnodes[layer]->insert(sinusnodes[layer]->end(),node->getId());
}


// Method to add accurate node to configuration
void Configuration::addAccuratenode (Node *node, int layer)
{
    accuratenodes[layer]->insert(accuratenodes[layer]->end(),node->getId());
}


// Method to add anodal node to configuration
void Configuration::addAnodalnode (Node *node, int layer)
{
    anodalnodes[layer]->insert(anodalnodes[layer]->end(),node->getId());
}


// Method to add cathodal node to configuration
void Configuration::addCathodalnode (Node *node, int layer)
{
    cathodalnodes[layer]->insert(cathodalnodes[layer]->end(),node->getId());
}


// Method to print contents on screen
void Configuration::print() 
{
    // Print configuration parameters on screen for all layers
    for (int layer = 0; layer < MAXNRLAYERS; layer++)
    {
        // Print layer number
        cout << "\nLayer : " << layer << "\n";

        // Node ids of stimulation nodes A
        cout << "Stimulation nodes A : \n";
        CALL(printIdlist(stimnodesA[layer]),ERR_FUNCERROR);

        // Node ids of stimulation nodes B
        cout << "Stimulation nodes B : \n";
        CALL(printIdlist(stimnodesB[layer]),ERR_FUNCERROR);

        // Node ids of stimulation nodes C
        cout << "Stimulation nodes C : \n";
        CALL(printIdlist(stimnodesC[layer]),ERR_FUNCERROR);

        // Node ids of semi-dead nodes
        cout << "Semi-dead nodes (discoupled in intracellular domain) : \n";
        CALL(printIdlist(semideadnodes[layer]),ERR_FUNCERROR);

        // Node ids of full-dead nodes
        cout << "Full-dead nodes (discoupled in both domains) : \n";
        CALL(printIdlist(fulldeadnodes[layer]),ERR_FUNCERROR);

        // Node ids of refractory nodes
        cout << "Refractory nodes : \n";
        CALL(printIdlist(refracnodes[layer]),ERR_FUNCERROR);

        // Node ids of reentry nodes
        cout << "Reentry nodes : \n";
        CALL(printIdlist(reentrynodes[layer]),ERR_FUNCERROR);

        // Node ids of monitor nodes
        cout << "Monitor nodes : \n";
        CALL(printIdlist(monitornodes[layer]),ERR_FUNCERROR);

        // Node ids of sinus nodes
        cout << "Sinus nodes : \n";
        CALL(printIdlist(sinusnodes[layer]),ERR_FUNCERROR);

        // Node ids of accurate nodes
        cout << "Accurate nodes : \n";
        CALL(printIdlist(accuratenodes[layer]),ERR_FUNCERROR);

        // Node ids of anodal nodes
        cout << "Anodal nodes (defibrillation) : \n";
        CALL(printIdlist(anodalnodes[layer]),ERR_FUNCERROR);

        // Node ids of cathodal nodes
        cout << "Cathodal nodes (defibrillation) : \n";
        CALL(printIdlist(cathodalnodes[layer]),ERR_FUNCERROR);
    }
}


// Method to print id list on screen
void Configuration::printIdlist(list<NodeId> *idlist)
{
    // Consistency check
    if (idlist == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Count number of id's printed on screen
    int count = 0;

    // Print node identification numbers
    list<NodeId>::iterator i = idlist->begin();
    while (i != idlist->end()) 
    {
        // Print node id
        cout << *i << " ";

        count++;
        if (count % NR_INTPERLINE == 0)
        {
            // New line
            cout << "\n";
        }
        i++;
    }

    // New line
    cout << "\n";
}



// Method to write id list to file
void Configuration::writeIdlist(ofstream *file, list<NodeId> *idlist)
{
    // Consistency checks
    if (file == NULL)
    {
        throw Error (ERR_WRITEERR);
    }
    if (idlist == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Count number of id's written to file
    int count = 0;

    // Write list of id numbers to file
    *file << "  { ";
    list<NodeId>::iterator i = idlist->begin();
    while (i != idlist->end())
    {
        *file << *i << " ";
        count++;
        if (count % NR_INTPERLINE == 0)
        {
            *file << "\n    ";
        }
        i++;
    }
    *file << "}\n\n";
}


// Method to read id list from file
void Configuration::readIdlist(Scanner *scanner, list<NodeId> *idlist)
{
    // Declarations
    int CurSym;
    NodeId node_id;

    // Consistency checks
    if (scanner == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }
    if (idlist == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Parse configuration file
    CurSym = scanner->getNextSym();
    if (CurSym == T_LBRACE)
    {
        CurSym = scanner->getNextSym();
        while (CurSym == T_INTEGER)
        {
            // Read node id (unsigned long)
	    node_id = (NodeId) scanner->getUnsignedLongCurValue();

            // Add node id to list
            idlist->insert(idlist->end(),node_id);

            // Scan next symbol
            CurSym = scanner->getNextSym();
        }

        if (CurSym != T_RBRACE)
        {
            cerr << "Integer or } expected at line ";
            cerr << scanner->getCurLine() << "\n";
        }
    }
    else
    {
        cerr << "{ expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
}


// Method to write configuration parameters to file
void Configuration::write(string filename, int nr_layers) 
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

    // Write message to screen
    cout << "Write configuration parameters to file " << filename << "\n";

    // Open configuration parameters file to write
    std::ofstream file (filename.c_str());
    if (!file) 
    {
        cerr << "Cannot open file " << filename << "\n";
        throw Error (ERR_OPENERR);
    }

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

    // Write file header
    file << "% Configuration parameters file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write configuration parameters for all layers
    for (int layer = 0; layer < nr_layers; layer++)
    {
        // Write layer number only when number of layers exceeds one
        if (nr_layers > 1)
        {
            // Write layer number to file 
            file << "layer = " << layer << "\n\n";
        }

        // Write id's of stimulation nodes A to file
        file << "stimulation nodes A =\n";
        CALL (writeIdlist (&file,stimnodesA[layer]),ERR_WRITEERR);

        // Write id's of stimulation nodes B to file
        file << "stimulation nodes B =\n";
        CALL (writeIdlist (&file,stimnodesB[layer]),ERR_WRITEERR);

        // Write id's of stimulation nodes C to file
        file << "stimulation nodes C =\n";
        CALL (writeIdlist (&file,stimnodesC[layer]),ERR_WRITEERR);

        // Write id's of semi-dead nodes to file
        file << "semi dead nodes =\n";
        CALL (writeIdlist (&file,semideadnodes[layer]),ERR_WRITEERR);

        // Write id's of full-dead nodes to file
        file << "full dead nodes =\n";
        CALL (writeIdlist (&file,fulldeadnodes[layer]),ERR_WRITEERR);

        // Write id's of refractory nodes to file
        file << "refractory nodes =\n";
        CALL (writeIdlist (&file,refracnodes[layer]),ERR_WRITEERR);

        // Write id's of reentry nodes to file
        file << "reentry nodes =\n";
        CALL (writeIdlist (&file,reentrynodes[layer]),ERR_WRITEERR);

        // Write id's of monitor nodes to file
        file << "monitor nodes =\n";
        CALL (writeIdlist (&file,monitornodes[layer]),ERR_WRITEERR);

        // Write id's of sinus nodes to file
        file << "sinus nodes =\n";
        CALL (writeIdlist (&file,sinusnodes[layer]),ERR_WRITEERR);

        // Write id's of accurate nodes to file
        file << "accurate nodes =\n";
        CALL (writeIdlist (&file,accuratenodes[layer]),ERR_WRITEERR);

        // Write id's of anodal nodes to file
        file << "anodal nodes =\n";
        CALL (writeIdlist (&file,anodalnodes[layer]),ERR_WRITEERR);

        // Write id's of cathodal nodes to file
        file << "cathodal nodes =\n";
        CALL (writeIdlist (&file,cathodalnodes[layer]),ERR_WRITEERR);
    }

    // End of file
    file << "% End of configuration parameters file: ";
    file << filename << "\n";

    // Close configuration parameters file
    file.close();
}


// Method to read configuration parameters from file
void Configuration::read(string filename) 
{
    // Declarations
    Scanner *scanner;   // Scanner
    int      CurSym;    // Current symbol
    int      layer;     // Current layer number

    // Initialize current layer number
    layer = 0;

    // Open configuration parameters file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Parse configuration parameters file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF)
    {
         switch (CurSym)
         {
             case T_LAYER:
                 layer = scanner->expectInt();
                 break;
             case T_STIMNODESA:
                 CALL (readIdlist(scanner,stimnodesA[layer]),ERR_READERR);
                 break;
             case T_STIMNODESB:
                 CALL (readIdlist(scanner,stimnodesB[layer]),ERR_READERR);
                 break;
             case T_STIMNODESC:
                 CALL (readIdlist(scanner,stimnodesC[layer]),ERR_READERR);
                 break;
             case T_SEMIDEADNODES:
                 CALL (readIdlist(scanner,semideadnodes[layer]),ERR_READERR);
                 break;
             case T_FULLDEADNODES:
                 CALL (readIdlist(scanner,fulldeadnodes[layer]),ERR_READERR);
                 break;
             case T_REFRACNODES:
                 CALL (readIdlist(scanner,refracnodes[layer]),ERR_READERR);
                 break;
             case T_REENTRYNODES:
                 CALL (readIdlist(scanner,reentrynodes[layer]),ERR_READERR);
                 break;
             case T_MONITORNODES:
                 CALL (readIdlist(scanner,monitornodes[layer]),ERR_READERR);
                 break;
             case T_SINUSNODES:
                 CALL (readIdlist(scanner,sinusnodes[layer]),ERR_READERR);
                 break;
             case T_ACCURATENODES:
                 CALL (readIdlist(scanner,accuratenodes[layer]),ERR_READERR);
                 break;
             case T_ANODALNODES:
                 CALL (readIdlist(scanner,anodalnodes[layer]),ERR_READERR);
                 break;
             case T_CATHODALNODES:
                 CALL (readIdlist(scanner,cathodalnodes[layer]),ERR_READERR);
                 break;
             default:
                 cerr << "Error at line " << scanner->getCurLine() << ": ";
                 cerr << scanner->symToString(CurSym) << " not expected\n";
                 break;
         } // switch

         // Scan next symbol
         CurSym = scanner->getNextSym();

    } // while

    // Close configuration parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}

