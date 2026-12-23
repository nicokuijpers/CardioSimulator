#include <iostream>
#include <fstream>
#include <string>
#include <list>
#include <queue>
#include <ctime>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "node.h"
#include "event.h"
// #include "tissue.h"
#include "scheduler.h"

/*---------------------------------------------------------------+
| Class: Scheduler                                               |
| Class to manage lists of nodes with high and medium accuracy   |
| and wake-up calls for nodes.                                   |
|                                                                |
| Nico Kuijpers, July 5, 2001                                    |
| Eindhoven University of Technology                             |
|                                                                |
| Bug fix: destroy scanner in method read()                      |
| Nico Kuijpers, December 14, 2001                               |
|                                                                |
| Wake-up calls added.                                           |
| Nico Kuijpers, August 7, 2002                                  |
|                                                                |
| List of accurate nodes added.                                  |
| Nico Kuijpers, August 16, 2002                                 |
+---------------------------------------------------------------*/

// Constructor
Scheduler::Scheduler() 
{
    // Default initialization
    initialize();
}


// Constructor
Scheduler::Scheduler (Tissue *tissue, string filename)
{
    // Consistency check
    if (tissue == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Default initialization
    initialize();

    // Read schedule from file
    CALL (read(tissue,filename),ERR_READERR);
}


// Protected method for default initialization
// This method should be called by constructors only
void Scheduler::initialize()
{
    // Create empty list of high accuracy nodes
    highaccuracy = new list<Node*>();

    // Create empty list of medium accuracy nodes
    mediumaccuracy = new list<Node*>();

    // Create empty list of accurate nodes
    accuratenodes = new list<Node*>();

    // Create empty priority queue of wake-up calls
    wakeupcalls = new priority_queue<Event>();
}


// Destructor
Scheduler::~Scheduler() 
{
    // Make schedule empty
    makeEmpty();

    // Destroy list of high accuracy nodes
    delete highaccuracy;

    // Destroy list of medium accuracy nodes
    delete mediumaccuracy;

    // Destroy list of accurate nodes
    delete accuratenodes;

    // Destroy priority queue of wake-up calls
    delete wakeupcalls;
}


// Method to make schedule empty
void Scheduler::makeEmpty()
{
    // Clear list of high accuracy nodes
    highaccuracy->clear();

    // Clear list of medium accuracy nodes
    mediumaccuracy->clear();

    // Clear list of accurate nodes
    accuratenodes->clear();

    // Make priority queue of wake-up calls empty
    delete wakeupcalls;
    wakeupcalls = new priority_queue<Event>();
}


// Method to register node as high accuracy node
void Scheduler::registerHighAccuracy (Node *node) 
{
    // Ignore accurate nodes
    if (!(node->isType(ACCURATENODE)))
    {
        // Add node at end of list of high accuracy nodes
        highaccuracy->insert(highaccuracy->end(),node);
    }
}


// Method to register node as medium accuracy node
void Scheduler::registerMediumAccuracy (Node *node) 
{
    // Ignore accurate nodes and nodes at level 3 in simulation graph
    if (node->getLevel() < MAXNRLEVELS-1 && !(node->isType(ACCURATENODE)))
    {
        // Add node at end of list of medium accuracy nodes
        mediumaccuracy->insert(mediumaccuracy->end(),node);
    }
}


// Method to register node as accurate node
void Scheduler::registerAccurateNode (Node *node) 
{
    // Add node at end of list of accurate nodes
    accuratenodes->insert(accuratenodes->end(),node);
}


// Method to unregister node as high accuracy node
void Scheduler::unregisterHighAccuracy (Node *node)
{
    // Find node in list of high accuracy nodes
    list<Node*>::iterator p = highaccuracy->begin();
    while (p != highaccuracy->end() && (*p) != node)
    {
        p++;
    }

    // Remove node from list of high accuracy nodes
    if ((*p) == node)
    {
        highaccuracy->erase(p);
    }
}


// Method to unregister node as medium accuracy node
void Scheduler::unregisterMediumAccuracy (Node *node)
{
    // Ignore nodes at level 3 in simulation graph
    if (node->getLevel() < MAXNRLEVELS-1)
    {
        // Find node in list of medium accuracy nodes
        list<Node*>::iterator p = mediumaccuracy->begin();
        while (p != mediumaccuracy->end() && (*p) != node)
        {
            p++;
        }

        // Remove node from list of medium accuracy nodes
        if (p != mediumaccuracy->end())
        {
            mediumaccuracy->erase(p);
        }
    }
}


// Method to unregister node as accurate node
void Scheduler::unregisterAccurateNode (Node *node)
{
    // Find node in list of accurate nodes
    list<Node*>::iterator p = accuratenodes->begin();
    while (p != accuratenodes->end() && (*p) != node)
    {
        p++;
    }

    // Remove node from list of accurate nodes
    if ((*p) == node)
    {
        accuratenodes->erase(p);
    }
}


// Method to register wake-up call for node
void Scheduler::registerWakeupCall (Node *node, Time time)
{
    // Add wake-up call to priority queue of wake-up calls
    wakeupcalls->push(Event(time,node));
}


// Method to go to next wake-up call
void Scheduler::nextWakeupCall()
{
    if (!emptyWakeupCalls())
    {
        // Next wake-up call
        wakeupcalls->pop();
    }
    else
    {
        // Print warning message
        cerr << "WARNING: no more wake-up calls!\n";
    }
}


// Method to print scheduler status on screen
void Scheduler::print() 
{
    // Print number of high accuracy nodes
    cout << "Number of high accuracy nodes   : ";
    cout << getNrHighAccuracy() << "\n";

    // Print number of medium accuracy nodes
    cout << "Number of medium accuracy nodes : ";
    cout << getNrMediumAccuracy() << "\n";

    // Print number of accurate nodes
    cout << "Number of accurate nodes        : ";
    cout << getNrAccurateNodes() << "\n";

    // Print number of wake-up calls
    cout << "Number of wake-up calls         : ";
    cout << getNrWakeupCalls() << "\n";

    // Print time of next wake-up call
    cout << "Next wake-up call at time       : ";
    cout << getWakeupTime() << "\n";

    // Print node id of next wake-up call
    cout << "Next wake-up call for node      : ";
    cout << (getWakeupNode())->getId() << "\n";
}


// Method to write schedule to file
void Scheduler::write (string filename) 
{
    // Declarations
    time_t  timestamp;           // Date and time
    char    datetime[MAXNAMLEN]; // String to store date and time
    int     count;               // Count nr of id's written to file

    // Open schedule file to write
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
    file << "% Schedule file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write number of high accuracy nodes to file
    file << "% Number of high accuracy nodes      : ";
    file << getNrHighAccuracy() << "\n";

    // Write number of medium accuracy nodes to file
    file << "% Number of medium accuracy nodes    : ";
    file << getNrMediumAccuracy() << "\n";

    // Write number of accurate nodes to file
    file << "% Number of accurate nodes           : ";
    file << getNrAccurateNodes() << "\n";

    // Write number of registered wake-up calls to file
    file << "% Number of registered wake-up calls : ";
    file << getNrWakeupCalls() << "\n";

    // Write node id and layer number of high accuracy nodes to file
    file << "\n% High accuracy nodes:\n";
    file << getNrHighAccuracy() << "\n";
    list<Node*>::iterator p = highaccuracy->begin();
    count = 0;
    while (p != highaccuracy->end())
    {
        file << (*p)->getId() << " ";
        file << (*p)->getLayer() << " ";
        count++;
        if (count % NR_INTPERLINE == 0)
        {
            file << "\n";
        }
        p++;
    }

    // Write node id and layer number of medium accuracy nodes to file
    file << "\n\n% Medium accuracy nodes:\n";
    file << getNrMediumAccuracy() << "\n";
    p = mediumaccuracy->begin();
    count = 0;
    while (p != mediumaccuracy->end())
    {
        file << (*p)->getId() << " ";
        file << (*p)->getLayer() << " ";
        count++;
        if (count % NR_INTPERLINE == 0)
        {
            file << "\n";
        }
        p++;
    }

    // Write node id and layer number of accurate nodes to file
    file << "\n\n% Accurate nodes:\n";
    file << getNrAccurateNodes() << "\n";
    p = accuratenodes->begin();
    count = 0;
    while (p != accuratenodes->end())
    {
        file << (*p)->getId() << " ";
        file << (*p)->getLayer() << " ";
        count++;
        if (count % NR_INTPERLINE == 0)
        {
            file << "\n";
        }
        p++;
    }

    // Write time, node id and layer for wake-up calls to file
    file << "\n\n% Wake-up calls:\n";
    file << getNrWakeupCalls() << "\n";

    // Create backup priority queue of wake-up calls
    priority_queue<Event> *backup;
    backup = new priority_queue<Event>();
    while (!emptyWakeupCalls())
    {
        // Write time, node id and layer of wake-up call to file
        file << getWakeupTime() << "\t";
        file << (getWakeupNode())->getId() << "\t";
        file << (getWakeupNode())->getLayer() << "\n";

        // Add wake-up call to backup priority queue
        backup->push(Event(getWakeupTime(),getWakeupNode()));

	// Next wake-up call
	nextWakeupCall();
    }

    // Restore priority queue of wake-up calls
    delete wakeupcalls;
    wakeupcalls = backup;

    // End of file
    file << "\n\n% End of schedule file: " << filename << "\n";

    // Close schedule file
    file.close();
}


// Method to read schedule from file
void Scheduler::read (Tissue *tissue, string filename) 
{
    // Declarations
    Scanner *scanner;             // Scanner
    Node    *node;                // Pointer to node
    NodeId   node_id;             // Node identification
    Time     time;                // Wake-up time
    int      layer;               // Layer number of node
    int      nr_high_accuracy;    // Number of high accuracy nodes
    int      nr_medium_accuracy;  // Number of medium accuracy nodes
    int      nr_accurate_nodes;   // Number of accurate nodes
    int      nr_wakeup_calls;     // Number of wake up calls
    int      i;

    // Consistency check
    if (tissue == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Open schedule file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Make schedule empty
    makeEmpty();

    // Read number of high accuracy nodes from file
    nr_high_accuracy = scanner->expectInt();

    // Construct list of high accuracy nodes
    for (i = 0; i < nr_high_accuracy; i++)
    {
        // Read node id from file
        node_id = (NodeId) scanner->expectInt();

        // Read layer number from file
        layer = scanner->expectInt();

        // Recover pointer to node on level 0
        node = tissue->getNode(node_id,layer,0);

        // Register node as high accuracy node
        registerHighAccuracy (node);
    }

    // Read number of medium accuracy nodes from file
    nr_medium_accuracy = scanner->expectInt();

    // Construct list of medium accuracy nodes
    for (i = 0; i < nr_medium_accuracy; i++)
    {
        // Read node id from file
        node_id = (NodeId) scanner->expectInt();

        // Read layer number from file
        layer = scanner->expectInt();

        // Recover pointer to node on level 0
        node = tissue->getNode(node_id,layer,0);

        // Register node as high accuracy node
        registerMediumAccuracy (node);
    }

    // Read number of accurate nodes from file
    nr_accurate_nodes = scanner->expectInt();

    // Construct list of accurate nodes
    for (i = 0; i < nr_accurate_nodes; i++)
    {
        // Read node id from file
        node_id = (NodeId) scanner->expectInt();

        // Read layer number from file
        layer = scanner->expectInt();

        // Recover pointer to node on level 0
        node = tissue->getNode(node_id,layer,0);

        // Register node as accurate node
        registerAccurateNode (node);
    }

    // Read number of wake-up calls from file
    nr_wakeup_calls = scanner->expectInt();

    // Construct priority queue of wake-up calls
    for (i = 0; i < nr_wakeup_calls; i++)
    {
        // Read time of wake-up call from file
        time = (Time) scanner->expectInt();

        // Read node id of wake-up call from file
        node_id = (NodeId) scanner->expectInt();

        // Read layer number from file
        layer = scanner->expectInt();

        // Recover pointer to node on level 0
        node = tissue->getNode(node_id,layer,0);

        // Register wake-up call for node
        registerWakeupCall (node,time);
    }

    // Close schedule file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to test scheduler
void Scheduler::test (Tissue *tissue, int nr)
{
    // Declarations
    list<Node*>::iterator  p;         // Iterator over list of nodes
    Node                  *node;      // Pointer to node
    NodeId                 node_id;   // Node identification
    Time                   time;      // Wake-up time
    int                    nr_nodes;  // Number of nodes in tissue
    int                    i;

    // Consistency check
    if (tissue == NULL)
    {
        cerr << "ERROR: Test scheduler: no tissue!\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Number of nodes in tissue
    nr_nodes = tissue->getNrNodes();
    if (nr_nodes == 0)
    {
        cerr << "ERROR: Test scheduler: zero number of nodes in tissue!\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Make schedule empty
    makeEmpty();

    // Build a schedule
    for (i = 1; i <= nr; i++)
    {
         // Choose node identification
         node_id = (NodeId) ((i+1) * 129 % nr_nodes);

         // Recover pointer to node on layer 0 and level 0
         node = tissue->getNode(node_id,0,0);

         switch (i % 4)
         {
             case 0:
                 // Register node as high accuracy node
                 registerHighAccuracy (node);
                 break;
             case 1:
                 // Register node as medium accuracy node
                 registerMediumAccuracy (node);
                 break;
             case 2:
                 // Register node as accurate node
                 registerAccurateNode (node);
                 break;
             case 3:
                 // Register wake-up call
                 time = ((i + 189) * 5342) % 1000;
                 registerWakeupCall(node,time);
                 break;
             default:
                 break;
         }
    }

    // Print scheduler status
    print();

    // Write schedule to file
    CALL (write("testscheduleA.txt"),ERR_WRITEERR);

    // Print scheduler status
    print();

    // Read schedule from file
    CALL (read(tissue,"testscheduleA.txt"),ERR_READERR);

    // Print scheduler status
    print();

    // Unregister five high accuracy nodes
    for (i = 0; i < 5; i++)
    {
        // Find next node to unregister
        node = NULL;
        p = highaccuracy->begin();
        while (p != highaccuracy->end())
        {
            if ((*p)->getId() % 3 == 0)
            {
                node = *p;
            }
            p++;
        }

        if (node != NULL)
        {
            // Write message to screen
            cout << "Unregister node " << node->getId();
            cout << " as high accuracy node\n";

            // Unregister node
            unregisterHighAccuracy (node);
        }
    }

    // Print scheduler status
    print();

    // Unregister seven medium accuracy nodes
    for (i = 0; i < 7; i++)
    {
        // Find next node to unregister
        node = NULL;
        p = mediumaccuracy->begin();
        while (p != mediumaccuracy->end())
        {
            if ((*p)->getId() % 5 == 0)
            {
                node = *p;
            }
            p++;
        }

        if (node != NULL)
        {
            // Write message to screen
            cout << "Unregister node " << node->getId();
            cout << " as medium accuracy node\n";

            // Unregister node
            unregisterMediumAccuracy (node);
        }
    }

    // Print scheduler status
    print();

    // Unregister three accurate nodes
    for (i = 0; i < 3; i++)
    {
        // Find next node to unregister
        node = NULL;
        p = accuratenodes->begin();
        while (p != accuratenodes->end())
        {
            if ((*p)->getId() % 5 == 0)
            {
                node = *p;
            }
            p++;
        }

        if (node != NULL)
        {
            // Write message to screen
            cout << "Unregister node " << node->getId();
            cout << " as accurate node\n";

            // Unregister node
            unregisterAccurateNode (node);
        }
    }

    // Print scheduler status
    print();

    // Perform five wake-up calls
    for (i = 0; i < 5; i++)
    {
        if (!emptyWakeupCalls())
        {
            // Print node id and time for wake-up call
            cout << "Wake-up call for node " << (getWakeupNode())->getId();
            cout << " at time " << getWakeupTime() << "\n";

            // Next wake-up call
            nextWakeupCall();
        }
    }

    // Print scheduler status
    print();

    // Write schedule to file
    CALL (write("testscheduleB.txt"),ERR_WRITEERR);

    // Read schedule from file
    CALL (read(tissue,"testscheduleA.txt"),ERR_READERR);

    // Print scheduler status
    print();
}
