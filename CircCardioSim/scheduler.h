#ifndef _SCHEDULER_CLASS_
#define _SCHEDULER_CLASS_

#include <iostream>
#include <string>
#include <list>
#include <queue>
#include "settings.h"
#include "event.h"
#include "tissue.h"
#include "node.h"

/*---------------------------------------------------------------+
| Class: Scheduler                                               |
| Class to manage lists of nodes with high and medium accuracy   |
| and wake-up calls for nodes.                                   |
|                                                                |
| Nico Kuijpers, July 10, 2001                                   |
| Eindhoven University of Technology                             |
|                                                                |
| Extended to manage wake-up calls.                              |
| Nico Kuijpers, August 7, 2002.                                 |
+---------------------------------------------------------------*/

class Tissue;

/**
Class to manage lists of nodes with high and medium accuracy
and wake-up calls for nodes.
*/
class Scheduler {

public:
    /// Constructor: initialization only
    Scheduler();

    /// Constructor: read schedule from file
    Scheduler (Tissue *tissue, string filename);

    /// Destructor
    ~Scheduler();

    /// Make schedule empty
    void makeEmpty();

    /// Register node as high accuracy node
    void registerHighAccuracy (Node *node);

    /// Register node as medium accuracy node
    void registerMediumAccuracy (Node *node);

    /// Unregister node as high accuracy node
    void unregisterHighAccuracy (Node *node);

    /// Unregister node as medium accuracy node
    void unregisterMediumAccuracy (Node *node);

    /// Register node as accurate node
    void registerAccurateNode (Node *node);

    /// Unregister node as accurate node
    void unregisterAccurateNode (Node *node);

    /// Register wake-up call for node
    void registerWakeupCall (Node *node, Time time);

    /// Get pointer to list of high accuracy nodes
    list<Node*> *getHighAccuracy() const { return highaccuracy; }

    /// Get pointer to list of medium accuracy nodes
    list<Node*> *getMediumAccuracy() const { return mediumaccuracy; }

    /// Get pointer to list of accurate nodes
    list<Node*> *getAccurateNodes() const { return accuratenodes; }

    /// Get number of high accuracy nodes
    int getNrHighAccuracy() const { return highaccuracy->size(); }

    /// Get number of medium accuracy nodes
    int getNrMediumAccuracy() const { return mediumaccuracy->size(); }

    /// Get number of accurate nodes
    int getNrAccurateNodes() const { return accuratenodes->size(); }

    /// Check whether wake-up calls are registered
    bool emptyWakeupCalls() const { return wakeupcalls->empty(); }

    /// Get number of registered wake-up calls
    int getNrWakeupCalls() const { return wakeupcalls->size(); }

    /// Get current wake-up time
    Time getWakeupTime() const {return (wakeupcalls->top()).getTime();}

    /// Get pointer to current wake-up node
    Node* getWakeupNode() const {return (wakeupcalls->top()).getNode();}

    /// Next wake-up call
    void nextWakeupCall();

    /// Print scheduler status on screen
    void print();

    /// Write schedule to file
    void write (string filename);

    /// Read schedule from file
    void read (Tissue *tissue, string filename);

    /// Test scheduler
    void test (Tissue *tissue, int nr);

protected:
    /// Default initialization
    void initialize();

private:
    // List of high accuracy nodes
    list<Node*> *highaccuracy;

    // List of medium accuracy nodes
    list<Node*> *mediumaccuracy;

    // List of accurate nodes
    list<Node*> *accuratenodes;

    // Priority queue of wake-up calls
    priority_queue<Event> *wakeupcalls;
};

#endif
