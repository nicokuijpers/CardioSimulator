#ifndef _EVENT_CLASS_
#define _EVENT_CLASS_

#include <iostream>
#include <fstream>
#include "settings.h"
// #include "node.h"

/*---------------------------------------------------------------+
| Class: Event                                                   |
| Class to store wake-up calls for nodes.                        |
|                                                                |
| Nico Kuijpers, August 7, 2002                                  |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Node;

/**
Class to store wake-up calls for nodes.
*/
class Event {

public:
    /// Constructor
    Event (Time t, Node *n);

    /// Destructor
    ~Event();

    /// Get wake-up time
    Time getTime() const { return time; }

    /// Get pointer to node
    Node *getNode() const { return node; }

    /** Boolean operator < to determine relative priority of two events;
        smaller wake-up time means higher priority.
    */
    bool operator<(const Event& event) const { return time > event.time; }

    /// Print event information on screen
    void print();

private:
    // Wake-up time
    Time time;

    // Pointer to node
    Node *node;
};

#endif
