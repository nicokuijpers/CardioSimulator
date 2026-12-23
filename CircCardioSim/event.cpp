#include <iostream>
#include <fstream>
#include "settings.h"
#include "error.h"
#include "node.h"
#include "event.h"

/*---------------------------------------------------------------+
| Class: Event                                                   |
| Class to store wake-up calls for nodes.                        |
|                                                                |
| Nico Kuijpers, August 7, 2002                                  |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
Event::Event(Time t, Node *n) 
{
    // Set wake-up time
    time = t;

    // Set pointer to node
    node = n;
}


// Destructor
Event::~Event() 
{
    // Nothing
}


// Method to print event information on screen
void Event::print () 
{
    // Write wake-up time on screen
    std::cout << "Wake-up time : " << time << "\t";

    // Write node identification on screen
    std::cout << "Node id : " << node->getId() << "\n";
}

