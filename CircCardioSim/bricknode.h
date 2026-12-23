#ifndef _BRICK_NODE_CLASS_
#define _BRICK_NODE_CLASS_

#include <iostream>
#include <fstream>
#include "settings.h"
#include "node.h"

/*---------------------------------------------------------------+
| Class: BrickNode                                               |
| Class for brick nodes. Inherits from Node.                     |
|                                                                |
| Nico Kuijpers, December 20, 2000                               |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class for brick nodes.
*/
class BrickNode: public Node {

public:
    /// Constructor
    BrickNode();

    /// Destructor
    ~BrickNode();

    /// Method to compute overlap area between two nodes
    double overlapArea (BrickNode *node);

    /// Method to draw node on display
    void drawNode (Display *display, int color);

    /// Method to check whether node covers a certain position on display
    bool onPosition (int x, int y);

    /// Method to check whether node covers a certain x-position on display
    bool onXPosition (int x);

    /// Method to check whether node covers a certain y-position on display
    bool onYPosition (int y);

    /// Override method to write node information to file
    void writeInfo (ofstream *file);

private:

};

#endif
