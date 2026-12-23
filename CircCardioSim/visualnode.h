#ifndef _VISUAL_NODE_CLASS_
#define _VISUAL_NODE_CLASS_

#include <iostream>
#include <fstream>
#include "settings.h"
#include "node.h"

/*---------------------------------------------------------------+
| Class: VisualNode                                              |
| Class for visual nodes to be used together with 3D Visual      |
| display.                                                       |
| Inherits from Node.                                            |
|                                                                |
| Nico Kuijpers, July 9, 2001                                    |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class for visual nodes to be used together with 3D Visual display.
*/
class VisualNode: public Node {

public:
    /// Constructor
    VisualNode();

    /// Destructor
    ~VisualNode();

    /// Method to draw node on display
    void drawNode (Display *display, int color);

    /// Method to check whether node covers a certain position on display
    bool onPosition (int x, int y);

    /// Override method to write node information to file
    void writeInfo (ofstream *file);

private:

};

#endif
