#include <iostream>
#include <cmath>
#include <list>
#include "settings.h"
#include "defs.h"
#include "error.h"
#include "visualnode.h"

/*---------------------------------------------------------------+
| Class: VisualNode                                              |
| Class for visual nodes to be used together with 3D Visual      |
| display.                                                       |
| Inherits from Node.                                            |
|                                                                |
| Nico Kuijpers, December, 2001                                  |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
VisualNode::VisualNode() 
{
    // Default initialization
    initialize ();
}


// Destructor
VisualNode::~VisualNode() 
{
    // Default destructor Node class
}


// Method to check whether node covers a certain position on display
bool VisualNode::onPosition (int x, int y) 
{
    // DEBUG: TO BE IMPLEMENTED FOR VISUAL NODES
    // Check whether position (x,y) is covered by node
    // Node does not cover position (x,y)
    return (false);
}


// Method to draw node on display
void VisualNode::drawNode (Display *display, int color) 
{
    // DEBUG: TO BE IMPLEMENTED FOR VISUAL NODES
    // Draw node on 3D visual display
    // display->drawNode(getId(),color);
}


// Override method to write node information to file
void VisualNode::writeInfo (ofstream *file)
{
    // Write default node information to file
    Node::writeInfo (file);

    // Write specific node information to file
    *file << "% Position (x,y,z)     : ";
    *file << "(" << posx << "," << posy << "," << posz << ")\n";
    *file << "% Dimensions (l,w,h)   : ";
    *file << "(" << ref_length << "," << width << "," << height << ")\n";
}

