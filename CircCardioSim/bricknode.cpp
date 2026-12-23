#include <iostream>
#include <fstream>
#include <cmath>
#include "settings.h"
#include "defs.h"
#include "error.h"
#include "bricknode.h"

/*---------------------------------------------------------------+
| Class: BrickNode                                               |
| Class for brick nodes. Inherits from MembraneNode.             |
|                                                                |
| Nico Kuijpers, December, 2000                                  |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
BrickNode::BrickNode() 
{
    // Default initialization
    initialize ();
}


// Destructor
BrickNode::~BrickNode() 
{
    // Default destructor Node class
}


// Method to compute overlap between two brick nodes
double BrickNode::overlapArea (BrickNode *node) 
{
    /*------------------------------------------------------------------+
    | Determine whether two nodes are adjacent and compute the area     |
    | of overlap between them. The overlap area will be returned.       |
    | An overlap area of zero means that the two nodes are not adjacent.|
    +------------------------------------------------------------------*/
    // Variable declarations
    double  x1, x2, y1, y2, z1, z2;
    double  l1, l2, w1, w2, h1, h2;
    double  x_area, y_area, z_area;
    double  areasize; 
    int     overlap;

    // Consistency checks
    if (node == NULL) throw Error (ERR_NOTINITIALIZED);

    // Assign help variables
    l1 = ref_length;  l2 = node->ref_length;
    w1 = width;       w2 = node->width;
    h1 = height;      h2 = node->height;
    x1 = posx - 0.5 * l1;  x2 = node->posx - 0.5 * l2;
    y1 = posy - 0.5 * w1;  y2 = node->posy - 0.5 * w2;
    z1 = posz - 0.5 * h1;  z2 = node->posz - 0.5 * h2;

    // Determine whether the two nodes are adjacent
    if ( (x1 <= x2 + l2 + 0.00001) && (x2 <= x1 + l1 + 0.00001) &&
         (y1 <= y2 + w2 + 0.00001) && (y2 <= y1 + w1 + 0.00001) &&
         (z1 <= z2 + h2 + 0.00001) && (z2 <= z1 + h1 + 0.00001) ) 
    {
        // The two nodes could be adjacent
        // Compute area size
        x_area = min(x1+l1,x2+l2) - max(x1,x2);
        y_area = min(y1+w1,y2+w2) - max(y1,y2);
        z_area = min(z1+h1,z2+h2) - max(z1,z2);
        overlap  = 0;
        areasize = 1.0;
        if (x_area > 0.000001) { areasize *= x_area; overlap++; }
        if (y_area > 0.000001) { areasize *= y_area; overlap++; }
        if (z_area > 0.000001) { areasize *= z_area; overlap++; }

        if (overlap < 2) 
        {
            // There is no "surface" between the two nodes
            areasize = 0.0;
        }
        else if (overlap == 3) 
        {
            // the two nodes intersect
            cerr << "WARNING: intersecting brick nodes!\n";
            areasize = 0.0;
        }
    }
    else 
    { 
        // The two nodes are not adjacent
        areasize = 0.0;
    }

    // Return area of overlap
    return (areasize);
}


// Method to check whether node covers a certain position on display
bool BrickNode::onPosition (int x, int y) 
{
    // Check whether position (x,y) is covered by node
    if ( (displayscale * (posx - 0.5 * ref_length) <= x) && 
         (x < displayscale * (posx + 0.5 * ref_length)) &&
         (displayscale * (posy - 0.5 * width)  <= y) && 
         (y < displayscale * (posy + 0.5 * width)) ) 
    {
        // Node covers position (x,y)
        return (true);
    }
    else 
    {
        // Node does not cover position (x,y)
        return (false);
    }
}


// Method to check whether node covers a certain x-position on display
bool BrickNode::onXPosition (int x) 
{
    // Check whether x-position is covered by node
    if ( (displayscale * (posx - 0.5 * ref_length) <= x) && 
         (x < displayscale * (posx + 0.5 * ref_length)) )
    {
        // Node covers position x-position
        return (true);
    }
    else 
    {
        // Node does not cover x-position
        return (false);
    }
}


// Method to check whether node covers a certain y-position on display
bool BrickNode::onYPosition (int y) 
{
    // Check whether y-position is covered by node
    if ( (displayscale * (posy - 0.5 * width)  <= y) && 
         (y < displayscale * (posy + 0.5 * width)) ) 
    {
        // Node covers y-position
        return (true);
    }
    else 
    {
        // Node does not cover y-position
        return (false);
    }
}


// Method to draw node on display
void BrickNode::drawNode (Display *display, int color) 
{
    // Declarations
    int bx, by, bw, bh;

    // No white lines between the nodes
    bx = displayoffsetx + 
         (int) floor(displayscale * (posx - 0.5 * getActLength()));
    by = displayoffsety + 
         (int) floor(displayscale * (posy - 0.5 * getWidth()));
    bw = (int) ceil(displayscale * getActLength());
    bh = (int) ceil(displayscale * getWidth());

    // Adjust box to fit within display
    if (bx < 0) bx = 0;
    if (by < 0) by = 0;
    if (bx + bw > displaywidth)  bw = displaywidth - bx;
    if (by + bh > displayheight) bh = displayheight - by;

    // Draw (filled) box on display
    if (bx < displaywidth && by < displayheight && bw > 0 && bh > 0)
    {
        CALL(display->drawBox(bx,by,bw,bh,color,true),ERR_FUNCERROR);
    }
}


// Override method to write node information to file
void BrickNode::writeInfo (ofstream *file) 
{
    // Write default node information to file
    Node::writeInfo (file);

    // Write specific node information to file
    *file << "% Position (x,y,z)          : ";
    *file << "(" << posx << ", " << posy << ", " << posz << ")\n";
    *file << "% Dimensions (l,w,h)        : ";
    *file << "(" << ref_length << ", " << width << ", " << height << ")\n";
}
