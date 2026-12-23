#ifndef _LINE_TISSUE_CLASS_
#define _LINE_TISSUE_CLASS_

#include <list>
#include "specification.h"
#include "communicator.h"
#include "display.h"
#include "node.h"
#include "bricknode.h"
#include "membrane.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: LineTissue                                              |
| Class to store tissue pameters for line tissue.                |
| A line tissue consists of several uncoupled fibers that are    |
| composed of cells of different size.                           |
| Inherits from Tissue.                                          |
|                                                                |
| Nico Kuijpers, July 1, 2004                                    |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class to store tissue parameters for line tissue.
A line tissue consists of several uncoupled fibers that are
composed of cells of different size.
*/
class LineTissue: public Tissue {

public:
    /// Constructor
    LineTissue();

    /// Destructor
    ~LineTissue();

    /// Override  method to create line tissue
    void create (Specification *spec, Control *control, Communicator *comm);

    /// Override method to select node within tissue
    Node *selectNode (Display *display, int color);

private:
    // List of lists of pointers to brick nodes
    list< list<BrickNode*>* > *bricknodes;

};

#endif
