#ifndef _BRICK_TISSUE_CLASS_
#define _BRICK_TISSUE_CLASS_

#include <list>
#include "specification.h"
#include "communicator.h"
#include "display.h"
#include "node.h"
#include "bricknode.h"
#include "membrane.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: BrickTissue                                             |
| Class to store tissue pameters for brick tissue.               |
| Inherits from Tissue.                                          |
|                                                                |
| Nico Kuijpers, August 19, 2003                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class to store tissue parameters for brick tissue.
*/
class BrickTissue: public Tissue {

public:
    /// Constructor
    BrickTissue();

    /// Destructor
    ~BrickTissue();

    /// Override method to create brick tissue
    void create (Specification *spec, Control *control, Communicator *comm);

    /// Override method to select node within tissue
    Node *selectNode (Display *display, int color);

private:
    // List of lists of pointers to brick nodes
    list< list<BrickNode*>* > *bricknodes;

};

#endif
