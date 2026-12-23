#ifndef _BLOCK_TISSUE_CLASS_
#define _BLOCK_TISSUE_CLASS_

#include "settings.h"
#include "specification.h"
#include "configuration.h"
#include "display.h"
#include "communicator.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: BlockTissue                                             |
| Class to store tissue pameters for block tissue.               |
| All nodes have equal length, width and height.                 |
| Inherits from Tissue.                                          |
|                                                                |
| Nico Kuijpers, July 30, 2002                                   |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class to store tissue parameters for block tissue.
A block tissue may be a hierarchical simulation graph.
At each level all nodes have equal length, width and height.
*/
class BlockTissue: public Tissue {

public:
    /// Constructor
    BlockTissue();

    /// Destructor
    ~BlockTissue();

    /// Override method to create block tissue
    void create (Specification *spec, Control *control, Communicator *comm);

    /// Override method to configure spiral
    void configureSpiral (Specification *spec);

    /// Override method to select node within tissue
    Node *selectNode (Display *display, int color);

private:

};

#endif
