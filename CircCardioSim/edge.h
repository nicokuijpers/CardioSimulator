#ifndef _EDGE_CLASS_
#define _EDGE_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"

/*---------------------------------------------------------------+
| Class: Edge                                                    |
| Base class for edges.                                          |
|                                                                |
| Nico Kuijpers, November 9, 2000                                |
|                                                                |
| Resistances replaced by conductivities.                        |
| Longitudinal / transverse direction.                           |
| Nico Kuijpers, April 15, 2003                                  |
|                                                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Base class for edges.
*/
class Edge {

public:
    /// Constructor: default initialization
    Edge();

    /// Constructor: parameter initialization
    Edge (double intcond, double extcond, int dir);

    /// Virtual destructor
    virtual ~Edge();

    /// Virtual method to set internal conductivity
    virtual void setIntConduct (double conduct);

    /// Virtual method to set external conductivity
    virtual void setExtConduct (double conduct);

    /// Virtual method to scale internal conductivity
    virtual void scaleIntConduct (double factor);

    /// Virtual method to scale external conductivity
    virtual void scaleExtConduct (double factor);

    /// Virtual method to set stretch ratio
    virtual void setStretch (double value);

    /// Set longitudinal direction
    void setLongitudinal();

    /// Set transverse direction
    void setTransverse();

    /// Set transmural direction
    void setTransmural();

    /// Get internal conductivity
    double getIntConduct() { return intconduct; }

    /// Get external conductivity
    double getExtConduct() { return extconduct; }

    /// Check whether edge lies in longitudinal direction
    bool isLongitudinal() { return direction == LONGITUDINAL; }

    /// Check whether edge lies in transverse direction
    bool isTransverse() { return direction == TRANSVERSE; }

    /// Check whether edge lies in transverse direction
    bool isTransmural() { return direction == TRANSMURAL; }

    /// Virtual method to print conductivities and direction on screen
    virtual void print();

    /// Virtual method to write state to file
    virtual void writeState (ostream *file);

    /// Virtual method to read state from file
    virtual void readState (Scanner *scanner);

private:
    // Internal and external conductivity
    double intconduct, extconduct;

    // Direction of edge: longitudinal, transverse or transmural
    int direction;
};

#endif
