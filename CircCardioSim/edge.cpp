#include <iostream>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "edge.h"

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

// Constructor: default initialization
Edge::Edge() 
{
    // Initialize internal and external conductivity
    intconduct = DEFINTCONDUCT;
    extconduct = DEFEXTCONDUCT;

    // Initialize direction (longitudinal)
    direction = LONGITUDINAL;
}


// Constructor: parameter initialization
Edge::Edge (double intcond, double extcond, int dir) 
{
    // Consistency check
    if (dir != LONGITUDINAL && dir != TRANSVERSE && dir != TRANSMURAL)
    {
        // Error: wrong direction
        cerr << "ERROR: Wrong direction for edge\n";
        throw Error(ERR_PARAMETER);
    }

    // Initialize internal and external conductivity
    intconduct = intcond;
    extconduct = extcond;

    // Initialize direction (longitudinal, transverse or transmural)
    direction = dir;
}


// Destructor
Edge::~Edge() 
{
    // Nothing
}


// Virtual method to set internal conductivity
void Edge::setIntConduct (double conduct) 
{
    // Set internal conductivity
    intconduct = conduct;
}


// Virtual method to set external conductivity
void Edge::setExtConduct (double conduct) 
{
    // Set external conductivity
    extconduct = conduct;
}


// Virtual method to scale internal conductivity
void Edge::scaleIntConduct (double factor) 
{
    // Scale internal conductivity
    intconduct = factor * intconduct;
}


// Virtual method to scale external conductivity
void Edge::scaleExtConduct (double factor) 
{
    // Scale external conductivity
    extconduct = factor * extconduct;
}


// Virtual method to set stretch ratio
void Edge::setStretch (double value)
{
    // DEBUG: Print warning message
    cerr << "WARNING: Method setStretch() not implemented for ";
    cerr << "base class Edge!\n";
}


// Method to set longitudinal direction
void Edge::setLongitudinal()
{
    // Set longitudinal direction
    direction = LONGITUDINAL;
}


// Method to set transverse direction
void Edge::setTransverse()
{
    // Set transverse direction
    direction = TRANSVERSE;
}


// Method to set transmural direction
void Edge::setTransmural()
{
    // Set transmural direction
    direction = TRANSMURAL;
}


// Method to print conductivities and direction on screen
void Edge::print() 
{
    // Print internal and external conductivity
    cout << "internal conductivity : " << intconduct << "\n";
    cout << "external conductivity : " << extconduct << "\n";

    // Print direction of edge
    switch (direction)
    {
        case LONGITUDINAL:
            cout << "longitudinal direction\n";
            break;
        case TRANSVERSE:
            cout << "transverse direction\n";
            break;
        case TRANSMURAL:
            cout << "transmural direction\n";
            break;
        default:
            cout << "wrong direction\n";
            break;
    }
}


// Method to write state to file
void Edge::writeState (ostream *file)
{
    // Write internal and external conductivity to file
    *file << intconduct << "\t" << extconduct << "\t";

    // Write direction w.r.t fiber direction to file
    switch (direction)
    {
        case LONGITUDINAL:
            // Longitudinal direction
            *file << "L\n";
            break;
        case TRANSVERSE:
            // Transverse direction
            *file << "T\n";
            break;
        case TRANSMURAL:
            // Transmural direction
            *file << "U\n";
            break;
        default:
            // Longitudinal direction
            *file << "L\n";
            break;
    }
}


// Method to read state from file
void Edge::readState (Scanner *scanner)
{
    // Read internal and external conductivity from file
    intconduct = scanner->expectDouble();
    extconduct = scanner->expectDouble();

    // Read direction w.r.t. fiber direction from file
    string s = scanner->expectString();
    if (s == "L")
    {
        // Longitudinal direction
        direction = LONGITUDINAL;
    }
    else if (s == "T")
    {
        // Transverse direction
        direction = TRANSVERSE;
    }
    else if (s == "U")
    {
        // Transmural direction
        direction = TRANSMURAL;
    }
    else
    {
        // Error
        cerr << "ERROR: Direction L, T or U expected\n";
        direction = LONGITUDINAL;
    }
}

