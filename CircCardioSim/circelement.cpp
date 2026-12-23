#include <iostream>
#include <string>
#include <cmath>
#include "circsettings.h"
#include "error.h"
#include "scanner.h"
#include "circelement.h"

/*---------------------------------------------------------------+
| Class: CircElement                                             |
| Abstract base class for circulation elements.                  |
|                                                                |
| Nico Kuijpers                                                  |
| August 29, 2008                                                |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
CircElement::CircElement (string name)
{
	// Set name of circulation element
	setElementName(name);
}


// Virtual destructor
CircElement::~CircElement()
{
    // Nothing
}


// Method to set name of element
void CircElement::setElementName (string name)
{
    // Set name of element
    element_name = string(name);
}

 