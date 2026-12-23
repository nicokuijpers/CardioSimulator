#ifndef _CIRCELEMENT_CLASS_
#define _CIRCELEMENT_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"

/*---------------------------------------------------------------+
| Class: CircElement                                             |
| Abstract base class for circulation elements.                  |
|                                                                |
| Nico Kuijpers                                                  |
| August 29, 2008                                                |
| Maastricht University                                          |
+---------------------------------------------------------------*/

class Compliance;

/**
Abstract base class for circulation elements.
*/
class CircElement {

public:
    /// Constructor
    CircElement (string name = CIRCELEMENTNAME);

    /// Virtual destructor
    virtual ~CircElement();

	/// Method to get name of element
	string getElementName() const { return element_name; }

	/// Method to set name of element
	void setElementName (string name);

    /// Abstract method to print state
    virtual void print() = 0;

	/// Abstract method to write specification to file
	virtual void writeSpecification (ostream *file) = 0;

	/// Abstract method to read specification from file
	virtual void readSpecification (Scanner *scanner) = 0;

	/// Abstract method to write configuration to file
	virtual void writeConfiguration (ostream *file) = 0;

	/// Abstract method to read configuration from file
	virtual void readConfiguration (Scanner *scanner, 
	                                list<Compliance*> *compliances) = 0;

    /// Abstract method to write state to file
    virtual void writeState (ostream *file) = 0;

    /// Abstract method to read state from file
    virtual void readState (Scanner *scanner) = 0;

    /// Abstract method to write information to monitor file
    virtual void writeMonitorInfo (ostream *file, int *colnr) = 0;

	/// Abstract method to write state to monitor file
	virtual void writeMonitorState (ostream *file) = 0;

private:
    // Element name
    string element_name;

};

#endif
