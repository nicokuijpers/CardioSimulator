#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "compliance.h"
#include "circelement.h"
#include "valve.h"

/*---------------------------------------------------------------+
| Class: Valve                                                   |
| Representation of a flow duct where cross-sectional area       |
| depends on flow and transvalvular pressure.                    |
| Inherits from FlowDuct.                                        |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 12, 2008                                             |
| Maastricht University                                          |
+---------------------------------------------------------------*/

// Definition of model constants
const double Valve::rhob    = BLOODDENSITY; // Density of blood
const double Valve::pMargin = VALVEPMARGIN; // Threshold for valve closure

// Definition of velocity threshold for valve opening
const double Valve::vMargin = VALVEVMARGINFACTOR * sqrt(abs(2*pMargin)/rhob);

// Constructor
Valve::Valve (string name)
	: FlowDuct(name)
{
	// Default initialization

	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	Len   = 0.0;      // Length DEBUG: What is Len??

    // Initialize simulation state variables
	AOpen = 0.0;      // Cross-section of open valve
	ALeak = 0.0;      // Cross-section of closed valve
	qDot  = 0.0;      // d/dt Flow
	L     = 0.0;      // Channel length with inertia
}


// Destructor
Valve::~Valve()
{
    // Nothing
}


// Method to set leak of valve
void Valve::setLeak (double leak)
{
	// Adjust cross-section of closed valve
	ALeak = leak * AOpen;
}


// Method to set cross-section of open valve
void Valve::setOpenArea (double area)
{
	// Set cross-section of open valve
	AOpen = area;
}


// Method to compute volume derivatives in neighboring compliances
void Valve::computeVolumeDerivatives (double deltaT)
{
	// Update flow
	// DEBUG: IS THIS THE RIGHT PLACE TO UPDATE FLOW??
	q += deltaT * qDot;

	// Update volume derivatives in proximal compliance
	Prox->subtractOutgoingFlowToValve(q);
	
	// Update volume derivatives in distal compliance
	Dist->addIncomingFlowFromValve(q);
}


// Method to compute flow derivative from pressure drop
void Valve::computeFlowDerivative()
{
	// Declarations
	double Dp;       // Pressure drop over valve
	double DpB;      // Bernouilli pressure drop
	double AFw;      // Forward flow channel area
	double ABw;      // Backward flow channel area
	double AValve;   // Opening area of valve
	double AProx;    // Proximal orifice area
	double ADist;    // Distal orifice area
	double vProx;    // Proximal blood flow velocity
	double vValve;   // Blood flow velocity within valve
	double vDist;    // Distal blood flow velocity

	// Compute pressure drop over valve
	Dp = Prox->getPressureAtEntrance() - Dist->getPressureAtEntrance();

	// Numerical safety for valve opening around flow = 0
	// pMargin is pressure threshold for valve closure (10 Nm-2)
	// vMargin is velocity threshold for valve opening
	
	// Define forward flow channel area
	AFw = 0.0;
	if (q > AOpen*vMargin || Dp > -pMargin)
	{
		AFw = AOpen;
	}

	// Define backward flow channel area
	ABw = 0.0;
	if (q < -ALeak*vMargin || Dp < pMargin)
	{
		ABw = ALeak;
	}

	// Define opening area
	AValve = max(AFw,ABw);

	// Define proximal and distal orifice areas
	AProx = Prox->getArea();
	ADist = Dist->getArea();

	// Compute blood flow velocities
	vProx  = q / AProx;
	vValve = q / AValve;
	vDist  = q / ADist;

	// Narrow outflow area widens with forward flow
	// Compute Bernouilli pressure drop
	DpB = 0.0;
	if (q > AOpen*vMargin)
	{
		DpB = (0.5 * rhob) * max(vValve*vValve - vProx*vProx,0.0);
	}
	if (q < -ALeak*vMargin)
	{
		// DEBUG - BUG FIX times (0.5 * rhob)
		DpB -= (0.5 * rhob) * max(vValve*vValve - vDist*vDist,0.0);
	}

	// Update the length of the channel with inertia
	// Proximal and distal series inertial effects are added to valve inertia
	L = rhob * (Len/AValve + 0.5*(1/sqrt(AProx) + 1/sqrt(ADist)));

	// Update flow derivative
	qDot = (Dp - DpB)/L;
}


// Implement method to print state
void Valve::print()
{
	// Print state of flow duct
	FlowDuct::print();

	// Print specification parameters
	cout << "Len   = " << Len << "\n";

    // Print simulation state
	cout << "AOpen = " << AOpen << "\n";
	cout << "ALeak = " << ALeak << "\n";
	cout << "qDot  = " << qDot << "\n";
	cout << "L     = " << L << "\n";
}


// Implement method to write specificatioin to file
void Valve::writeSpecification (ostream *file)
{
	// Write specification of flow duct
	FlowDuct::writeSpecification(file);

	// Write specification parameters to file
	*file << "Len   : " << Len;
	*file << "\t% Length of valve [m]\n";
}


// Implement method to read specification from file
void Valve::readSpecification (Scanner *scanner)
{
	// Declarations
	string dummy; // Dummy string

	// Read specification of flow duct
	FlowDuct::readSpecification(scanner);

	// Read specification parameter Len
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Len   = scanner->expectDouble();
}


// Implement method to write state to file
void Valve::writeState (ostream *file)
{
	// Write state of flow duct
	FlowDuct::writeState(file);

	// Write state variables to file
	*file << "AOpen : " << AOpen;
	*file << "\t% Cross-section of open valve [m2]\n";
	*file << "ALeak : " << ALeak;
	*file << "\t% Cross-section of closed valve [m2]\n";
	*file << "qDot  : " << qDot;\
	*file << "\t% d/dt Flow [m3/s2]\n";
	*file << "L     : " << L;
	*file << "\t% Channel length with inertia [unit ??]\n";
}


// Implement method to read state from file
void Valve::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read state of flow duct
	FlowDuct::readState(scanner);

	// Read state parameter AOpen
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	AOpen = scanner->expectDouble();

	// Read state parameter ALeak
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	ALeak = scanner->expectDouble();

	// Read state variable qDot
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	qDot = scanner->expectDouble();

	// Read state variable L
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	L = scanner->expectDouble();
}


// Implement method to write information to monitor file
void Valve::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of flow duct
	FlowDuct::writeMonitorInfo(file,colnr);

	// Write information of simulation state variables to file
	*file << "% " << *colnr << ". Cross-section of open valve (AOpen) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Cross-section of closed valve (ALeak) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". d/dt Flow (qDot) [m3/s2]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Channel length with inertia (L) [unit ??]\n";
	(*colnr)++;
}


// Implement method to write state to monitor file
void Valve::writeMonitorState (ostream *file)
{
	// Write state of flow duct
	FlowDuct::writeMonitorState(file);

	// Write state variables to file
	*file << AOpen << "\t" << ALeak << "\t";
	*file << qDot  << "\t" << L     << "\t";
}


// Method to set default parameters for inlet left atrium (ValveLVen)
void Valve::setParValveLVen (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;       // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 1.2156e-004;  // Flow

    // Set simulation state variables of valve
	AOpen = 4.6823e-004;  // Cross-section of open valve
	ALeak = 5.0000e-004;  // Cross-section of closed valve
	qDot  = -0.0027;      // d/dt Flow
	L     = 8.2266e+004;  // Channel length with inertia
}


// Method to set default parameters for mitral valve (ValveLAv)
void Valve::setParValveLAv (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0285;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = -3.8474e-005;  // Flow

    // Set simulation state variables of valve
	AOpen =  1.0000e-003;  // Cross-section of open valve
	ALeak =  1.2394e-004;  // Cross-section of closed valve
	qDot  = -2.1774e-004;  // d/dt Flow
	L     =  2.7338e+005;  // Channel length with inertia
}


// Method to set default parameters for aortic valve (ValveLArt)
void Valve::setParValveLArt (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 6.1035e-007;   // Flow

    // Set simulation state variables of valve
	AOpen =  5.0000e-004;  // Cross-section of open valve
	ALeak =  5.0000e-010;  // Cross-section of closed valve
	qDot  = -2.4105e-007;  // d/dt Flow
	L     =  4.2262e+010;  // Channel length with inertia
}


// Method to set default parameters for inlet right atrium (ValveRVen)
void Valve::setParValveRVen (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 2.0031e-004;   // Flow

    // Set simulation state variables of valve
	AOpen =  4.9250e-004;  // Cross-section of open valve
	ALeak =  5.0000e-004;  // Cross-section of closed valve
	qDot  = -0.0010;       // d/dt Flow
	L     =  8.2637e+004;  // Channel length with inertia
}


// Method to set default parameters for tricuspid valve (ValveRAv)
void Valve::setParValveRAv (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0285;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = -2.5765e-006;  // Flow

    // Set simulation state variables of valve
	AOpen =  1.0000e-003;  // Cross-section of open valve
	ALeak =  6.2523e-005;  // Cross-section of closed valve
	qDot  = -3.5897e-004;  // d/dt Flow
	L     =  5.1047e+005;  // Channel length with inertia
}


// Method to set default parameters for pulmonary valve (ValveRArt)
void Valve::setParValveRArt (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 6.6800e-007;   // Flow

    // Set simulation state variables of valve
	AOpen =  5.0000e-004;  // Cross-section of open valve
	ALeak =  5.0000e-010;  // Cross-section of closed valve
	qDot  = -4.9933e-008;  // d/dt Flow
	L     =  4.2262e+010;  // Channel length with inertia
}


// Method to set default parameters for valve for ASD (ValveASD)
void Valve::setParValveASD (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 4.5396e-010;   // Flow

    // Set simulation state variables of valve
	AOpen =  5.0000e-010;  // Cross-section of open valve
	ALeak =  5.0000e-010;  // Cross-section of closed valve
	qDot  =  1.7011e-009;  // d/dt Flow
	L     =  4.2262e+010;  // Channel length with inertia
}


// Method to set default parameters for valve for VSD (ValveVSD)
void Valve::setParValveVSD (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 4.5974e-010;   // Flow

    // Set simulation state variables of valve
	AOpen =  5.0000e-010;  // Cross-section of open valve
	ALeak =  5.0000e-010;  // Cross-section of closed valve
	qDot  = -3.3072e-010;  // d/dt Flow
	L     =  4.2262e+010;  // Channel length with inertia
}


// Method to set default parameters for valve for DUCT (ValveDUCT)
void Valve::setParValveDUCT (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	Len   = 0.0201;        // Length DEBUG: What is Len??

    // Set simulation state variables of flow duct
	q     = 2.0154e-009;   // Flow

    // Set simulation state variables of valve
	AOpen =  5.0000e-010;  // Cross-section of open valve
	ALeak =  5.0000e-010;  // Cross-section of closed valve
	qDot  = -5.5056e-010;  // d/dt Flow
	L     =  4.2262e+010;  // Channel length with inertia
}