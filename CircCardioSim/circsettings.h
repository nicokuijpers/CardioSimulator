#ifndef _CIRCSETTINGS_DEF_
#define _CIRCSETTINGS_DEF_

#include <string>
#include "settings.h"

/*---------------------------------------------------------------+
| circsettings.h                                                 |
| Include file for simulation settings for heart and circulation.|
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| August 29, 2008                                                |
| Maastricht University                                          |
+---------------------------------------------------------------*/

/*----- Define TwinBubble ----*/
#define TWINBUBBLE   // Use TwinBubble computation when defined

/*----- Default settings for simulation control parameters -----*/
const Time CIRCADAPTTIMESTEP =    1000;  // Adaptation time step
const Time CIRCMONTIMESTEP   =     100;  // Monitor time step
const Time CIRCSTARTMONTIME  =       0;  // Start monitor time

/*----- Default settings for input/output file names ----*/
const string CIRCFILENAME        = "circulation.par";
const string CIRCSPECFILENAME    = "circulation.spc";
const string CIRCCONFIGFILENAME  = "circulation.cfg";
const string CIRCSTATEFILENAME   = "circulation.sim";
const string CIRCOUTPUTFILENAME  = "circulationoutput";

/*----- Default settings for circulation elements -----*/
const string CIRCELEMENTNAME     = "Default";

/*----- File extensions (C style) -----*/
#define PAREXT ".par"   // Extension for circulation parameters file
#define SPCEXT ".spc"   // Extension for specification file
#define CFGEXT ".cfg"   // Extension for configuration file
#define MONEXT ".mon"   // Extension for monitor file
#define ADPEXT ".adp"   // Extension for adaptation file
#define SIMEXT ".sim"   // Extension for simulation status file

/*----- Specification parameters for circulation -----*/
const int    NRCIRCELEMENTS      = 21;           // Number of circ elements
const double BLOODDENSITY        = 1050.0;       // Density of blood
const double SACKPRESSADAPT      = 500.0;        // Sack adaptation parameter
const double SACKSTIFFNESS       = 10.0;         // Pericardial sack stiffness
const double MITRALLEAKPAR       = 5e-4;         // Mitral leak parameter
const double MITRALLEAKFACTOR    = 0.2;          // Mitral leak factor
const double MITRALLEAKMIN       = 1e-6;         // Minimum mitral leak
const double TRICUSPIDLEAKPAR    = 5e-4;         // Tricuspid leak parameter
const double TRICUSPIDLEAKFACTOR = 0.2;          // Tricuspid leak factor
const double TRICUSPIDLEAKMIN    = 1e-6;         // Minimum tricuspid leak
const double VALVEPMARGIN        = 10.0;         // Threshold for valve closure
const double VALVEVMARGINFACTOR  = 0.01;         // Factor valve velocity thresh
const double SEPTUMVENTRICLETAU  = 0.01;         // Tau for TriSeg computation
const double LREFDEFAULT         = 0.0329;       // LRef for TriSeg computation
const double LSREF               = 2.0;          // Reference sarcomere length

/*----- Criterium for adaptation -----*/
const double ERRFLOWCRITERIUM    = 0.05;         // Criterium for stationary flow

/*----- Define size of vectors for adaptation -----*/
const int ADAPTVECTORSIZE = 1000;

/*----- Flags for adaptation to exercise -----*/
const bool ADAPT_WV = true;  // Adaptation of wall volume
const bool ADAPT_SL = true;  // Adaptation of sarcomere length
const bool ADAPT_WA = true;  // Adaptation of wall area

#endif
