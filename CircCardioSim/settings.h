#ifndef _SETTINGS_DEF_
#define _SETTINGS_DEF_

#include <string>
#include <vector>

/************************************************************************/
/*                                                                      */
/* settings.h:  Include file for simulation settings.                   */
/*                                                                      */
/* Nico Kuijpers, August 28, 2000                                       */
/* Eindhoven University of Technology                                   */
/*                                                                      */
/* Updated for C++ implementation: 13 October 2000.                     */
/*                                                                      */
/************************************************************************/


/*----- Use namespace std for cin, cout, cerr, string, etc. -----*/
using namespace std;

/*----- Define type for simulation time (microseconds) -----*/
typedef int Time;

/*----- Define types for nodes -----*/
typedef int NodeType;

/*----- Define types for membrane behaviours -----*/
typedef int MemType;

/*----- Define state for membrane behaviours -----*/
typedef int MemState;

/*----- Define type for node identification number -----*/
typedef unsigned long int NodeId;

/*----- Define point in 3D space -----*/
typedef struct point {
    double xpos;  // x-position 
    double ypos;  // y-position 
    double zpos;  // z-position
} Point;

/*----- Define triangle of three points -----*/
typedef struct triangle {
    int id1;      // First point id
    int id2;      // Second point id
    int id3;      // Third point id
} Triangle;

/*----- Define struct to communicate node state -----*/
typedef struct node_state {
    NodeId id;    // Node identification number
    int    layer; // Layer in simulation graph
    int    level; // Level in hierarchical simulation graph
    double vmem;  // Membrane potential
    double vint;  // Internal potential
    double vext;  // External potential
    int    acc;   // Simulation accuracy
} NodeState;

/*----- Define floating point precision for output files -----*/
const int PRECISION    =  8;  // Precision is 8 digits for output files
const int LOGPRECISION = 16;  // Precision is 16 digits for log files

/*----- Shift internal and external potential each 0.1 ms ------*/
const bool SHIFTPOTENTIALS = true;  // Shift potentials when true

/*----- Settings when implicit scheme is used each large time step -----*/
const bool   IMPLICIT    = false;  // Use implicit scheme when true
const double MAXDIFFVMEM = 0.0001; // Stop criterium for implicit scheme

/*----- Upper bounds to control memory usage -----*/
const int MAXNRNODES         =  1000000; // Maximum number of nodes in graph
const int MAXNREDGES         =  3000000; // Maximum number of edges in graph
const int MAXNRTISSUETYPES   =       16; // Maximum number of tissue types
const int MAXNRTISSUES       =        5; // Maximum number of tissues
const int MAXNRLAYERS        =       11; // Maximum number of layers in graph
const int MAXNRLEVELS        =        4; // Maximum number of levels in graph
const int MAXNRLOOKUPTABLES  =       20; // Maximum number of look-up tables
const int MAXNRACCURATENODES =       20; // Maximum number of accurate nodes
const int MAXNRCHILDNODES    =      100; // Maximum number of child nodes

/*----- Constants for parallel implementation -----*/
const int ROOTID           =     0;  // Processor identification of root proc
const int NOSUBSCRIPTIONS  =     0;  // No processors subscribed
const int NEXTPROC         =     1;  // Next processor in ring subscribed
const int PREVPROC         =     2;  // Previous processor in ring subscribed
const int NORTHPROC        =     4;  // Northern processor in torus subscribed
const int EASTPROC         =     8;  // Eastern processor in torus subscribed
const int SOUTHPROC        =    16;  // Southern processor in torus subscribed
const int WESTPROC         =    32;  // Western processor in torus subscribed
const int RINGPROC         =    64;  // At least one ring processor subscribed
const int TORUSPROC        =   128;  // At least one torus processor subscribed
const int MAXMESSAGELENGTH = 50000;  // Maximum nr of node states in message
const int DEFTAG           =     0;  // Default tag for MPI message
const int MAX_RCV          =  1024;  // Maximum number of bytes to be received

/*----- Constants for extra iterations to update potentials -----*/
const int    MAXNRITER = 10;   // Default maximum number of extra iterations
const int    MEDNRITER =  5;   // Default medium number of extra iterations
const int    MINNRITER =  1;   // Default minimum number of extra iterations
const double ITERFACTOR = 0.2; // Default iteration factor (Jacobi iterations)

/*----- Influence of adjacent nodes on membrane current -----*/
const double MEMCURFACTOR = 0.0;  // Default membrane current factor

/*----- Tolerance for iterative methods -----*/
const double MAXTOLERANCE  = 1.0E-03;  // Tolerance for maximum error
const double AVERTOLERANCE = 1.0E-03;  // Tolerance for average error

/*----- Initial conductivity factor when node is not connected -----*/
const double CONDUCTFACTOR = 1.0;

/*----- Offset for child node id's -----*/
const NodeId OFFSET_CHILDNODE_ID = 1000000000; 

/*----- Maximum identification number (double) -----*/
const double MAX_NODE_ID = 4.0E09;

/*----- Display settings -----*/
#define DISPLAY "default" // Default display
const int WINDOW_X = 20;  // Default x-position of display on screen
const int WINDOW_Y = 20;  // Default y-position of display on screen
const int ICON_X   = -1;  // Default x-position of display icon on screen
const int ICON_Y   = -1;  // Default y-position of display icon on screen

/*----- Commonly used colors in color table -----*/
const int BLUE    = 11;
const int CYAN    = 69;
const int GREEN   = 126;
const int YELLOW  = 183;
const int ORANGE  = 212;
const int RED     = 241;
const int MAGENTA = 253;
const int BLACK   = 254;
const int WHITE   = 255;

/*----- Settings for color look-up table -----*/
const double COLORTABLEDX = 0.8;

/*----- Node types (a node can be multiple types at the same time) -----*/
const NodeType NODE         =    0;   // Default node
const NodeType STIMNODEA    =    1;   // Stimulation node A
const NodeType STIMNODEB    =    2;   // Stimulation node B
const NodeType STIMNODEC    =    4;   // Stimulation node C
const NodeType SEMIDEADNODE =    8;   // Dead node: internal domain discoupled
const NodeType FULLDEADNODE =   16;   // Dead node: both domains discoupled
const NodeType REFRACNODE   =   32;   // Refractory node
const NodeType REENTRYNODE  =   64;   // Reentry node
const NodeType MONITORNODE  =  128;   // Monitor node
const NodeType SINUSNODE    =  256;   // Sinus node
const NodeType ACCURATENODE =  512;   // Accurate node
const NodeType ANODALNODE   = 1024;   // Anodal node (defibrillation)
const NodeType CATHODALNODE = 2048;   // Cathodal node (defibrillation)

/*----- Colors to display node types -----*/
const int DEFAULTNODECOLOR  = BLUE;    // Default node color
const int STIMNODEACOLOR    = RED;     // Stimulation node A color
const int STIMNODEBCOLOR    = ORANGE;  // Stimulation node B color
const int STIMNODECCOLOR    = YELLOW;  // Stimulation node C color
const int SEMIDEADNODECOLOR = CYAN;    // Semi-dead node color
const int FULLDEADNODECOLOR = BLACK;   // Full-dead node color
const int REFRACNODECOLOR   = YELLOW;  // Refractory node color
const int REENTRYNODECOLOR  = CYAN;    // Reentry node color
const int MONITORNODECOLOR  = WHITE;   // Monitor node color
const int SINUSNODECOLOR    = ORANGE;  // Sinus node color
const int ACCURATENODECOLOR = GREEN;   // Accurate node color
const int ANODALNODECOLOR   = YELLOW;  // Anodal node color
const int CATHODALNODECOLOR = ORANGE;  // Cathodal node color

/*----- Tissue types -----*/
const int ATRIALMUSCLE   = 0; // Atrial muscle tissue type
const int SINOATRIALNODE = 1; // Sino-atrial node tissue type

/*----- Longitudinal, transverse and transmural direction of edges -----*/
const int LONGITUDINAL = 1;   // Longitudinal direction
const int TRANSVERSE   = 0;   // Transverse direction
const int TRANSMURAL   = 2;   // Transmural direction

/*----- Default display settings -----*/
const double DISPLAYSCALE       = 1000.0; // Scale: 0.01 cm tissue is 10 pixels
const double DISPLAYZOOM        =    1.0; // Zoom factor (1.0 means no zoom)
const double DISPLAYCENTERX     =    0.5; // X-position of display center
const double DISPLAYCENTERY     =    0.5; // Y-position of display center
const bool   UPDATENODEPOSITION =  false; // Update position of nodes

/*----- Reserved space for color table on right side of display -----*/
const int COLORTABLEWIDTH  = 100;  // Width of rectangle is 100 pixels
const int COLORTABLEHEIGHT = 300;  // Height of rectangle is 300 pixels

/*----- Default settings for simulation control parameters -----*/
const Time   DEFSTARTTIME         =       0;
const Time   DEFTOTALTIME         =  100000;
const Time   DEFDISPLAYTIMESTEP   =    1000;
const Time   DEFSAVETIMESTEP      =   10000;
const Time   DEFACTTIMESTEP       =  100000;
const Time   DEFLOGTIMESTEP       =  100000;
const Time   DEFSTARTMONITORTIME  =       0;
const string DEFSPECNAME          = "input.spc";
const string DEFCONFIGNAME        = "input.cfg";
const string DEFSIMGRAPHNAME      = "simulation_graph";
const string DEFMESHFILENAME      = "input.tri";
const string DEFSTATEFILENAME     = "input.sim";
const string DEFLOGFILENAME       = "input.log";
const string DEFLUTFILENAME       = "input.lut";
const string DEFRICEMODELFILENAME = "ricemodel.typ";
const string DEFOUTPUTNAME        = "output";

/*----- Default settings for tissue dimensions (cm) -----*/
const double DEFTISSUELENGTH   =  1.0;  // 1.0 cm
const double DEFTISSUEWIDTH    =  0.5;  // 0.5 cm
const double DEFTISSUEHEIGHT   =  0.1;  // 0.1 cm
const int    DEFBRICKWALLSTART =  2;

/*----- Default value for tissue thickness -----*/
const double TISSUETHICKNESS = 1.0;

/*----- Default value for tissue stiffness -----*/
const double TISSUESTIFFNESS = 1.0;

/*----- Default dimensions for nodes (cm) -----*/
const double NODELENGTH_MIN   =  0.008;    // 0.0080 cm =  80 mu
const double NODELENGTH_MAX   =  0.012;    // 0.0120 cm = 120 mu
const double NODELENGTH_AVER  =  0.01;     // 0.0100 cm = 100 mu
const double NODELENGTH_VAR   =  0.001;    // 0.0010 cm =  10 mu
const double NODEWIDTH_MIN    =  0.0016;   // 0.0016 cm =  16 mu
const double NODEWIDTH_MAX    =  0.0016;   // 0.0016 cm =  16 mu
const double NODEWIDTH_AVER   =  0.0016;   // 0.0016 cm =  16 mu
const double NODEWIDTH_VAR    =  0.0;      // No variance in node width
const double NODEHEIGHT_MIN   =  0.0016;   // 0.0016 cm =  16 mu
const double NODEHEIGHT_MAX   =  0.0016;   // 0.0016 cm =  16 mu
const double NODEHEIGHT_AVER  =  0.0016;   // 0.0016 cm =  16 mu
const double NODEHEIGHT_VAR   =  0.0;      // No variance in node height
const double NODERADIUS_MIN   =  0.0;      // Not used
const double NODERADIUS_MAX   =  0.0;      // Not used
const double NODERADIUS_AVER  =  0.0;      // Not used
const double NODERADIUS_VAR   =  0.0;      // Not used
const double MEMBRANESURFACE  =  0.000512; // 0.01 * 0.0016 * 0.0016 * 2000.0 

/*----- Default conductivities and surface to volume ratio -----*/
const double DEFINTCONDUCT       = 1.0;  // Internal conductivity for edge
const double DEFEXTCONDUCT       = 1.0;  // External conductivity for edge
const double LONGINTCONDUCT      = 0.4;  // Longitudinal internal conductivity
const double TRANSINTCONDUCT     = 0.4;  // Transverse  internal conductivity
const double TRANSMURINTCONDUCT  = 0.4;  // Transmural  internal conductivity
const double LONGEXTCONDUCT      = 0.4;  // Longitudinal external conductivity
const double TRANSEXTCONDUCT     = 0.4;  // Transverse external conductivity
const double TRANSMUREXTCONDUCT  = 0.4;  // Transmural external conductivity
const double MEMBRANECAPACITANCE = 1.0;  // Membrane capacitance
const double MEMBRANERATIO    = 2000.0;  // Membrane surface to volume ratio
const double GAPJUNCRATIO        = 0.6;  // Gap junc resist / internal resist

/*----- Initial values for node state -----*/
const double INITMEMCUR   =      0.0;  // Initial membrane current
const double INITINTCUR   =      0.0;  // Initial internal node current
const double INITEXTCUR   =      0.0;  // Initial external node current
const double INITMEMPOT   =  -81.051;  // Initial membrane potential (mV)
const double INITINTPOT   =  -81.051;  // Initial internal potential (mV)
const double INITEXTPOT   =        0;  // Initial external potential (mV)
const double INITMEMPOTSA =    -59.0;  // Initial sinus membrane potential (mV)
const double INITINTPOTSA =    -59.0;  // Initial sinus internal potential (mV)
const double INITEXTPOTSA =      0.0;  // Initial sinus external potential (mV)
const Time INITLASTACTIVE = -1000000;  // Node was active 1 sec before start
const Time INITLASTUPDATE =       -1;  // Node was updated 1 ms before start
const Time INITAPTIME     =  1000000;  // Last AP was 1 sec before start

/*----- Standard values for membrane potential -----*/
const double THRESHOLDVAL =  -60.0; // Threshold value: -60 mV
const double RELTHRESHOLD =   10.0; // Relative threshold value: 10 mV
const double ACTIVEVAL    =   20.0; // Action potential: 20 mV
const double MINNODEVAL   = -100.0; // Minimum value for nodes in mV
const double MAXNODEVAL   =   50.0; // Maximum value for nodes in mV

/*----- Constants for computing membrane currents using look-up tables -----*/
const double APFACTOR         = -0.000015; // Factor to estimate AP
const double EXCITABLEFACTOR  =  0.5;      // Influence when excitable
const double REFRACTORYFACTOR =  0.5;      // Influence when refractory

/*----- Choices for displaying state of nodes -----*/
const int DISPLAYSTATE           =  0;  // Display state of node
const int DISPLAYMEMPOT          =  1;  // Display membrane potential
const int DISPLAYINTPOT          =  2;  // Display internal potential
const int DISPLAYEXTPOT          =  3;  // Display external potential
const int DISPLAYMEMCUR          =  4;  // Display membrane current
const int DISPLAYINTCUR          =  5;  // Display internal current
const int DISPLAYEXTCUR          =  6;  // Display external current
const int DISPLAYFORCE           =  7;  // Display force
const int DISPLAYSTRETCH         =  8;  // Display stretch
const int DISPLAYSARCOMERELENGTH =  9;  // Display sarcomere length
const int DISPLAYCALCIUM         = 10;  // Display calcium concentration
const int DISPLAYACCURACY        = 11;  // Display simulation accuracy

/*----- Bounds for displaying maximum difference in membrane potential -----*/
const double MINDIFFMEMPOT = 0.15;  // Lower bound
const double MAXDIFFMEMPOT = 0.30;  // Upper bound

/*----- Bounds for visualisation of potentials -----*/
const double MINVISMEMPOT = -82.0;  // Minimum visual value membrane potential
const double MAXVISMEMPOT =   0.0;  // Maximum visual value membrane potential
const double MINVISINTPOT = -82.0;  // Minimum visual value internal potential
const double MAXVISINTPOT =   0.0;  // Maximum visual value internal potential
const double MINVISEXTPOT =  -8.0;  // Minimum visual value external potential
const double MAXVISEXTPOT =   8.0;  // Maximum visual value external potential

/*----- Bounds for visualisation of currents -----*/
const double MINVISMEMCUR =  -5.0;  // Minimum visual value membrane current
const double MAXVISMEMCUR =   5.0;  // Maximum visual value membrane current
const double MINVISINTCUR =  -5.0;  // Minimum visual value internal current
const double MAXVISINTCUR =   5.0;  // Maximum visual value internal current
const double MINVISEXTCUR =  -5.0;  // Minimum visual value external current
const double MAXVISEXTCUR =   5.0;  // Maximum visual value external current

/*----- Bounds for visualisation of force and stretch -----*/
const double MINVISFORCE   = 0.0; // Minimum visual value for force (mN)
const double MAXVISFORCE   = 1.0; // Maximum visual value for force (mN)
const double MINVISSTRETCH = 1.0; // Minimum visual value for stretch
const double MAXVISSTRETCH = 2.0; // Maximum visual value for stretch

/*----- Bounds for visualisation of error -----*/
const double MINVISERROR    =     0;     // Minimum visual value error
const double MAXVISERROR    =   100;     // Maximum visual value error
const double FACTORVISERROR = 10000;     // Factor for visualisation of error

/*----- Bounds for visualisation of membrane surface -----*/
const double MINVISMEMSURF =  0.0;    // Minimum visual value membrane surface
const double MAXVISMEMSURF =  0.001;  // Maximum visual value membrane surface

/*----- Bounds for visualisation of total (active) work -----*/
const double MINVISTOTALWORK  =  0.0; // Minimum visual value total work
const double MAXVISTOTALWORK  =  1.0; // Maximum visual value total work
const double MINVISACTIVEWORK = -1.0; // Minimum visual value active work
const double MAXVISACTIVEWORK =  1.0; // Maximum visual value active work

/*----- Polarization states for membrane behaviour -----*/
const int EXCITABLE  = 0;   // Membrane is excitable
const int REFRACTORY = 1;   // Membrane is refractory
const int ACTIVE     = 2;   // Active membrane state
const int INACTIVE   = 3;   // Inactive membrane state

/*----- Event driven simulation -----*/
const int MINACCURACY        =      0;  // Minimum accuracy level
const int LOWACCURACY        =      0;  // Low accuracy level
const int MEDIUMACCURACY     =      1;  // Medium accuracy level
const int HIGHACCURACY       =      2;  // High accuracy level
const int COMPOUNDMAXACCURACY=      5;  // Maximum accuracy level for compounds
const int ACCURATEACCURACY   =      9;  // Accuracy level for accurate nodes
const int MAXACCURACY        =     10;  // Maximum accuracy level
const Time SMALLTIMESTEP     =     10;  // Small simulation time step: 0.01 ms
const Time MEDIUMTIMESTEP    =    100;  // Medium simulation time step: 0.1 ms
const Time LARGETIMESTEP     =    100;  // Large simulation time step: 0.1 ms
const Time SMALLMEMTIMESTEP  =     10;  // Small membrane time step: 0.01 ms
const Time MEDIUMMEMTIMESTEP =    100;  // Medium membrane time step: 0.1 ms
const Time LARGEMEMTIMESTEP  =   1000;  // Large membrane time step: 1 ms
const Time MECHANICSTIMESTEP =    100;  // Mechanics time step: 0.1 ms
const Time COMPTIMESTEP      =    100;  // Time step to write computation data: 0.1 ms
const Time MINACCURATETIME   =  50000;  // Min time high acc period for mem
const Time MAXACCURATETIME   = 150000;  // Max time high acc period for node
const Time MAXSTIMTIME       =   1000;  // Maximum stimulation time 1 ms
const double DELTATMAX       =   0.25;  // Default maximum time step: 0.25 ms
const double LOWMEMPOT       =  -75.0;  // Low membrane potential for level 0

/*----- AP times when simulation accuracy changes (atrium) -----*/
const Time HIGHACCURACYAPTIME        =  2000;  // Change to high accuracy
const Time MEDIUMACCURACYAPTIME      = 27700;  // Change to medium accuracy
const Time LOWACCURACYAPTIME         = 91230;  // Change to low accuracy

/*----- AP times when simulation accuracy changes (ventricle)-----*/
const Time HIGHACCURACYAPTIMEVENTR   =  2000;  // Change to high accuracy
const Time MEDIUMACCURACYAPTIMEVENTR = 27700;  // Change to medium accuracy
const Time LOWACCURACYAPTIMEVENTR    = 91230;  // Change to low accuracy

/*----- Simulation states for fast Beeler-Reuter membrane behaviour -----*/
const int ACCURATE    = 0;   // Accurate simulation state
const int NONACCURATE = 1;   // Non-accurate simulation state

/*----- Refractory period (microseconds) -----*/
const Time MINREFRACPERIOD = 100000;  // Minimum length of refractory period
const Time REFRACPERIOD    = 300000;  // Default length of refractory period

/*----- Default stimulation time for stimulation nodes -----*/
const Time DEFSTIMTIME     = 1000;    // Default value: 1 ms 
const Time DEFSTIMINTERVAL = 400000;  // Default value: 400 ms

/*----- Default stimulation time for sino-atrial node -----*/
const Time DEFSINUSTIME     = 1000;    // Default value: 1 ms
const Time DEFSINUSINTERVAL = 1000000; // Default value: 1000 ms

/*----- Seed for random number generator -----*/
const int RANDOMSEED = 6887;

/*----- Number of integers per line in output config file -----*/
const int NR_INTPERLINE = 10;

/*----- Maximum number of characters in char* string (C) -----*/
const int MAXNAMLEN = 128;

/*----- Value is not defined -----*/
const int NOTDEFINED = -1;

/*----- Epsilon value for comparison of floating point numbers -----*/
const double EPSILON = 0.00001;

/*----- Lower limit triangle area for triangular mesh -----*/
const double MINTRIANGLEAREA = 10e-08;

/*----- File extensions (C style) -----*/
#define PAREXT ".par"   // Extension for simulation control parameters file
#define SPCEXT ".spc"   // Extension for specification parameters file
#define CFGEXT ".cfg"   // Extension for configuration parameters file
#define TISEXT ".tis"   // Extension for tissue parameters file
#define TYPEXT ".typ"   // Extension for tissue type parameters file
#define MONEXT ".mon"   // Extension for monitor file
#define SIMEXT ".sim"   // Extension for simulation status file
#define POSEXT ".pos"   // Extension for position file
#define DATEXT ".dat"   // Extension for computation data file
#define ACTEXT ".act"   // Extension for activation times file
#define LOGEXT ".log"   // Extension for state log file
#define LUTEXT ".lut"   // Extension for look-up table file
#define SCDEXT ".scd"   // Extension for scheduler file
#define SOLEXT ".sol"   // Extension for solver state file
#define GEOEXT ".geo"   // Extension for geometry file
#define MSHEXT ".msh"   // Extension for multi-level mesh file
#define NODEXT ".nod"   // Extension for nodes file
#define EDGEXT ".edg"   // Extension for edges file
#define GIFEXT ".gif"   // Extension for GIF file (image)
#define RASEXT ".ras"   // Extension for SUN raster file (image)

/*----- To select between different types of membrane behaviour -----*/
const int MEM_DEFAULT            = 0;  // Default membrane behaviour (simple)
const int MEM_SIMPLE             = 1;  // Simple membrane behaviour (test)
const int MEM_DIFFUSE            = 2;  // Diffusive membrane behaviour (test)
const int MEM_PEAK               = 3;  // Peak membrane behaviour (test)
const int MEM_BEELER_REUTER      = 4;  // Beeler-Reuter membrane behaviour
const int MEM_BEELER_FAST        = 5;  // Fast Beeler-Reuter membrane behaviour
const int MEM_SINUS              = 6;  // Sino-atrial node membrane behaviour
const int MEM_SINUS_LUT          = 7;  // Sino-atrial node membrane using LUT
const int MEM_HUMAN_ATRIUM       = 8;  // Human atrial action potential model
const int MEM_HUMAN_ATRIUM_LUT   = 9;  // Human atrial AP model using LUT
const int MEM_HUMAN_ATRIUM_ACC   = 10; // Human atrial AP model updating LUT
const int MEM_HUMAN_ATRIUM_PACE  = 11; // Human atrial AP model with pacemaker
const int MEM_HUMAN_ATRIUM_SAC   = 12; // Human atrial AP model with SAC
const int MEM_HUMAN_ATRIUM_REM   = 13; // Human atrial AP model remodel and SAC
const int MEM_VENTRICLE_EPI      = 14; // Human ventricular epicard behaviour
const int MEM_VENTRICLE_MID      = 15; // Human ventricular M-cell behaviour
const int MEM_VENTRICLE_ENDO     = 16; // Human ventricular endocard behaviour
const int MEM_PRIEBE_BEUCKELMANN = 17; // Human ventricle Priebe-Beuckelmann
const int MEM_PB_HEART_FAILURE   = 18; // Priebe-Beuckelmann heart failure
const int MEM_PURKINJE           = 19; // Purkinje cell membrane behaviour
const int MEM_HUMAN_VENTRICLE_REM= 20; // Human ventricular AP model using LUT
const int NR_MEMBRANETYPES       = 21; // Number of different types of mem beh.

/*----- Define type of ventricular cell between -1.0 and 1.0 -----*/
const double MINCELLTYPE      = -1.0;   // Minimum value for cell type
const double MAXCELLTYPE      =  1.0;   // Maximum value for cell type
const double EPICELLTYPE      = -1.0;   // Epicardial cell    = -1.0
const double MIDCELLTYPE      =  0.0;   // Midmyocardial cell =  0.0
const double ENDOCELLTYPE     =  1.0;   // Endocardial cell   =  1.0
// const double INCREASECELLTYPE =  0.005; // Increase step cell type (remodeling)
// const double DECREASECELLTYPE = -0.005; // Decrease step cell type (remodeling)
const double INCREASECELLTYPE =  0.002; // Increase step cell type (remodeling)
const double DECREASECELLTYPE = -0.002; // Decrease step cell type (remodeling)

/*----- Define bounds and steps for look-up tables -----*/
const int    AP_LUT_SIZE       =  50000;  // Size of AP look-up table
const Time   AP_LUT_MAXTIME    = 500000;  // Maximum time for AP lut 500 ms
const Time   AP_LUT_TIMESTEP   =     10;  // AP lut timestep is 10 microsecs
const Time   SIM_LUT_TIMESTEP  =      5;  // Simulation timestep to create lut
const double LUT_MEMCUR_MIN    =   -200;  // Minimum ap membrane current  
const double LUT_MEMCUR_MAX    =     10;  // Maximum ap membrane current
const double INITLUTVAL        = -60.01;  // Initial values in look-up table

/*----- Default values for triangular mesh and hierarchical sim graph -----*/
const int NRTISSUES = 1;  // Number of tissues in simulation
const int NRLAYERS  = 1;  // Number of layers in simulation graph
const int NRLEVELS  = 1;  // Number of levels in hierarchical sim graph
const int FREQUENCY = 1;  // Frequency to refine triangular mesh

/*----- Default settings for defibrillation -----*/
const Time   DEFIBSTARTTIME         =      0; // Defib start
const double DEFIBANODALPOTENTIAL   = +10000; // Anode (+10 V)
const double DEFIBCATHODALPOTENTIAL = -10000; // Cathode (-10 V)

/*----- Parameters for electroporation (Krassowska, Pace Vol 18, 1995) -----*/
const double ELECALPHA = 2.5E-03;    // Alpha (mS/(cm2 ms))
const double ELECBETA  = 2.5E-05;    // Beta (1/mV2)
const double ELECGAMMA = 1.0E-09;    // Gamma (1/mV2)
const double ELECVREST = INITMEMPOT; // Vrest (mV) 

/*----- Define pacemaker factor for Human atrial AP model with pacemaker ---*/
const double PACEMAKERFACTOR = 0.35;

/*----- Default values pars for the distribution of pacemaker factor -----*/
const double MINPACEMAKERFACTOR  = 0.35;
const double MAXPACEMAKERFACTOR  = 0.35;
const double AVERPACEMAKERFACTOR = 0.35;
const double VARPACEMAKERFACTOR  = 0.0;
const double XPOSSTARTINCREASEPM = 0.0;
const double XPOSENDINCREASEPM   = 0.0;

/*----- Default values pars for edge remodeling to simulate fibrosis -----*/
const double INITIALFIBROSISFACTOR = 0.0;
const double FINALFIBROSISFACTOR   = 0.0;
const Time   INTERVALTIMEFIBROSIS  = 100000;
const Time   ENDTIMEFIBROSIS       = 0;

/*----- Default values pars for remodeling longitudinal gap junctions -----*/
const double MAXLONGGAPFACTOR      = 1.0;
const double MINLONGGAPFACTOR      = 1.0;
const double AVERLONGGAPFACTOR     = 1.0;
const double VARLONGGAPFACTOR      = 0.0;
const Time   INTERVALTIMELONGGAP   = 100000;
const Time   ENDTIMELONGGAP        = 0;

/*----- Default values pars for remodeling transverse gap junctions -----*/
const double MAXTRANSGAPFACTOR     = 1.0;
const double MINTRANSGAPFACTOR     = 1.0;
const double AVERTRANSGAPFACTOR    = 1.0;
const double VARTRANSGAPFACTOR     = 0.0;
const Time   INTERVALTIMETRANSGAP  = 100000;
const Time   ENDTIMETRANSGAP       = 0;

/*----- Default value for total force for isotonic simulation (mN) -----*/
const double TOTALFORCE         = 1.0;

/*----- Options for simulation of cardiomechanics -----*/
const int NOMECHANICS    = 0;  // No simulation of cardiomechanics
const int ISOTONIC       = 1;  // Isotonic simulation
const int ISOMETRIC      = 2;  // Isometric simulation
const int ISOSARCOMETRIC = 3;  // Isosarcometric simulation
const int CARDIACCYCLE   = 4;  // Simulation of cardiac cycle
const int CIRCADAPT	     = 5;  // Simulation of CircAdapt based cardiac cycle

/*----- Default values for correction parameters of cardiomechanics -----*/
const double ISOMETRICCORRECT    = 0.1;  // Isometric tissue stretch
const double ISOTONICCORRECT     = 0.5;  // Isotonic tissue force
const double ISOTONICCORRECTNODE = 0.5;  // Isotonic force applied to node
const double MINCORRECTION       = 0.0;  // Minimum value for correction
const double MAXCORRECTION       = 1.0;  // Maximum value for correction

/*----- Default values for specification of cardiomechanics -----*/
const double ISOTONICFORCE        =  5;   // Default isotonic force (mN)
const double ISOMETRICSTRETCH     =  1.2; // Default isometric stretch
const double ISOSARCOMETRICLENGTH =  2.3; // Default isosarcometric length (mu)
const double RESTINGFORCE         =  0.1; // Default resting force (mN)
const double PRELOADFORCE         =  1.0; // Default preload force (mN)
const double AFTERLOADFORCE       =  2.0; // Default afterload force (mN)

/*----- Parameters to control cardiomechanics simulation -----*/
const double REFLENGTHPE        = 1.7;     // Reference length passive elastic elt
const double MAXLENGTHPE        = 2.5;     // Maximum length passive elastic elt
const double MINSARCOMERELENGTH = 1.7;     // Minimum sarcomere length 1.7 mu
const double MAXSARCOMERELENGTH = 2.3;     // Maximum sarcomere length 2.3 mu
const double MAXERRORMECHANICS  = 0.0005;  // Maximum error
const double MINFORCENORM       = 1.0e-8;  // Minimum normalized contr. force
const double MAXFORCERICE       = 1.6567;  // Maximum force for Rice Model 4
const double MINCALCIUMCONC     = 0.0;     // Minimum intracellular calcium 
                                           // concentration (0.0 mM)
const double MAXCALCIUMCONC     = 1.02e-3; // Maximum intracellular calcium 
                                           // concentration (1.02e-3 mM)
const double INITCALCIUMCONC    = 1.02e-4; // Initial intracellular calcium
                                           // concentration (1.02e-4 mM)

/*----- Parameters to control electrophysiological remodeling -----*/
const double DEFREMODELINGFACTOR =  0.0;    // Default remodeling factor
const double MINREMODELINGFACTOR = -1.0;    // Minimum remodeling factor
const double MAXREMODELINGFACTOR =  1.0;    // Maximum remodeling factor
const double INCREASEREMODELING  =  0.01;   // Increase step remodeling factor
const double DECREASEREMODELING  = -0.01;   // Decrease step remodeling factor
const double MARGINREMODELING    =  0.01;   // Margin for electrophys remodeling
const double TARGETACTIVEWORK    =  0.3336; // Default target active work
const double TARGETTOTALWORK     =  0.4044; // Default target total work 

/*----- Cardiac cycle states -----*/
const int RESTING              = 1;  // Resting state
const int PASSIVELOADING       = 2;  // Passive loading
const int ISOMETRICCONTRACTION = 3;  // Isometric contraction
const int ISOTONICCONTRACTION  = 4;  // Isotonic contraction
const int ISOMETRICRELAXATION  = 5;  // Isometric relaxation

/*----- Default values for relative permeabilities I_sac -----*/
const double ISAC_PERMEABILITY_NA   =   0.26; // Relative permeability to Na+
const double ISAC_PERMEABILITY_K    =   0.64; // Relative permeability to K+
const double ISAC_PERMEABILITY_CA   =   0.10; // Relative permeability to Ca2+
const double ISAC_REVERSALPOTENTIAL = -21.98; // Reversal potential (mV)

/*----- Maximum conductance for I_sac (microm/s) -----*/
const double MAXISACCONDUCTANCE     =   0.015; // Kuijpers et al. (2007)

/*----- Maximum conductance for I_Na (nS/pF) (Courtemanche model) -----*/
const double MAXINACONDUCTANCE      =   7.8;  // Courtemanche et al. (1998)

/*----- Maximum conductance for I_to (nS/pF) (Courtemanche model) -----*/
const double MAXITOCONDUCTANCE      =   0.1652;  // Courtemanche et al. (1998)

/*----- Maximum conductance for I_Ca,L (nS/pF) (Courtemanche model) -----*/
const double MAXICALCONDUCTANCE     =   0.1238;  // Courtemanche et al. (1998)

/*----- Maximum conductance for I_K1 (nS/pF) (Courtemanche model) -----*/
const double MAXIKONECONDUCTANCE    =   0.09;  // Courtemanche et al. (1998)

/*----- Initial parameter for I_CaL activation (between -1.0 and 1.0) -----*/
const double ICALACTIVATION         =   0.0;  // Courtemanche et al. (1998)

/*----- Initial parameter for heart failure (between 0.0 and 1.0) ----*/
const double HEARTFAILUREFACTOR     =   0.0;  // No heart failure

/*----- Minimum values for thickness and stiffness -----*/
const double MINTHICKNESS = 0.99;
const double MINSTIFFNESS = 0.99;

/*----- Default values for parameters describing mechanical behaviour -----*/
/*----- N.H.L. Kuijpers et al. Annals of Biomedical Engineering 2008  -----*/ 
const double MECHSCALECONTRACTILE = 100.0;    // Contractile elt (kPa)
const double MECHSCALESERIES      =  28.0;    // Series elastic elt (kPa)
const double MECHMATERIALSERIES   =  14.6;    // Series elastic elt (mu-1)
const double MECHSCALEPARALLEL    =   0.006;  // Parallel elastic elt (kPa)
const double MECHMATERIALTITIN    =  14.6;    // Parallel elastic titin (mu-1)
const double MECHMATERIALCOLLAGEN =  30.0;    // Parallel elastic collagen (mu-1)
const double REFLENGTHCOLLAGEN    =   2.0;    // Reference length collagen (mu)
const double MECHVMAX             =   0.0055; // Max sarc shortening (mu/ms)
const double MECHCV               =   2.0;    // Hyperbolic shape Hill rel (-)

/*----- Default settings of parameters for Rice Model 4 and 5 -----*/
/*----- J.J. Rice et al. Am J Physiol Heart Circ Physiol 1999 -----*/
const int    RICEMODEL     =   4;       // Rice Model (4 or 5)
const double RICEHTRPNTOT  = 140.0;     // HTRPNCa (140.0 muM)
const double RICELTRPNTOT  =  70.0;     // LTRPNCa (70.0 muM)
const double RICEKHTRPNON  =   0.1;     // k_htrpn_on (0.1 muM-1 ms-1 = 1.0e08 M-1 s-1)
const double RICEKHTRPNOFF =   0.00033; // k_htrpn_off (0.00033 ms-1 = 0.33 s-1)
const double RICEKLTRPNON  =   0.02;    // k_ltrpn_on (0.02 muM-1 ms-1 = 20 muM-1 s-1)
const double RICEKLTRPNOFF =   0.04;    // k_ltrpn_off (0.04 ms-1 = 40 s-1)
const double RICEKTROPPN   =   0.04;    // k_trop_pn (0.04 ms-1 = 40 s-1)
const double RICEFXB       =   0.01;    // f_XB (0.01 ms-1 = 10 s-1)
const double RICEGXBSTAR   =   0.03;    // g_XB_start (0.03 ms-1 = 30 s-1)
#endif
