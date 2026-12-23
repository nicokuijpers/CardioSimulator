#include <iostream>
#include <fstream>
#include <cstdio>
#include <string>
#include <vector>
#include <cmath>
#include <ctime>
#include "specification.h"
#include "random.h"
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "defs.h"
#include "node.h"
#include "bricknode.h"
#include "edge.h"
#include "stretchedge.h"
#include "membrane.h"
#include "membranesimple.h"
#include "membranepeak.h"
#include "membranebeelerreuter.h"
#include "membranebeelerfast.h"
#include "membranesinus.h"
#include "membranesinuslut.h"
#include "membranehumanatrium.h"
#include "membranehumanatriumlut.h"
#include "membranehumanatriumacc.h"
#include "membranehumanatriumpacemaker.h"
#include "membranehumanatriumsac.h"
#include "membranehumanatriumremodel.h"
#include "membranehumanventricle.h"
#include "membranepriebebeuckelmann.h"
#include "membranehumanventricleremodel.h"
#include "mechanics.h"
#include "mechanicsrice.h"


/*---------------------------------------------------------------+
| Class: Specification                                           |
| Class to store specification parameters.                       |
|                                                                |
| Nico Kuijpers, October 22, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| In method read():                                              |
| Bug fix: destroy scanner.                                      |
| Nico Kuijpers, December 14, 2001                               |
|                                                                |
| In method newNode():                                           |
| Specify tissue type as first in list if no tissue type has     |
| been specified.                                                |
| Nico Kuijpers, July 29, 2002                                   |
|                                                                |
| In method setTissueType():                                     |
| Create default tissue type if no tissue type has been loaded.  |
| Nico Kuijpers, July 29, 2002                                   |
|                                                                |
| Protected method updateSpecification(),                        |
| computation of maximum simulation time step for node.          |
| Distinction between principal and non-principal external       |
| resistance.                                                    |
| Nico Kuijpers, 13 August 2002                                  |
|                                                                |
| Parameters to control defibrillation shock added               |
| Nico Kuijpers, 17 November 2004                                |
|                                                                |
| Parameters to control electrophysiological remodeling added    |
| Nico Kuijpers, 13 March 2007                                   |
|                                                                |
| Computation of maximum time step for bidomain parameters       |
| based on formula by Puwal and Roth (IEEE TBME, 2007)           |
| Nico Kuijpers, 2 May 2007                                      |
|                                                                |
| Consistency check on electrophysiological remodeling added     |
| Nico Kuijpers, 10 May 2007                                     |
|                                                                |
| Parameter for maximum I_Na conductance (Courtemanche 1998)     |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Stimulation time and stimulation intervals for A, B and C      |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Parameter for maximum I_sac conductance                        |
| Nico Kuijpers, May 11, 2007                                    |
|                                                                |
| Parameter for I_CaL activation (Kuijpers 2007)                 |
| Nico Kuijpers, May 11, 2007                                    |
|                                                                |
| Parameters for maximum I_to and I_Ca,L conductance             |
| Nico Kuijpers, June 25, 2007                                   |
|                                                                |
| Parameters for endo, midwall and epi cell types                |
| Taco Verhagen, August 27, 2008								 |
|																 |
| Parameters to use circAdapt									 |
| Evelien Hermeling, September 24, 2009							 |
|                                                                |
| Parameter CircAdapt filename removed                           |
| Nico Kuijpers, December 31, 2009                               |
|                                                                |
| Parameter for heart failure                                    |
| Nico Kuijpers, January 3, 2010                                 |
|                                                                |
| Parameters for mechanical behaviour (tissue type)              |
| Nico Kuijpers, January 17, 2010                                |
|                                                                |
| Parameters for remodeling factor                               |
| Nico Kuijpers, March 26, 2010                                  |
|                                                                |
| Parameter for maximum I_k1 conductance                         |
| Nico Kuijpers, April 23, 2010  								 |
|                                                                |
| Parameters for Rice Model 4 and 5 (tissue type)                |
| Nico Kuijpers, June 19, 2010                                   |
|                                                                |
| Parameters for passive mechanical behaviour describe titin and |
| collagen seperately.                                           |
| Nico Kuijpers, October 22, 2010                                |
|                                                                |
| Parameter remodel_celltype to choose between changing cell type|
| and remodeling factor for electrophysiological remodeling      |
| Nico Kuijpers, November 1, 2010                                |
+---------------------------------------------------------------*/

// Constructor
Specification::Specification() 
{
    // Default initialization
    initialize();
}


// Constructor
Specification::Specification (string filename)
{
    // Default initialization
    initialize();

    // Read specification parameters from file
    CALL (read(filename),ERR_READERR);
}


// Protected method for default initialization
// This method should be called by constructors only
void Specification::initialize()
{
    // Initialize tissue dimensions;
    tissue_length = DEFTISSUELENGTH;
    tissue_width  = DEFTISSUEWIDTH;
    tissue_height = DEFTISSUEHEIGHT;

    // Do not use look-up tables to simulate membrane behaviour
    uselookuptables = false;

    // Do not create cylinder tissue
    create_cylinder = false;

    // Initialize node dimensions
    node_length = NODELENGTH_AVER;
    node_width  = NODEWIDTH_AVER;
    node_height = NODEHEIGHT_AVER;
    node_volume = NODELENGTH_AVER * NODEWIDTH_AVER * NODEHEIGHT_AVER;

    // Initialize maximum simulation time step for node (milliseconds)
    deltaTmax = DELTATMAX;

    // Initialize brickwall start parameter
    brickwall_start = DEFBRICKWALLSTART;

    // Initialize pacemaker factor for Human Atrial AP Model with pacemaker
    pacemaker_factor = PACEMAKERFACTOR;

    // Initialize tissue thickness 
    tissue_thickness = TISSUETHICKNESS;

    // Initialize tissue stiffness 
    tissue_stiffness = TISSUESTIFFNESS;

    // Initialize parameters to initialize stimulation nodes
    stimulation_time_A     = DEFSTIMTIME;
    stimulation_interval_A = DEFSTIMINTERVAL;
    stimulation_time_B     = DEFSTIMTIME;
    stimulation_interval_B = DEFSTIMINTERVAL;
    stimulation_time_C     = DEFSTIMTIME;
    stimulation_interval_C = DEFSTIMINTERVAL;

    // Initialize parameters for defibrillation shock
    defib_defined      = false;
    defib_starttime    = DEFIBSTARTTIME;
    defib_endtime      = NOTDEFINED;
    anodal_potential   = DEFIBANODALPOTENTIAL;
    cathodal_potential = DEFIBCATHODALPOTENTIAL;

    // Initialize parameters for the distribution of the  pacemaker factor
    min_pacemaker_factor    = MINPACEMAKERFACTOR;
    max_pacemaker_factor    = MAXPACEMAKERFACTOR;
    aver_pacemaker_factor   = AVERPACEMAKERFACTOR;
    var_pacemaker_factor    = VARPACEMAKERFACTOR;
    xpos_start_increase_pm  = XPOSSTARTINCREASEPM;
    xpos_end_increase_pm    = XPOSENDINCREASEPM;

    // Initialize parameters to control thickness of tissue
    min_tissue_thickness    = TISSUETHICKNESS;
    max_tissue_thickness    = TISSUETHICKNESS;

    // Initialize parameters to control stiffness of tissue
    min_tissue_stiffness    = TISSUESTIFFNESS;
    max_tissue_stiffness    = TISSUESTIFFNESS;

	// Initialize parameters for distribution of cell type
	homogeneous_cell_type   = true;
	cell_type               = EPICELLTYPE;
	end_endo_cells          = 0.0; 
	start_midwall_cells     = 0.5;
	end_midwall_cells       = 0.5;
	start_epi_cells         = 1.0;

    // Initialize parameters for edge remodeling to simulate fibrosis
    initial_fibrosis_factor = INITIALFIBROSISFACTOR;
    final_fibrosis_factor   = FINALFIBROSISFACTOR;
    current_fibrosis_factor = INITIALFIBROSISFACTOR;
    fibrosis_factor         = INITIALFIBROSISFACTOR;
    intervaltime_fibrosis   = INTERVALTIMEFIBROSIS;
    endtime_fibrosis        = ENDTIMEFIBROSIS;
    lastupdatetime_fibrosis = NOTDEFINED;
 
    // Initialize parameters for remodeling longitudinal gap junctions
    max_longgap_factor      = MAXLONGGAPFACTOR;
    min_longgap_factor      = MINLONGGAPFACTOR;
    aver_longgap_factor     = AVERLONGGAPFACTOR;
    var_longgap_factor      = VARLONGGAPFACTOR;
    intervaltime_longgap    = INTERVALTIMELONGGAP;
    endtime_longgap         = ENDTIMELONGGAP;
 
    // Initialize parameters for remodeling transverse gap junctions
    max_transgap_factor     = MAXTRANSGAPFACTOR;
    min_transgap_factor     = MINTRANSGAPFACTOR;
    aver_transgap_factor    = AVERTRANSGAPFACTOR;
    var_transgap_factor     = VARTRANSGAPFACTOR;
    intervaltime_transgap   = INTERVALTIMETRANSGAP;
    endtime_transgap        = ENDTIMETRANSGAP;

    // Set mechanical behavior (isotonic/isometric/cardiaccycle/circadapt/none)
    mechanical_behavior = NOMECHANICS;

	// Initialize adjust conductivity to stretch
	adjust_conductivity = false;

    // Initialize parameters for electrophysiological remodeling
    remodel_electro    = false;    // Flag for electrophysiological remodeling
	remodel_celltype   = false;    // Change cell type for remodeling
    remodel_activework = false;    // Use active work for remodeling
    remodel_targetwork = false;    // Use specified target for remodeling
    target_activework  = TARGETACTIVEWORK; // Specified target for active work
    target_totalwork   = TARGETTOTALWORK;  // Specified target for total work

    // Initialize force applied to tissue for isotonic simulation (mN)
    isotonic_force = ISOTONICFORCE;
 
    // Initialize stretch applied to tissue for isometric simulation
    isometric_stretch = ISOMETRICSTRETCH;

    // Initialize sarcomere length for isosarcometric simulation (mu)
    isosarcometric_length = ISOSARCOMETRICLENGTH;

    // Initialize forces for cardiac cycle simulation (mN)
    resting_force   = RESTINGFORCE;
    preload_force   = PRELOADFORCE;
    afterload_force = AFTERLOADFORCE;

    // Initialize relative permeabilities for stretch-activated current I_sac
    perm_sac_Na = ISAC_PERMEABILITY_NA; 
    perm_sac_K  = ISAC_PERMEABILITY_K;
    perm_sac_Ca = ISAC_PERMEABILITY_CA;

    // Initialize maximum conductance for stretch-activated current I_sac
    max_Isac_conductance = MAXISACCONDUCTANCE;

    // Initialize maximum conductance for I_Na (Courtemanche 1998)
    max_INa_conductance = MAXINACONDUCTANCE;

    // Initialize maximum conductance for I_to (Courtemanche 1998)
    max_Ito_conductance = MAXITOCONDUCTANCE;

    // Initialize maximum conductance for I_Ca,L (Courtemanche 1998)
    max_ICaL_conductance = MAXICALCONDUCTANCE;

	// Initialize maximum conductance for I_K1 (Courtemanche 1998)
    max_IKone_conductance = MAXIKONECONDUCTANCE;

    // Initialize parameter for I_CaL activation (Kuijpers 2007)
    I_CaL_activation = ICALACTIVATION;

	// Initialize parameter for heart failure
	heart_failure_factor = HEARTFAILUREFACTOR;

    // Set maximum conductance for I_Na (Courtemanche 1998)
    MembraneHumanAtrium::setMaxInaConductance(MAXINACONDUCTANCE);
    MembraneHumanAtriumPacemaker::setMaxInaConductance(MAXINACONDUCTANCE);
    MembraneHumanAtriumRemodel::setMaxInaConductance(MAXINACONDUCTANCE);
    MembraneHumanAtriumSac::setMaxInaConductance(MAXINACONDUCTANCE);
 
    // Set maximum conductance for I_to (Courtemanche 1998)
    MembraneHumanAtrium::setMaxItoConductance(MAXITOCONDUCTANCE);
    MembraneHumanAtriumPacemaker::setMaxItoConductance(MAXITOCONDUCTANCE);
    MembraneHumanAtriumRemodel::setMaxItoConductance(MAXITOCONDUCTANCE);
    MembraneHumanAtriumSac::setMaxItoConductance(MAXITOCONDUCTANCE);
 
    // Set maximum conductance for I_Ca,L (Courtemanche 1998)
    MembraneHumanAtrium::setMaxICaLConductance(MAXICALCONDUCTANCE);
    MembraneHumanAtriumPacemaker::setMaxICaLConductance(MAXICALCONDUCTANCE);
    MembraneHumanAtriumRemodel::setMaxICaLConductance(MAXICALCONDUCTANCE);
    MembraneHumanAtriumSac::setMaxICaLConductance(MAXICALCONDUCTANCE);

	// Set maximum conductance for I_K1 (Courtemanche 1998)
    MembraneHumanAtrium::setMaxIKoneConductance(MAXIKONECONDUCTANCE);
    MembraneHumanAtriumPacemaker::setMaxIKoneConductance(MAXIKONECONDUCTANCE);
    MembraneHumanAtriumRemodel::setMaxIKoneConductance(MAXIKONECONDUCTANCE);
    MembraneHumanAtriumSac::setMaxIKoneConductance(MAXIKONECONDUCTANCE);
 
    // Initialize seeds to initialize random number generators
    seed_nodedim   = RANDOMSEED; // Distribution of node dimensions
    seed_pacemaker = RANDOMSEED; // Distribution of pacemake current
    seed_fibrosis  = RANDOMSEED; // Edge remodeling to simulate fibrosis
    seed_longgap   = RANDOMSEED; // Remodeling of longitudinal gap junctions
    seed_transgap  = RANDOMSEED; // Remodeling of transverse gap junctions
 
    // Create random number generators
    random_nodedim   = new Random(seed_nodedim);
    random_pacemaker = new Random(seed_pacemaker);
    random_fibrosis  = new Random(seed_fibrosis);
    random_longgap   = new Random(seed_longgap);
    random_transgap  = new Random(seed_transgap);

    // Initialize number of tissue types
    nr_tissuetypes = 0;

    // Initialize pointer to current tissue type
    tt = NULL;

    // Initialize vector of pointers to tissue types
    tissuetypes = new vector<TissueType *>(MAXNRTISSUETYPES);

    // Initialize number of different types of membrane behaviour
    nr_membranetypes = NR_MEMBRANETYPES;

    // Initialize index to current type of membrane behaviour
    membrane_index = MEM_DEFAULT;

    // Initialize vector of membrane indices for each tissue type
    membraneindices = new vector<int>(MAXNRTISSUETYPES);
}


// Destructor
Specification::~Specification() 
{
    // Destroy random number generators
    delete random_nodedim;
    random_nodedim = NULL;
    delete random_pacemaker;
    random_pacemaker = NULL;
    delete random_fibrosis;
    random_fibrosis = NULL;
    delete random_longgap;
    random_longgap = NULL;
    delete random_transgap;
    random_transgap = NULL;

    // Destroy all tissue types in vector of tissue types
    vector<TissueType *>::iterator t = tissuetypes->begin();
    for (int i = 0; i < nr_tissuetypes; i++)
    {
         delete *t;
         t++;
    }

    // Destroy vector of pointers to tissue types
    delete tissuetypes;
    tissuetypes = NULL;
	tt = NULL;

    // Destroy vector of membrane indices for each tissue type
    delete membraneindices;
    membraneindices = NULL;
}


// Remodel transverse edge to simulate fibrosis
void Specification::remodelFibrosis (Time time, Edge *edge)
{
    // Check if current fibrosis factor needs to be updated
    if (time != lastupdatetime_fibrosis)
    {
        // Store current fibrosis factor for later use
        double old_fibrosis_factor = current_fibrosis_factor;

        // Update current fibrosis factor
        current_fibrosis_factor = initial_fibrosis_factor + 
            ((double) time / (double) endtime_fibrosis) * 
            (final_fibrosis_factor - initial_fibrosis_factor);

        // Compute fibrosis factor for unaffected edges
        fibrosis_factor = (current_fibrosis_factor - old_fibrosis_factor) /
                          (1 - old_fibrosis_factor);

        // Update last update time
        lastupdatetime_fibrosis = time;
    }

    // Edge may be remodeled if internal conductivity is greater than zero
    if (edge->getIntConduct() > 0.0)
    {
        // Determine whether edge should be remodeled
        if (random_fibrosis->uniform() <= fibrosis_factor)
        {
            // Zero internal conductivity
            edge->scaleIntConduct(0.0);
        }
    }
}


// Remodel longitudinal edge to simulate gap junction remodeling
void Specification::remodelLongGapJunction (Time time, Edge *edge)
{
    // Declarations
    double longgap_factor;

    // Determine factor to decrease internal conductivity
    if (var_longgap_factor > 0.0)
    {
        // Use gaussian distribution to determine factor
        longgap_factor = aver_longgap_factor +
            var_longgap_factor * random_longgap->gaussian();

        // Take minimum and maximum into account
        longgap_factor = max(longgap_factor,min_longgap_factor);
        longgap_factor = min(longgap_factor,max_longgap_factor);
    }
    else
    {
        // No deviation from average
        longgap_factor = aver_longgap_factor;
    }

    // Decrease internal conductivity of edge
    edge->scaleIntConduct(longgap_factor);
}


// Remodel transverse edge to simulate gap junction remodeling
void Specification::remodelTransGapJunction (Time time, Edge *edge)
{
    // Declarations
    double transgap_factor;

    // Determine factor to decrease internal conductivity
    if (var_transgap_factor > 0.0)
    {
        // Use gaussian distribution to determine factor
        transgap_factor = aver_transgap_factor +
            var_transgap_factor * random_transgap->gaussian();

        // Take minimum and maximum into account
        transgap_factor = max(transgap_factor,min_transgap_factor);
        transgap_factor = min(transgap_factor,max_transgap_factor);
    }
    else
    {
        // No deviation from average
        transgap_factor = aver_transgap_factor;
    }

    // Decrease internal conductivity of edge
    edge->scaleIntConduct(transgap_factor);
}


// Method to add tissue type
void Specification::addTissueType (TissueType *tissuetype)
{
    // Range check
    int size = tissuetypes->size();
    if (nr_tissuetypes >= size)
    {
        cerr << "Maximum number of tissue types reached\n";
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Add tissue type to vector of tissue types
        (*tissuetypes)[nr_tissuetypes] = tissuetype;

        // Update number of tissue types
        nr_tissuetypes++;
    }
}


// Method to determine dimensions and conductivities for new node
// depending on tissue type
void Specification::newNode()
{
    // Determine dimensions and conductivities for new node
    newNode(0.0,0.0,0.0);
}


// Method to determine dimensions and conductivities for new node
// depending on tissue type and (x,y,z)-position
void Specification::newNode (double xpos, double ypos, double zpos)
{
    // Consistency check
    if (tt == NULL)
    {
        // Pointer to tissue type has not been set
        cerr << "WARNING: No tissue type specified!\n";
        cout << "Specify tissue type as first in list\n";

        // Set pointer to first tissue type in list
        CALL (setTissueType(0),ERR_FUNCERROR);
    }

    // Determine length for new node
    if (tt->getVarNodeLength() > 0.0)
    {
        // Compute length for new node using gaussian distribution
        node_length = tt->getAverNodeLength() +
                      tt->getVarNodeLength() * random_nodedim->gaussian();
        node_length = min ((double)tt->getMaxNodeLength(),
                          max ((double)tt->getMinNodeLength(),node_length));
    }
    else
    {
        // Length for new node equals average node length
        node_length = tt->getAverNodeLength();
    }

    // Determine x-position of new node
    node_xpos = xpos + 0.5 * node_length;

    // Determine width for new node
    node_width  = tt->getAverNodeWidth();

    // Determine y-position of new node
    node_ypos = ypos + 0.5 * node_width;

    // Update tissue thickness
    updateTissueThickness();

    // Determine height for new node depending on tissue thickness at
    // (x,y)-position of node
    node_height = tt->getAverNodeHeight() * getTissueThickness();

    // Determine z-position of new node
    node_zpos = zpos;

    // Compute volume for new node
    node_volume = node_length * node_width * node_height;

    // Update specification variables
    updateSpecification();
}


// Method to determine dimensions and conductivities for new compound node
void Specification::newCompoundNode
     (int step_length, int step_width, int step_height)
{
    // Consistency check
    if (tt == NULL)
    {
        // Pointer to tissue type has not been set
        cerr << "WARNING: No tissue type specified!\n";
        cout << "Specify tissue type as first in list\n";

        // Set pointer to first tissue type in list
        CALL (setTissueType(0),ERR_FUNCERROR);
    }
 
    // Determine length, width and height for new compound node
    node_length = step_length * tt->getAverNodeLength();
    node_width  = step_width  * tt->getAverNodeWidth();
    node_height = step_height * tt->getAverNodeHeight();

    // Compute volume for new compound node
    node_volume = node_length * node_width * node_height;

    // Update specification variables
    updateSpecification();
}


// Protected method to update specification parameters
void Specification::updateSpecification()
{
    /*--------------------------------------------------------------------+
    | Computation of maximum allowed time step (forward Euler scheme)     |
    | Maximum allowed time step is based on the formula proposed by       |
    | S. Puwal and B.J. Roth,                                             |
    | "Forward Euler stability of the bidomain model of cardiac tissue",  |
    | IEEE Trans Biomed Eng (in press), 2006                              |
    |                                                                     |
    | Nico Kuijpers                                                       |
    | Eindhoven University of Technology                                  |
    +--------------------------------------------------------------------*/
    // Declaration
    double int_deltaTmax;
    double ext_deltaTmax;

    // Declaration and initialization of help variables
    double gintx = tt->getLongIntConduct();
    double ginty = tt->getTransIntConduct();
    double gintz = tt->getTransmurIntConduct();
    double gextx = tt->getLongExtConduct();
    double gexty = tt->getTransExtConduct();
    double gextz = tt->getTransmurExtConduct();
    double Cmem  = tt->getMembraneCapacitance();
    double chi   = tt->getMembraneRatio();
    double dx    = node_length;
    double dy    = node_width;
    double dz    = node_height;
 
    // Compute maximum simulation time step for intracellular conductivities
    int_deltaTmax = (chi * Cmem) / 
                    (2 * (gintx/(dx*dx) + ginty/(dy*dy) + gintz/(dz*dz)));
     
    // Compute maximum simulation time step for extracellular conductivities
    ext_deltaTmax = (chi * Cmem) / 
                    (2 * (gextx/(dx*dx) + gexty/(dy*dy) + gextz/(dz*dz)));
     
    // Compute maximum simulation time step for bidomain conductivities
    deltaTmax = (chi * Cmem * 
                ((gintx + gextx)/(dx*dx) + (ginty + gexty)/(dy*dy) +
                 (gintz + gextz)/(dz*dz))) /
                (2 * (gintx/(dx*dx) + ginty/(dy*dy) + gintz/(dz*dz)) *
                     (gextx/(dx*dx) + gexty/(dy*dy) + gextz/(dz*dz)));

    // DEBUG
    /*--------------------------------------------------------
    cout << "Maximum time step internal is " << int_deltaTmax;
    cout << " milliseconds\n";
    cout << "Maximum time step external is " << ext_deltaTmax;
    cout << " milliseconds\n";
    cout << "Maximum time step is " << deltaTmax;
    cout << " milliseconds\n";
    ---------------------------------------------------------*/
}


// Method to set tissue type
void Specification::setTissueType(int nr)
{
    // Check number of tissue types
    if (nr_tissuetypes == 0)
    {
        // No tissue types loaded from file
        cerr << "WARNING: No tissue types loaded from file!\n";
        cout << "Creating default tissue type\n";
            
        // Create default tissue type
        TissueType *defaulttissuetype;
        defaulttissuetype = new TissueType();

        // Write default tissue type settings to file
        cout << "Write default tissue type settings to file\n";
        CALL (defaulttissuetype->write("default.typ"),ERR_WRITEERR);

        // Add default tissue type to list of tissue types
        CALL (addTissueType(defaulttissuetype),ERR_FUNCERROR);

        // Set pointer to first tissue type (default tissue type)
        tt = (*tissuetypes)[0];
    }
    else // nr_tissuetypes > 0
    {
        // Set pointer to tissue type according to input parameter nr
        // Range check
        if (nr >= 0 && nr < nr_tissuetypes)
        {
            // Set pointer to tissue type
            tt = (*tissuetypes)[nr];
        }
        else
        {
            // Wrong tissue type number: print warning message
            cerr << "WARNING: Wrong tissue type number!\n";
            cout << "Specify tissue by first tisue type in list\n";

            // Set pointer to first tissue type
            tt = (*tissuetypes)[0];
        }
    }

    // Set index to membrane behaviour
    setMembraneType((*membraneindices)[nr]);

    // Set ratio gap junctional / internal resistance
    StretchEdge::setGapJunctionRatio(tt->getGapJunctionRatio());
}


// Method to set type of membrane behaviour
void Specification::setMembraneType(MemType nr)
{
    // Range check
    if (nr >= 0 && nr < nr_membranetypes)
    {
        // Set type of membrane behaviour
        membrane_index = nr;

        // Consistency check
        if (membrane_index == MEM_HUMAN_ATRIUM_LUT && !uselookuptables)
        {
            cerr << "ERROR: Membrane model requires look-up tables\n";
            throw Error(ERR_NOTINITIALIZED);
        }
    }
    else
    {
        // Number of membrane type out of range
        membrane_index = MEM_DEFAULT;
        throw Error (ERR_OUT_OF_RANGE);
    }
}


// Method to create new brick node that fits in (x,y,z)-position
BrickNode *Specification::createBrickNode 
                (double xpos, double ypos, double zpos)
{
    // Pointer to new brick node
    BrickNode *node;

    // Specify dimensions for new node
    newNode(xpos,ypos,zpos);

    // Create new brick node
    node = new BrickNode();

    // Set level for brick node
    node->setLevel(0);

    // Set maximum simulation time step (milliseconds)
    node->setDeltaTmax(getDeltaTmax());

    // Set membrane surface
    node->setMembraneSurface(getMembraneSurface());

    // Set position
    node->setPosition(node_xpos,node_ypos,node_zpos);

    // Set dimensions
    node->setDimensions(node_length,node_width,node_height);

    // Initialize potentials
    node->initPotentials(getMemPotRest(),getIntPotRest(),getExtPotRest());

    // Return pointer to new brick node
    return (node);
}


// Method to create new membrane behaviour object depending on x-position
Membrane *Specification::createMembraneBehaviour (double xpos)
{
    // Adjust x-position of node
    node_xpos = xpos;

    // Create new membrane behaviour object and return pointer
    return (createMembraneBehaviour());
}


// Method to create new membrane behaviour object
Membrane *Specification::createMembraneBehaviour()
{
    // Pointer to new membrane behaviour object
    Membrane *mem;

	// Declaration of remaining variables
	double temp;          // Relative position of segment
	double mem_cell_type; // Ventricular cell type

    // Create new membrane behaviour object
    switch (membrane_index)
    {
        case MEM_DEFAULT:
            // Default membrane behaviour (= simple membrane behaviour)
            mem = new MembraneSimple();
            break;
        case MEM_SIMPLE:
            // Simple membrane behaviour (test)
            mem = new MembraneSimple();
            break;
        case MEM_DIFFUSE:
            // Diffusive membrane behaviour (test)
            mem = new Membrane();
            break;
        case MEM_PEAK:
            // Peak membrane behaviour (test)
            mem = new MembranePeak();
            break;
        case MEM_BEELER_REUTER:
            // Beeler-Reuter membrane behaviour
            mem = new MembraneBeelerReuter();
            break;
        case MEM_BEELER_FAST:
            // Fast Beeler-Reuter membrane behaviour
            mem = new MembraneBeelerFast();
            break;
        case MEM_SINUS:
            // Sino-atrial node membrane behaviour
            mem = new MembraneSinus();
            break;
        case MEM_SINUS_LUT:
            // Sino-atrial node membrane behaviour with look-up tables
            mem = new MembraneSinusLut();
            break;
        case MEM_HUMAN_ATRIUM:
            // Human atrial action potential model
            mem = new MembraneHumanAtrium();
            break;
        case MEM_HUMAN_ATRIUM_LUT:
            // Human atrial action potential model with look-up tables
            if (uselookuptables)
            {
                // Create membrane behaviour which uses look-up tables
                mem = new MembraneHumanAtriumLut();
            }
            else
            {
                // Create membrane behaviour which does not use lookuptables
                mem = new MembraneHumanAtrium();
            }
            break;
        case MEM_HUMAN_ATRIUM_ACC:
            // Human atrial action potential model to update look-up tables
            mem = new MembraneHumanAtriumAcc();
            break;
        case MEM_HUMAN_ATRIUM_PACE:
            // Human atrial action potential model with pacemaker current
            updatePacemakerFactor();
            mem = new MembraneHumanAtriumPacemaker(pacemaker_factor);
            break;
        case MEM_HUMAN_ATRIUM_SAC:
            // Human atrial action potential model with stretch-activated 
            // current
            // Set relative permeabilities for stretch-activated current
            CALL(MembraneHumanAtriumSac::setIsacPermeabilities
                 (perm_sac_Na,perm_sac_K,perm_sac_Ca),ERR_FUNCERROR);
            // Set maximum I_sac conductance
            mem = new MembraneHumanAtriumSac(max_Isac_conductance);
            break;
        case MEM_HUMAN_ATRIUM_REM:
            // Human atrial action potential model with stretch-activated 
            // current and I_CaL and I_to remodeling
            // Set I_CaL activation and maximum I_sac conductance
            mem = new MembraneHumanAtriumRemodel(I_CaL_activation,
                                                 max_Isac_conductance);
            break;
        case MEM_VENTRICLE_EPI:
            // Human ventricular membrane behaviour (epicard)
			// Set cell type (epicard = -1.0)
			// Set I_CaL activation (remodeling factor)
			// Set heart failure factor
            mem = new MembraneHumanVentricleRemodel(EPICELLTYPE,
				                                    I_CaL_activation,
				                                    heart_failure_factor);
            break;
        case MEM_VENTRICLE_MID:
            // Human ventricular membrane behaviour (M-cell)
			// Set cell type (M-cell = 0.0)
			// Set I_CaL activation (remodeling factor)
			// Set heart failure factor
            mem = new MembraneHumanVentricleRemodel(MIDCELLTYPE,
													I_CaL_activation,
				                                    heart_failure_factor);
            break;
        case MEM_VENTRICLE_ENDO:
            // Human ventricular membrane behaviour (endocard)
			// Set cell type (endocard = 1.0)
			// Set I_CaL activation (remodeling factor)
			// Set heart failure factor
            mem = new MembraneHumanVentricleRemodel(ENDOCELLTYPE,
													I_CaL_activation,
				                                    heart_failure_factor);
            break;
        case MEM_PRIEBE_BEUCKELMANN:
            // Human ventricular membrane behaviour (Priebe-Beuckelmann)
            mem = new MembranePriebeBeuckelmann(MEM_PRIEBE_BEUCKELMANN);
            break;
        case MEM_PB_HEART_FAILURE:
            // Human ventricular heart failure (Priebe-Beuckelmann)
            mem = new MembranePriebeBeuckelmann(MEM_PB_HEART_FAILURE);
            break;
		case MEM_HUMAN_VENTRICLE_REM:
			// Human ventricular membrane behaviour (remodeling)
			// Determine cell type for new membrane
			if (homogeneous_cell_type)
			{
				// Homogeneous cell type
				mem_cell_type = cell_type;
			}
			else
			{
				// Inhomogeneous distribution of cell type
				temp = node_xpos/tissue_length;
				if (temp <= end_endo_cells)
				{
					// Endocardial cell
					mem_cell_type = ENDOCELLTYPE;
				}
				else if (temp < start_midwall_cells)
				{
					// Mixture of endocardial cell (1.0) and midwall cell (0.0)
					mem_cell_type = 
					1.0 - ((temp-end_endo_cells) / (start_midwall_cells-end_endo_cells));
				}
				else if (temp < end_midwall_cells)
				{
					// Midwall cell
					mem_cell_type = MIDCELLTYPE;
				}
				else if (temp < start_epi_cells)
				{
					// Mixture of midwall cell (0.0) and epicardial cell (-1.0)
					mem_cell_type = 
					- ((temp-end_midwall_cells) / (start_epi_cells-end_midwall_cells));
				}
				else
				{
					// Epicardial cell
					mem_cell_type = EPICELLTYPE;
				}
			}
			
			// Create human ventricular membrane behaviour (remodeling)
			// Set cell type
			// Set I_CaL activation (remodeling factor)
			// Set heart failure factor
			mem = new MembraneHumanVentricleRemodel(mem_cell_type,
													I_CaL_activation,
					                                heart_failure_factor);
            break;
        default:
            // Default membrane behaviour (simple membrane behaviour)
            mem = new MembraneSimple();
            break;
    } 

    // Return pointer to new membrane behaviour object
    return (mem);
}


// Method to create new mechanical behaviour object
Mechanics *Specification::createMechanicalBehaviour()
{
    // Pointer to new mechanical behaviour object
    Mechanics *mech;

    // Create new mechanical behaviour object based on Rice Model 4 or 5
    mech = new MechanicsRice();

	// Set scaling factor contractile element (kPa)
	mech->setScaleContractileElement(tt->getScaleContractileElement());

	// Set scaling factor series elastic element (kPa)
	mech->setScaleSeriesElasticElement(tt->getScaleSeriesElasticElement());

	// Set scaling factor parallel elastic element (kPa)
	mech->setScaleParallelElasticElement(tt->getScaleParallelElasticElement());

	// Set material constant series elastic element (mu-1)
	mech->setMaterialSeriesElasticElement(tt->getMaterialSeriesElasticElement());

	// Set material constant parallel elastic element titin (mu-1)
	mech->setMaterialTitin(tt->getMaterialTitin());

	// Set material constant parallel elastic element collagen (mu-1)
	mech->setMaterialCollagen(tt->getMaterialCollagen());

	// Set reference length for collagen (mu)
	mech->setRefLengthCollagen(tt->getRefLengthCollagen());

	// Set maximum velocity of sarcomere shortening (mum/ms)
	mech->setMaxVelocitySarcomereShortening(tt->getMaxVelocitySarcomereShortening());

	// Set hyperbolic shape of Hill relation (-)
	mech->setHyperbolicShapeHillRelation(tt->getHyperbolicShapeHillRelation());

	// Update tissue thickness
    updateTissueThickness();

    // Update tissue stiffness
    updateTissueStiffness();

    // Set thickness and stiffness
    mech->setThicknessAndStiffness(tissue_thickness,tissue_stiffness);

    // Return pointer to new mechanical behaviour object
    return (mech);
}


// Private method to update pacemaker factor depending on x-position of node
void Specification::updatePacemakerFactor()
{
    // Compute relative x-position of node compared to length of tissue
    double rel_xpos = node_xpos / tissue_length;

    // Determine pacemaker factor depending on relative x-position
    if (rel_xpos < xpos_start_increase_pm)
    {
        // Minimum pacemaker factor
        pacemaker_factor = min_pacemaker_factor;
    }
    else  // rel_xpos >= xpos_start_increase_pm
    {
        if (rel_xpos > xpos_end_increase_pm)
        {
            // Maximum pacemaker factor
            pacemaker_factor = max_pacemaker_factor;
        }
        else // xpos_start_increase_pm <= rel_xpos <= xpos_end_increase_pm
        {
            if (var_pacemaker_factor > 0.0)
            {
                // Use gaussian distribution to determine pacemaker factor
                pacemaker_factor = 
                    aver_pacemaker_factor +
                    var_pacemaker_factor * random_pacemaker->gaussian();

                // Take minimum and maximum into account
                pacemaker_factor = max(pacemaker_factor,min_pacemaker_factor);
                pacemaker_factor = min(pacemaker_factor,max_pacemaker_factor);
            }
            else
            {
                // xpos_start_increase_pm <= rel_xpos <= xpos_end_increase_pm
                // Use linear function to determine pacemaker factor
                if (xpos_start_increase_pm < xpos_end_increase_pm)
                {
                    double weight;
                    weight = (rel_xpos - xpos_start_increase_pm) / 
                             (xpos_end_increase_pm - xpos_start_increase_pm);
                    pacemaker_factor = min_pacemaker_factor + 
                    weight * (max_pacemaker_factor - min_pacemaker_factor);
                }
                else // xpos_start_increase_pm >= xpos_end_increase_pm
                {
                    // Choose average pacemaker factor
                    pacemaker_factor = aver_pacemaker_factor;
                }
            }
        }
    }
}


// Private method to update thickness depending on (x,y)-position of node
void Specification::updateTissueThickness()
{
    // Compute relative x-position of node compared to length of tissue
    double rel_xpos = node_xpos / tissue_length;

    /*-------------------------------------------------------------
    // Compute relative y-position of node compared to width of tissue
    double rel_ypos = node_ypos / tissue_width;

    // Define tissue thickness based on relative (x,y)-position
    // for inhomogeneous slab of tissue
    if (rel_xpos > 0.5 || rel_ypos > 0.5)
    {
        tissue_thickness = min_tissue_thickness;
    }
    else
    {
        double pi = acos(-1.0);  // Pi = 3.14 = acos(-1)
        tissue_thickness = 
        min_tissue_thickness + (max_tissue_thickness - min_tissue_thickness) * 
                               3.0 * cos(rel_xpos * pi) * cos(rel_ypos * pi);
        tissue_thickness = min(tissue_thickness,max_tissue_thickness);
    }
    ------------------------------------------------------------*/

    // Define tissue thickness based on relative x-position 
    // for inhomogeneous fiber
    if (rel_xpos <= 0.45)
    {
        // Maximum thickness for first 45% of fiber
        tissue_thickness = max_tissue_thickness;
    }
    else if (rel_xpos >= 0.55)
    {
        // Minimum thickness for last 45% of fiber
        tissue_thickness = min_tissue_thickness;
    }
    else
    {
        // Interpolated thickness for center 10% of fiber
        tissue_thickness = min_tissue_thickness + 10*(0.55 - rel_xpos) * 
                           (max_tissue_thickness - min_tissue_thickness);
    }
}


// Private method to update stiffness depending on (x,y)-position of node
void Specification::updateTissueStiffness()
{
    // Compute relative x-position of node compared to length of tissue
    double rel_xpos = node_xpos / tissue_length;

    /*------------------------------------------------------------------
    // Compute relative y-position of node compared to width of tissue
    double rel_ypos = node_ypos / tissue_width;

    // Define tissue stiffness based on relative (x,y)-position
    // for inhomogeneous slab of tissue
    if (rel_xpos > 0.5 || rel_ypos > 0.5)
    {
        tissue_stiffness = min_tissue_stiffness;
    }
    else
    {
        double pi = acos(-1.0);  // Pi = 3.14 = acos(-1)
        tissue_stiffness = 
        min_tissue_stiffness + (max_tissue_stiffness - min_tissue_stiffness) * 
                               3.0 * cos(rel_xpos * pi) * cos(rel_ypos * pi);
        tissue_stiffness = min(tissue_stiffness,max_tissue_stiffness);
    }
    -------------------------------------------------------------------*/

    // Define tissue stiffness based on relative x-position 
    // for inhomogeneous fiber
    if (rel_xpos <= 0.45)
    {
        // Maximum stiffness for first 45% of fiber
        tissue_stiffness = max_tissue_stiffness;
    }
    else if (rel_xpos >= 0.55)
    {
        // Minimum stiffness for last 45% of fiber
        tissue_stiffness = min_tissue_stiffness;
    }
    else
    {
        // Interpolated stiffness for center 10% of fiber
        tissue_stiffness = min_tissue_stiffness + 10*(0.55 - rel_xpos) * 
                           (max_tissue_stiffness - min_tissue_stiffness);
    }
}


// Method to print contents on screen
void Specification::print() 
{
    // Print specification parameters on screen
    cout << "Specified tissue length : " << tissue_length << "cm\n";
    cout << "Specified tissue width  : " << tissue_width  << "cm\n";
    cout << "Specified tissue height : " << tissue_height << "cm\n";
    cout << "Seed random number generator : " << seed_nodedim << "\n";

    // Print tissue types on screen
    cout << "Tissue types : \n";
    vector<TissueType *>::iterator typ = tissuetypes->begin();
    for (int i = 0; i < nr_tissuetypes; i++)
    {
         (*typ)->print();
         typ++;
    }
}


// Method to write specification parameters to file
void Specification::write(string filename) 
{
    // Declarations
	string  tt_filename;           // File name for tissue type
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

	// Declaration of iterator for TissueType
	vector<TissueType *>::iterator tt;

	// Write tissue type parameters to file
	tt = tissuetypes->begin();
    for (int i = 0; i < nr_tissuetypes; i++)
    {
		// Construct file name for tissue type
		tt_filename = string(filename);

		// Remove extension .spc from file name
		tt_filename.replace(tt_filename.find(SPCEXT),4,"_");

		// Add name of tissue type
		tt_filename.append(string((*tt)->getName()));

		// Add extension .typ
		tt_filename.append(TYPEXT);

		// Write tissue type parameters to file
		CALL((*tt)->write(tt_filename),ERR_WRITEERR);

		// Next tissue type
		tt++;
    }

    // Open specification parameters file to write
    std::ofstream file (filename.c_str());
    if (!file) 
    {
        cerr << "Cannot open file " << filename << "\n";
        throw Error (ERR_OPENERR);
    }

    // Determine date and time
    datetime[0] = '\0';
    if (time(&timestamp) != -1)
    {
        char *timeString = std::ctime(&timestamp);
        if (timeString != NULL)
        {
            std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
        }
    }

    // Write file header
    file << "% Specification parameters file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
	file << "% " << datetime << "\n";

    // Write specification of tissue dimensions to file
    file << "% Tissue dimensions (cm)\n";
    file << "Tissue:\n";
    file << "   length = " << tissue_length << "\n";
    file << "   width  = " << tissue_width  << "\n";
    file << "   height = " << tissue_height << "\n";
    file << "\n";

    // Write tissue type references to file
    file << "% Tissue types and corresponding membrane models\n";
    file << "% Membrane " << MEM_DEFAULT << " is ";
    file << "Default membrane behaviour (simple)\n";
    file << "% Membrane " << MEM_SIMPLE << " is ";
    file << "Simple membrane behaviour (test)\n";
    file << "% Membrane " << MEM_DIFFUSE << " is ";
    file << "Diffusive membrane behaviour (test)\n";
    file << "% Membrane " << MEM_PEAK << " is ";
    file << "Peak membrane behaviour (test)\n";
    file << "% Membrane " << MEM_BEELER_REUTER << " is ";
    file << "Beeler-Reuter model\n";
    file << "% Membrane " << MEM_BEELER_FAST << " is ";
    file << "Fast version of Beeler-Reuter model\n";
    file << "% Membrane " << MEM_SINUS << " is ";
    file << "Sino-atrial node model\n";
    file << "% Membrane " << MEM_SINUS_LUT << " is ";
    file << "Sino-atrial node model using look-up tables\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM << " is ";
    file << "Human atrial action potential model\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM_LUT << " is ";
    file << "Human atrial action potential model using look-up tables\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM_ACC << " is ";
    file << "Human atrial action potential model creating look-up tables\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM_PACE << " is ";
    file << "Human atrial action potential model with pacemaker current\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM_SAC << " is ";
    file << "Human atrial action potential model with I_sac\n";
    file << "% Membrane " << MEM_HUMAN_ATRIUM_REM << " is ";
    file << "Human atrial action potential model with I_sac and remodeling\n";
    file << "% Membrane " << MEM_VENTRICLE_EPI << " is ";
    file << "Human ventricalur epicardial model\n";
    file << "% Membrane " << MEM_VENTRICLE_MID << " is ";
    file << "Human ventricalur M-cell model\n";
    file << "% Membrane " << MEM_VENTRICLE_ENDO << " is ";
    file << "Human ventricalur endocardial model\n";
    file << "% Membrane " << MEM_PRIEBE_BEUCKELMANN << " is ";
    file << "Human ventricalur Priebe-Beuckelmann model\n";
    file << "% Membrane " << MEM_PB_HEART_FAILURE << " is ";
    file << "Human ventricalur heart failure (Priebe-Beuckelmann)\n";
    file << "% Membrane " << MEM_HUMAN_VENTRICLE_REM << " is ";
    file << "Human ventricalur model with electrical remodeling\n";
    file << "% Tissue types: \n";
    tt = tissuetypes->begin();
    for (int i = 0; i < nr_tissuetypes; i++)
    {
         file << "Tissue type = " << (*tt)->getName() << " : ";
         file << "membrane " << (*membraneindices)[i] << "\n";
         tt++;
    }
    file << "\n";

    // Write create cylinder tissue parameter to file
    file << "% Create cylinder tissue (yes/no)\n";
    if (create_cylinder)
    {
        file << "create_cylinder         : yes\n";
    }
    else
    {
        file << "create_cylinder         : no\n";
    }
    file << "\n";

    // Write brickwall start parameter to file
    file << "% Brickwall start parameter for brickwall tissue\n";
    file << "brickwall_start         : " << brickwall_start << "\n";
    file << "\n";

    // Write parameters to initialize stimulation nodes to file
    file << "% Stimulation time and stimulation interval (milliseconds)\n";
    file << "% Zero or negative stimulation interval means not defined\n";
    file << "stimulation_time_A      : " << 0.001*stimulation_time_A << "\n";
    if (stimulation_interval_A == NOTDEFINED)
    {
        // No stimulation interval defined
        file << "stimulation_interval_A  : 0\n";
    }
    else
    {
        // Stimulation interval defined: convert to milliseconds
        file << "stimulation_interval_A  : ";
        file << 0.001 * stimulation_interval_A << "\n";
    }
    file << "stimulation_time_B      : " << 0.001*stimulation_time_B << "\n";
    if (stimulation_interval_B == NOTDEFINED)
    {
        // No stimulation interval defined
        file << "stimulation_interval_B  : 0\n";
    }
    else
    {
        // Stimulation interval defined: convert to milliseconds
        file << "stimulation_interval_B  : ";
        file << 0.001 * stimulation_interval_B << "\n";
    }
    file << "stimulation_time_C      : " << 0.001*stimulation_time_C << "\n";
    if (stimulation_interval_C == NOTDEFINED)
    {
        // No stimulation interval defined
        file << "stimulation_interval_C  : 0\n";
    }
    else
    {
        // Stimulation interval defined: convert to milliseconds
        file << "stimulation_interval_C  : ";
        file << 0.001 * stimulation_interval_C << "\n";
    }
    file << "\n";

    // Write parameters for defibrillation timing to file
    file << "% Defibrillation start and end time (milliseconds)\n";
    file << "% Zero or negative end time means no defibrillation shock\n";
    file << "defibrillation_start    : " << 0.001*defib_starttime << "\n";
    if (!defib_defined)
    {
        // No defibrillation shock defined
        file << "defibrillation_end      : 0\n";
    }
    else
    {
        // Defibrillation shock defined: convert end time to milliseconds
        file << "defibrillation_end      : ";
        file << 0.001 * defib_endtime << "\n";
    }
    file << "\n";

    // Write parameters for defibrillation potentials to file
    // Convert anodal and cathodal potential to V
    file << "% Anodal and cathodal potential for defibrillation shock (V)\n";
    file << "anodal_potential        : " << 0.001 * anodal_potential << "\n";
    file << "cathodal_potential      : " << 0.001 * cathodal_potential << "\n";
    file << "\n";

    // Write parameters for the distribution of the pacemaker factor to file
    file << "% Parameters for the distribution of the pacemaker factor\n";
    file << "min_pacemaker_factor    : " << min_pacemaker_factor << "\n";
    file << "max_pacemaker_factor    : " << max_pacemaker_factor << "\n";
    file << "aver_pacemaker_factor   : " << aver_pacemaker_factor << "\n";
    file << "var_pacemaker_factor    : " << var_pacemaker_factor << "\n";
    file << "xpos_start_increase_pm  : " << xpos_start_increase_pm << "\n";
    file << "xpos_end_increase_pm    : " << xpos_end_increase_pm << "\n";
    file << "\n";

    // Write parameters for the distribution of tissue thickness to file
    file << "% Parameters for the distribution of tissue thickness\n";
    file << "min_tissue_thickness    : " << min_tissue_thickness << "\n";
    file << "max_tissue_thickness    : " << max_tissue_thickness << "\n";
    file << "\n";

    // Write parameters for the distribution of tissue stiffness to file
    file << "% Parameters for the distribution of tissue stiffness\n";
    file << "min_tissue_stiffness    : " << min_tissue_stiffness << "\n";
    file << "max_tissue_stiffness    : " << max_tissue_stiffness << "\n";
    file << "\n";

	// Write parameters for the distribution of cell type to file
	file << "% Homogeneous or inhomogeneous distribution of cell type (yes/no)\n";
	if (homogeneous_cell_type)
	{
		file << "homogeneous_cell_type   : yes\n";
	}
	else
	{
		file << "homogeneous_cell_type   : no\n";
	}
	file << "\n";
	file << "% Parameter between -1.0 and 1.0 for homogeneous cell type\n";
	file << "% Epicardial cell    : -1.0\n";
	file << "% Midmyocardial cell :  0.0\n";
	file << "% Endocardial cell   :  1.0\n";
	file << "cell_type               : -1.0\n";
	file << "\n";
	file << "% Parameters for inhomogeneous distribution of cell type\n";
	file << "% 0.0 is beginning of fiber and 1.0 is end of fiber\n";
	file << "end_endo_cells          : " << end_endo_cells << "\n";
	file << "start_midwall_cells     : " << start_midwall_cells << "\n";
	file << "end_midwall_cells       : " << end_midwall_cells << "\n";
	file << "start_epi_cells         : " << start_epi_cells << "\n";
	file << "\n";

    // Write parameters for edge remodeling to simulate fibrosis to file
    file << "% Parameters for edge remodeling to simulate fibrosis\n";
    file << "initial_fibrosis_factor : " << initial_fibrosis_factor << "\n";
    file << "final_fibrosis_factor   : " << final_fibrosis_factor << "\n";
    file << "intervaltime_fibrosis   : " << 0.001*intervaltime_fibrosis << "\n";
    file << "endtime_fibrosis        : " << 0.001*endtime_fibrosis << "\n";
    file << "\n";

    // Write parameters for remodeling longitudinal gap junctions to file
    file << "% Parameters for remodeling longitudinal gap junctions\n";
    file << "max_longgap_factor      : " << max_longgap_factor << "\n";
    file << "min_longgap_factor      : " << min_longgap_factor << "\n";
    file << "aver_longgap_factor     : " << aver_longgap_factor << "\n";
    file << "var_longgap_factor      : " << var_longgap_factor << "\n";
    file << "intervaltime_longgap    : " << 0.001*intervaltime_longgap << "\n";
    file << "endtime_longgap         : " << 0.001*endtime_longgap << "\n";
    file << "\n";

    // Write parameters for remodeling transverse gap junctions to file
    file << "% Parameters for remodeling transverse gap junctions\n";
    file << "max_transgap_factor     : " << max_transgap_factor << "\n";
    file << "min_transgap_factor     : " << min_transgap_factor << "\n";
    file << "aver_transgap_factor    : " << aver_transgap_factor << "\n";
    file << "var_transgap_factor     : " << var_transgap_factor << "\n";
    file << "intervaltime_transgap   : " << 0.001*intervaltime_transgap << "\n";
    file << "endtime_transgap        : " << 0.001*endtime_transgap << "\n";
    file << "\n";

	// Write flag for adjustment conductivity to stretch
	file << "% Adjustment of conductivity to local stretch (yes/no)\n";
	if (adjust_conductivity)
	{
		file << "adjustConductivity			 : yes\n";
	}
	else
	{
		file << "adjustConductivity			 : no\n";
	}
	file << "\n";

    // Write flag for electrophysiological remodeling to file
    file << "% Electrophysiological remodeling (yes/no)\n";
    if (remodel_electro)
    {
        file << "remodel_electro         : yes\n";
    }
    else
    {
        file << "remodel_electro         : no\n";
    }
    file << "\n";

	// Write flag to change cell type during electrophysiological
	// remodeling to file
    file << "% Change cell type for electrophysiological remodeling (yes/no)\n";
    if (remodel_celltype)
    {
        file << "remodel_celltype        : yes\n";
    }
    else
    {
        file << "remodel_celltype        : no\n";
    }
    file << "\n";

    // Write flag for active / total work for remodeling to file
    file << "% Use active work or total work for remodeling (active/total)\n";
    if (remodel_activework)
    {
        file << "remodel_work            : active\n";
    }
    else
    {
        file << "remodel_work            : total\n";
    }
    file << "\n";

    // Write flag for using target work for remodeling to file
    file << "% Use target active/total work for remodeling (yes/no)\n";
    if (remodel_targetwork)
    {
        file << "remodel_targetwork      : yes\n";
    }
    else
    {
        file << "remodel_targetwork      : no\n";
    }
    file << "\n";

    // Write target for active work and for total work to file
    file << "% Targets for active and total work (kW/m3)\n";
    file << "target_activework       : " << target_activework << "\n";
    file << "target_totalwork        : " << target_totalwork  << "\n";
    file << "\n";

    // Write mechanical behavior 
    // (isotonic/isometric/isosarcometric/cardiaccycle/circadapt/none) to file
    file << "% Mechanical behavior: isotonic/isometric/isosarcometric/cardiaccycle/circadapt/none\n";
    switch (mechanical_behavior)
    {
        case ISOTONIC:
             file << "mechanical_behavior     : isotonic\n";
             break;
        case ISOMETRIC:
             file << "mechanical_behavior     : isometric\n";
             break;
        case ISOSARCOMETRIC:
             file << "mechanical_behavior     : isosarcometric\n";
             break;
        case CARDIACCYCLE:
             file << "mechanical_behavior     : cardiaccycle\n";
             break;
	    case CIRCADAPT:
             file << "mechanical_behavior     : circadapt\n";
             break;
        case NOMECHANICS:
             file << "mechanical_behavior     : none\n";
             break;
        default:
             file << "mechanical_behavior     : none\n";
             break;
    }
    file << "\n";

    // Write total force applied to tissue to file
    file << "% Force applied to tissue for isotonic simulation (mN)\n";
    file << "isotonic_force          : " << isotonic_force << "\n";
    file << "\n";

    // Write total stretch applied to tissue to file
    file << "% Stretch applied to tissue for isometric simulation\n";
    file << "isometric_stretch       : " << isometric_stretch << "\n";
    file << "\n";

    // Write sarcomere length for isosarcometric simulation to file
    file << "% Sarcomere length for isosarcometric simulation (mu)\n";
    file << "isosarcometric_length   : " << isosarcometric_length << "\n";
    file << "\n";

    // Write preload and afterload force for cardiac cycle simulation to file
    file << "% Forces (mN) for cardiac cycle simulation\n";
    file << "resting_force           : " << resting_force << "\n";
    file << "preload_force           : " << preload_force << "\n";
    file << "afterload_force         : " << afterload_force << "\n";
    file << "\n";

    // Write relative permeabilities for stretch-activated current to file
    file << "% Relative permeabilities for stretch-activated current I_sac\n";
    file << "% Sum of permeabilities must be one\n";
    file << "perm_sac_Na             : " << perm_sac_Na << "\n";
    file << "perm_sac_K              : " << perm_sac_K  << "\n";
    file << "perm_sac_Ca             : " << perm_sac_Ca << "\n";
    file << "\n";

    // Write maximum conductance for I_sac to file
    file << "% Maximum conductance (microm/s) for I_sac\n";
    file << "% Default value is " << MAXISACCONDUCTANCE << " microm/s\n";
    file << "max_Isac_conductance    : " << max_Isac_conductance << "\n";
    file << "\n";

    // Write maximum conductance for I_Na (Courtemanche 1998) to file
    file << "% Maximum conductance (nS/pF) for I_Na (Courtemanche 1998)\n";
    file << "% Default value is " << MAXINACONDUCTANCE << " nS/pF\n";
    file << "max_INa_conductance     : " << max_INa_conductance << "\n";
    file << "\n";

    // Write maximum conductance for I_to (Courtemanche 1998) to file
    file << "% Maximum conductance (nS/pF) for I_to (Courtemanche 1998)\n";
    file << "% Default value is " << MAXITOCONDUCTANCE << " nS/pF\n";
    file << "max_Ito_conductance     : " << max_Ito_conductance << "\n";
    file << "\n";

    // Write maximum conductance for I_Ca,L (Courtemanche 1998) to file
    file << "% Maximum conductance (nS/pF) for I_Ca,L (Courtemanche 1998)\n";
    file << "% Default value is " << MAXICALCONDUCTANCE << " nS/pF\n";
    file << "max_ICaL_conductance    : " << max_ICaL_conductance << "\n";
    file << "\n";

	// Write maximum conductance for I_K1 (Courtemanche 1998) to file
    file << "% Maximum conductance (nS/pF) for I_K1 (Courtemanche 1998)\n";
    file << "% Default value is " << MAXIKONECONDUCTANCE << " nS/pF\n";
    file << "max_IKone_conductance   : " << max_IKone_conductance << "\n";
    file << "\n";

    // Write parameter for I_CaL activation (Kuijpers 2007) to file
    file << "% Parameter for I_CaL activation between -1.0 and 1.0\n";
    file << "% Default value is " << ICALACTIVATION << "\n";
    file << "I_CaL_activation        : " << I_CaL_activation << "\n";
    file << "\n";

	// Write parameter for heart failure to file
    file << "% Parameter for heart failure between 0.0 (no HF) and 1.0 (100% HF)\n";
    file << "% Default value is " << HEARTFAILUREFACTOR << "\n";
    file << "heart_failure_factor    : " << heart_failure_factor << "\n";
    file << "\n";

    // Write seeds to initialize random number generators to file
    file << "% Seeds to initialize random number generators\n";
    file << "seed_nodedim            : " << seed_nodedim << "\n";
    file << "seed_pacemaker          : " << seed_pacemaker << "\n";
    file << "seed_fibrosis           : " << seed_fibrosis << "\n";
    file << "seed_longgap            : " << seed_longgap << "\n";
    file << "seed_transgap           : " << seed_transgap << "\n";
    file << "\n";

    // End of file
    file << "% End of specification parameters file: " << filename << "\n";

    // Close specification parameters file
    file.close();
}


// Method to read specification parameters from file
void Specification::read(string filename) 
{
    // Declarations
    Scanner        *scanner;
    TissueType     *tissuetype;
    vector<string> *names;
    int             nr_names;
    int             CurSym;    // Internal reference to Current Symbol

    // Declaration of strings in C++ and C style to construct file name
    string tissuetypefilename;              // File name for tissue type (C++)
    char   c_tissuetypefilename[MAXNAMLEN]; // File name for tissue type (C)
    
    // Open configuration parameters file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Initialize vector of tissue type names
    names = new vector<string>(MAXNRTISSUETYPES);
    nr_names = 0;

    // Parse specification parameters file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF)
    {
         switch (CurSym)
         {
             case T_TISSUE:
                 CurSym = scanner->getNextSym();
                 while (CurSym == T_LENGTH || CurSym == T_WIDTH ||
                        CurSym == T_HEIGHT)
                 {
                     switch (CurSym)
                     {
                         case T_LENGTH:
                             tissue_length = scanner->expectDouble();
                             break;
                         case T_WIDTH:
                             tissue_width = scanner->expectDouble();
                             break;
                         case T_HEIGHT:
                             tissue_height = scanner->expectDouble();
                             break;
                         default:
                             cerr << "Error at line ";
                             cerr << scanner->getCurLine() << ": ";
                             cerr << scanner->symToString(CurSym);
                             cerr << " not expeced\n";
                             break;
                     } // switch
                     CurSym = scanner->getNextSym();
                 } // while
                 break;
             case T_TISSUE_TYPE:
                 // Read tissue type name
                 (*names)[nr_names] = scanner->expectString();
                 // Read membrane type for tissue type
                 scanner->expectSym(T_COLON);
                 scanner->getNextSym();
                 if (scanner->getCurToken() == "membrane")
                 {
                      (*membraneindices)[nr_names] = scanner->expectInt();

                      // Check if look-up tables are required
                      if (scanner->getCurValue() == MEM_HUMAN_ATRIUM_LUT)
                      {
                          // Look-up tables are required
                          uselookuptables = true;
                      }
                 }
                 else
                 {
                     // Parse error
                     cout << "membrane expected at line ";
                     cout << scanner->getCurLine() << "\n";
                     (*membraneindices)[nr_names] = MEM_DEFAULT;
                 }
                 // Increase number of tissue type names
                 nr_names++;
                 // Scan next symbol
                 CurSym = scanner->getNextSym();
                 break;
             case T_STRING:
                 if (scanner->getCurToken() == "create_cylinder")
                 {
                     scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     create_cylinder = (answer == "yes");
                 }
                 else if (scanner->getCurToken() == "brickwall_start")
                 {
                     scanner->expectSym (T_COLON);
                     brickwall_start = scanner->expectInt();
                 }
                 else if (scanner->getCurToken() == "stimulation_time_A")
                 {
                     scanner->expectSym (T_COLON);
                     stimulation_time_A = (Time) (1000*scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "stimulation_time_B")
                 {
                     scanner->expectSym (T_COLON);
                     stimulation_time_B = (Time) (1000*scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "stimulation_time_C")
                 {
                     scanner->expectSym (T_COLON);
                     stimulation_time_C = (Time) (1000*scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "stimulation_interval_A")
                 {
                     scanner->expectSym (T_COLON);
                     double inputval = scanner->expectDouble();
                     if (inputval > 0.0)
                     {
                         // Convert input value to microseconds
                         stimulation_interval_A = (Time) (1000 * inputval);
                     }
                     else 
                     {
                         // Zero or negative input value means not defined
                         stimulation_interval_A = NOTDEFINED;
                     }
                 }
                 else if (scanner->getCurToken() == "stimulation_interval_B")
                 {
                     scanner->expectSym (T_COLON);
                     double inputval = scanner->expectDouble();
                     if (inputval > 0.0)
                     {
                         // Convert input value to microseconds
                         stimulation_interval_B = (Time) (1000 * inputval);
                     }
                     else 
                     {
                         // Zero or negative input value means not defined
                         stimulation_interval_B = NOTDEFINED;
                     }
                 }
                 else if (scanner->getCurToken() == "stimulation_interval_C")
                 {
                     scanner->expectSym (T_COLON);
                     double inputval = scanner->expectDouble();
                     if (inputval > 0.0)
                     {
                         // Convert input value to microseconds
                         stimulation_interval_C = (Time) (1000 * inputval);
                     }
                     else 
                     {
                         // Zero or negative input value means not defined
                         stimulation_interval_C = NOTDEFINED;
                     }
                 }
                 else if (scanner->getCurToken() == "defibrillation_start")
                 {
                     scanner->expectSym (T_COLON);
                     defib_starttime = (Time) (1000*scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "defibrillation_end")
                 {
                     scanner->expectSym (T_COLON);
                     double inputval = scanner->expectDouble();
                     if (inputval > 0.0)
                     {
                         // Defibrillation shock defined
                         defib_defined = true;

                         // Convert input value to microseconds
                         defib_endtime = (Time) (1000 * inputval);
                     }
                     else 
                     {
                         // Defibrillation shock not defined
                         defib_defined = false;

                         // Zero or negative input value means not defined
                         defib_endtime = NOTDEFINED;
                     }
                 }
                 else if (scanner->getCurToken() == "anodal_potential")
                 {
                     // Convert anodal potential from V to mV
                     scanner->expectSym (T_COLON);
                     anodal_potential = 1000 * scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "cathodal_potential")
                 {
                     // Convert cathodal potential from V to mV
                     scanner->expectSym (T_COLON);
                     cathodal_potential = 1000 * scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "min_pacemaker_factor")
                 {
                     scanner->expectSym (T_COLON);
                     min_pacemaker_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_pacemaker_factor")
                 {
                     scanner->expectSym (T_COLON);
                     max_pacemaker_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "aver_pacemaker_factor")
                 {
                     scanner->expectSym (T_COLON);
                     aver_pacemaker_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "var_pacemaker_factor")
                 {
                     scanner->expectSym (T_COLON);
                     var_pacemaker_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "xpos_start_increase_pm")
                 {
                     scanner->expectSym (T_COLON);
                     xpos_start_increase_pm = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "xpos_end_increase_pm")
                 {
                     scanner->expectSym (T_COLON);
                     xpos_end_increase_pm = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "min_tissue_thickness")
                 {
                     scanner->expectSym (T_COLON);
                     min_tissue_thickness = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_tissue_thickness")
                 {
                     scanner->expectSym (T_COLON);
                     max_tissue_thickness = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "min_tissue_stiffness")
                 {
                     scanner->expectSym (T_COLON);
                     min_tissue_stiffness = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_tissue_stiffness")
                 {
                     scanner->expectSym (T_COLON);
                     max_tissue_stiffness = scanner->expectDouble();
                 }
				 else if (scanner->getCurToken() == "homogeneous_cell_type")
				 {
					 scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     homogeneous_cell_type = (answer == "yes");
				 }
				 else if (scanner->getCurToken() == "cell_type")
				 {
					 scanner->expectSym (T_COLON);
                     cell_type = scanner->expectDouble();
				 }
				 else if (scanner->getCurToken() == "end_endo_cells")
				 {
					 scanner->expectSym (T_COLON);
					 end_endo_cells = scanner->expectDouble();
				 }
				 else if (scanner->getCurToken() == "start_midwall_cells")
				 {
					 scanner->expectSym (T_COLON);
					 start_midwall_cells = scanner->expectDouble();
				 }
				 else if (scanner->getCurToken() == "end_midwall_cells")
				 {
					 scanner->expectSym (T_COLON);
					 end_midwall_cells = scanner->expectDouble();
				 }
				 else if (scanner->getCurToken() == "start_epi_cells")
				 {
					 scanner->expectSym (T_COLON);
					 start_epi_cells = scanner->expectDouble();
				 }
				 else if (scanner->getCurToken() == "initial_fibrosis_factor")
                 {
                     scanner->expectSym (T_COLON);
                     initial_fibrosis_factor = scanner->expectDouble();
				 }
                 else if (scanner->getCurToken() == "final_fibrosis_factor")
                 {
                     scanner->expectSym (T_COLON);
                     final_fibrosis_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "intervaltime_fibrosis")
                 {
                     scanner->expectSym (T_COLON);
                     intervaltime_fibrosis = 
                         (Time) (1000 * scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "endtime_fibrosis")
                 {
                     scanner->expectSym (T_COLON);
                     endtime_fibrosis = (Time) (1000 * scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "max_longgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     max_longgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "min_longgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     min_longgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "aver_longgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     aver_longgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "var_longgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     var_longgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "intervaltime_longgap")
                 {
                     scanner->expectSym (T_COLON);
                     intervaltime_longgap = 
                         (Time) (1000 *  scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "endtime_longgap")
                 {
                     scanner->expectSym (T_COLON);
                     endtime_longgap = (Time) (1000 * scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "max_transgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     max_transgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "min_transgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     min_transgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "aver_transgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     aver_transgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "var_transgap_factor")
                 {
                     scanner->expectSym (T_COLON);
                     var_transgap_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "intervaltime_transgap")
                 {
                     scanner->expectSym (T_COLON);
                     intervaltime_transgap = 
                          (Time) (1000 * scanner->expectDouble());
                 }
                 else if (scanner->getCurToken() == "endtime_transgap")
                 {
                     scanner->expectSym (T_COLON);
                     endtime_transgap = (Time) (1000 * scanner->expectDouble());
                 }
				 else if (scanner->getCurToken() == "adjustConductivity")
				 {
					 scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     adjust_conductivity = (answer == "yes");
				 }
                 else if (scanner->getCurToken() == "remodel_electro")
                 {
                     scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     remodel_electro = (answer == "yes");
                 }
				 else if (scanner->getCurToken() == "remodel_celltype")
                 {
                     scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     remodel_celltype = (answer == "yes");
                 }
                 else if (scanner->getCurToken() == "remodel_work")
                 {
                     scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     remodel_activework = (answer == "active");
                 }
                 else if (scanner->getCurToken() == "remodel_targetwork")
                 {
                     scanner->expectSym (T_COLON);
                     string answer = scanner->expectString();
                     remodel_targetwork = (answer == "yes");
                 }
                 else if (scanner->getCurToken() == "target_activework")
                 {
                     scanner->expectSym (T_COLON);
                     target_activework = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "target_totalwork")
                 {
                     scanner->expectSym (T_COLON);
                     target_totalwork = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "mechanical_behavior")
                 {
                     scanner->expectSym (T_COLON);
                     string behavior = scanner->expectString();
                     if (behavior == "isotonic")
                     {
                         mechanical_behavior = ISOTONIC;
                     }
                     else if (behavior == "isometric")
                     {
                         mechanical_behavior = ISOMETRIC;
                     }
                     else if (behavior == "isosarcometric")
                     {
                         mechanical_behavior = ISOSARCOMETRIC;
                     }
                     else if (behavior == "cardiaccycle")
                     {
                         mechanical_behavior = CARDIACCYCLE;
                     }
					 else if (behavior == "circadapt")
                     {
                         mechanical_behavior = CIRCADAPT;
                     }
                     else
                     {
                         mechanical_behavior = NOMECHANICS;
                     }
				 }
                 else if (scanner->getCurToken() == "isotonic_force")
                 {
                     scanner->expectSym (T_COLON);
                     isotonic_force = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "isometric_stretch")
                 {
                     scanner->expectSym (T_COLON);
                     isometric_stretch = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "isosarcometric_length")
                 {
                     scanner->expectSym (T_COLON);
                     isosarcometric_length = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "resting_force")
                 {
                     scanner->expectSym (T_COLON);
                     resting_force = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "preload_force")
                 {
                     scanner->expectSym (T_COLON);
                     preload_force = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "afterload_force")
                 {
                     scanner->expectSym (T_COLON);
                     afterload_force = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "perm_sac_Na")
                 {
                     scanner->expectSym (T_COLON);
                     perm_sac_Na = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "perm_sac_K")
                 {
                     scanner->expectSym (T_COLON);
                     perm_sac_K = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "perm_sac_Ca")
                 {
                     scanner->expectSym (T_COLON);
                     perm_sac_Ca = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_Isac_conductance")
                 {
                     scanner->expectSym (T_COLON);
                     max_Isac_conductance = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_INa_conductance")
                 {
                     scanner->expectSym (T_COLON);
                     max_INa_conductance = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_Ito_conductance")
                 {
                     scanner->expectSym (T_COLON);
                     max_Ito_conductance = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "max_ICaL_conductance")
                 {
                     scanner->expectSym (T_COLON);
                     max_ICaL_conductance = scanner->expectDouble();
                 }
				 else if (scanner->getCurToken() == "max_IKone_conductance")
                 {
                     scanner->expectSym (T_COLON);
                     max_IKone_conductance = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "I_CaL_activation")
                 {
                     scanner->expectSym (T_COLON);
                     I_CaL_activation = scanner->expectDouble();
                 }
				 else if (scanner->getCurToken() == "heart_failure_factor")
                 {
                     scanner->expectSym (T_COLON);
                     heart_failure_factor = scanner->expectDouble();
                 }
                 else if (scanner->getCurToken() == "seed_nodedim")
                 {
                     scanner->expectSym (T_COLON);
                     seed_nodedim = scanner->expectInt();
                 }
                 else if (scanner->getCurToken() == "seed_pacemaker")
                 {
                     scanner->expectSym (T_COLON);
                     seed_pacemaker = scanner->expectInt();
                 }
                 else if (scanner->getCurToken() == "seed_fibrosis")
                 {
                     scanner->expectSym (T_COLON);
                     seed_fibrosis = scanner->expectInt();
                 }
                 else if (scanner->getCurToken() == "seed_longgap")
                 {
                     scanner->expectSym (T_COLON);
                     seed_longgap = scanner->expectInt();
                 }
                 else if (scanner->getCurToken() == "seed_transgap")
                 {
                     scanner->expectSym (T_COLON);
                     seed_transgap = scanner->expectInt();
                 }
                 else
                 {
                     // Parse error
                     cout << scanner->getCurToken() << " not expected ";
                     cout << "at line " << scanner->getCurLine() << "\n";
                 }
                 CurSym = scanner->getNextSym();
                 break;
             default:
                 cerr << "Error at line " << scanner->getCurLine() << ": ";
                 cerr << scanner->symToString(CurSym) << " not expected\n";
                 CurSym = scanner->getNextSym();
                 break;
         } // switch
    } // while

    // Close specification parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner 
    delete scanner;
    scanner = NULL;

    // Set maximum conductance for I_Na (Courtemanche 1998)
    MembraneHumanAtrium::setMaxInaConductance(max_INa_conductance);
    MembraneHumanAtriumPacemaker::setMaxInaConductance(max_INa_conductance);
    MembraneHumanAtriumRemodel::setMaxInaConductance(max_INa_conductance);
    MembraneHumanAtriumSac::setMaxInaConductance(max_INa_conductance);

    // Set maximum conductance for I_to (Courtemanche 1998)
    MembraneHumanAtrium::setMaxItoConductance(max_Ito_conductance);
    MembraneHumanAtriumPacemaker::setMaxItoConductance(max_Ito_conductance);
    MembraneHumanAtriumRemodel::setMaxItoConductance(max_Ito_conductance);
    MembraneHumanAtriumSac::setMaxItoConductance(max_Ito_conductance);

    // Set maximum conductance for I_Ca,L (Courtemanche 1998)
    MembraneHumanAtrium::setMaxICaLConductance(max_ICaL_conductance);
    MembraneHumanAtriumPacemaker::setMaxICaLConductance(max_ICaL_conductance);
    MembraneHumanAtriumRemodel::setMaxICaLConductance(max_ICaL_conductance);
    MembraneHumanAtriumSac::setMaxICaLConductance(max_ICaL_conductance);

	// Set maximum conductance for I_K1 (Courtemanche 1998)
	MembraneHumanAtrium::setMaxIKoneConductance(max_IKone_conductance);
    MembraneHumanAtriumPacemaker::setMaxIKoneConductance(max_IKone_conductance);
    MembraneHumanAtriumRemodel::setMaxIKoneConductance(max_IKone_conductance);
    MembraneHumanAtriumSac::setMaxIKoneConductance(max_IKone_conductance);

    // Consistency check: 
    // Electrophysiological remodeling is only possible when
    // cardiac cycle is simulated
    if (remodel_electro && !cardiacCycleSimulation() && !circAdaptSimulation())
    {
        // Print warning message
        cerr << "WARNING: Electrophysiological remodeling is only ";
        cerr << "possible when cardiac cycle is simulated!\n";

        // Reset flag for electrophysiological remodeling
        remodel_electro = false;
    }

    // Create tissue types and read tissue type parameters from file
    for (int i = 0; i < nr_names; i++)
    {
        // Construct file name for tissue type
        tissuetypefilename = string((*names)[i]);
        snprintf(c_tissuetypefilename, sizeof(c_tissuetypefilename), "%s", tissuetypefilename.c_str());
        strncat(c_tissuetypefilename, TYPEXT,
                sizeof(c_tissuetypefilename) - strlen(c_tissuetypefilename) - 1);  // Add extension .typ
        tissuetypefilename = string(c_tissuetypefilename);

		// Write message to screen
		cout << "Read tissue parameters from file ";
		cout << tissuetypefilename << "\n";

        // Create tissue type and read parameters from file
        tissuetype = new TissueType(tissuetypefilename);
        CALL (addTissueType(tissuetype),ERR_FUNCERROR);
    }

    // Destroy random number generators
    if (random_nodedim   != NULL) delete random_nodedim;
    if (random_pacemaker != NULL) delete random_pacemaker;
    if (random_fibrosis  != NULL) delete random_fibrosis;
    if (random_longgap   != NULL) delete random_longgap;
    if (random_transgap  != NULL) delete random_transgap;

    // Create random number generators
    random_nodedim   = new Random(seed_nodedim);
    random_pacemaker = new Random(seed_pacemaker);
    random_fibrosis  = new Random(seed_fibrosis);
    random_longgap   = new Random(seed_longgap);
    random_transgap  = new Random(seed_transgap);
}

