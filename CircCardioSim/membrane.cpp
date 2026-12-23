#include <iostream>
#include <string>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "lookuptablemanager.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: Membrane                                                |
| Base class for simulation of membrane behavior.                |
|                                                                |
| Nico Kuijpers, January 26, 2001                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
|                                                                |
| Updated for stimulation and sino-atrial node behaviour         |
| Nico Kuijpers, January 7, 2002                                 |
|                                                                |
| Method updateAccuracy() changed.                               |
| Fields old_mempot and accuratime removed.                      |
| Nico Kuijpers, August 2, 2002                                  |
|                                                                |
| Simulation of electroporation added.                           |
| Nico Kuijpers, November 18, 2004                               |
|                                                                |
| Method setRemodeling() updated                                 |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Stimulation nodes A, B, C                                      |
| Nico Kuijpers, May 11, 2007                                    |
+---------------------------------------------------------------*/

// Definition of electroporation flag
bool Membrane::electroporation = false;

// Definition of time steps for look-up tables for gating variables
Time Membrane::small_mem_timestep  = SMALLMEMTIMESTEP;
Time Membrane::medium_mem_timestep = MEDIUMMEMTIMESTEP;
Time Membrane::large_mem_timestep  = LARGEMEMTIMESTEP;


// Constructor
Membrane::Membrane()
{
    // Default initialization
    initialize();
}


// Virtual destructor
Membrane::~Membrane()
{
    // Nothing
}


// Protected method for default initialization
// This method should be called by constructors only
void Membrane::initialize()
{
    // Initialize membrane type
    memtype = MEM_DIFFUSE;

    // Initialize membrane current
    memcurrent = 0.0;

    // Initialize time when membrane behaviour was last updated
    lastupdate = NOTDEFINED;

    // Initialize type of node as default
    type = NODE;

    // Initialize polarization state
    polstate = EXCITABLE;

    // Initialize time for next stimulation
    nextstim = NOTDEFINED;

    // Initialize time between two stimulations
    stiminterval = NOTDEFINED;

    // Initialize length of refractory period (default value)
    refracperiod = REFRACPERIOD;

    // Initialize start of refractory period (not defined)
    refracperiod_start = NOTDEFINED;

    // Initialize simulation accuracy
    accuracy = LOWACCURACY;

    // Initialize intracellular calcium concentration
    calcium = INITCALCIUMCONC;

    // Initialize pointer to look-up table manager
    lutman = NULL;

    // Initialize membrane conductivity due to electroporation
    Gdefib = 0.0;
}


// Protected method to set membrane type
void Membrane::setMembraneType (MemType typenr)
{
    // Range check
    if (typenr >= 0 && typenr < NR_MEMBRANETYPES)
    {
        memtype = typenr;
    }
    else
    {
        memtype = MEM_DEFAULT;
        cerr << "ERROR: Wrong membrane type\n";
        throw Error (ERR_OUT_OF_RANGE);
    }
}


// Method to set type of node
void Membrane::setType (NodeType tp)
{
    // Consistency check
    if (tp != NODE && tp != STIMNODEA && tp != STIMNODEB &&
        tp != STIMNODEC && tp != SEMIDEADNODE && tp != FULLDEADNODE &&
        tp != REFRACNODE && tp != REENTRYNODE && tp != MONITORNODE &&
        tp != SINUSNODE && tp != ACCURATENODE && tp != ANODALNODE &&
        tp != CATHODALNODE)
    {
        // Wrong type
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Set type for node (use bitwise OR to set bit)
        type |= tp;

        // Default settings for stimulation nodes
        if (isType(STIMNODEA) || isType(STIMNODEB) || isType(STIMNODEC))
        {
            // Repeated stimulaton
            setStimulation(DEFSTIMTIME,DEFSTIMINTERVAL);
        }

        // Default settings for sino-atrial node
        if (isType(SINUSNODE))
        {
            // Repeated stimulaton
            // DEBUG LEAVE OUT
            // setStimulation(DEFSINUSTIME,DEFSINUSINTERVAL);
        }

        // Semi-dead, full-dead and refractory nodes become inactive
        if (isType(SEMIDEADNODE) || isType(FULLDEADNODE) || isType(REFRACNODE))
        {
             polstate = INACTIVE;
        }

        // Change state to refractory for refractory nodes
        if (isType(REFRACNODE))
        {
            // Change membrane state to refractory
            setRefractory();

            // Define start of refractory period (simulation time 0)
            refracperiod_start = DEFSTARTTIME;
        }
    }
}


// Method to reset type of node
void Membrane::resetType (NodeType tp)
{
    // Consistency check
    if (tp != NODE && tp != STIMNODEA && tp != STIMNODEB &&
        tp != STIMNODEC && tp != SEMIDEADNODE && tp != FULLDEADNODE &&
        tp != REFRACNODE && tp != REENTRYNODE && tp != MONITORNODE &&
        tp != SINUSNODE && tp != ACCURATENODE && tp != ANODALNODE &&
        tp != CATHODALNODE)
    {
        // Wrong type
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        if (tp == NODE)
        {
            // Reset all type settings
            type = tp;
        }
        else
        {
            // Reset type for node only when set
            if (isType(tp))
            {
                // Use bitwise XOR to reset bit
                type ^= tp;
            }
        }
    }
}


// Method to set stimulation time
void Membrane::setStimulation (Time stimulationtime)
{
    // Consistency check
    if (!isType(STIMNODEA) && !isType(STIMNODEB) && !isType(STIMNODEC) &&
        !isType(SINUSNODE) && !isType(REENTRYNODE))
    {
        cerr << "WARNING: Set stimulation time for wrong type of node!\n";
        cerr << "         Type " << type << "\n";
    }

    // Set stimulation time
    nextstim = stimulationtime;
}


// Method to set stimulation time and stimulation interval
void Membrane::setStimulation (Time stimulationtime, Time intervaltime)
{
    // Set stimulation time
    setStimulation (stimulationtime);

    // Set stimulation interval
    stiminterval = intervaltime;
}


// Method to set length of refractory period
void Membrane::setRefracPeriod (Time refrac)
{
    // Set next stimulation for reentry nodes
    if (isType(REENTRYNODE) && refracperiod_start != NOTDEFINED)
    {
        // Set stimulation
        setStimulation(refracperiod_start + refrac + LARGETIMESTEP);
    }

    // Set length of refractory period
    refracperiod = refrac;

    // Reset start of refractory period
    refracperiod_start = NOTDEFINED;
}


// Method to change membrane state to refractory
void Membrane::setRefractory()
{
    // Set membrane state
    polstate = REFRACTORY;
}


// Method to change membrane state to excitable
void Membrane::setExcitable()
{
    // Set membrane state
    polstate = EXCITABLE;
}


// Method to check whether membrane is probably refractory in future
bool Membrane::isRefractory (Time time) const
{
    if (isRefractory() && refracperiod_start != NOTDEFINED)
    {
        // Check whether membrane is probably refractory in future
        return (time < refracperiod_start + refracperiod);
    }
    else
    {
        // Membrane is not refractory
        return (false);
    }
}


// Method to set membrane state
void Membrane::setState (MemState state)
{
    // Set membrane state
    polstate = state;
}


// Virtual method to set last update time
void Membrane::setLastUpdateTime (Time time)
{
    // Redefine start of refractory period
    refracperiod_start += time - lastupdate;

    // Set last update time
    lastupdate = time;
}


// Method to compute membrane current
double Membrane::getMemCurrent (double mempot, Time time)
{
	// Variable declarations
	double Istim = 0.0;  // Stimulus current in pA/pF or microA/cm2

    // Determine stimulus current
    if ((isType(STIMNODEA) || isType(STIMNODEB) || isType(STIMNODEC) ||
         isType(SINUSNODE) || isType(REENTRYNODE)) 
         && (nextstim != NOTDEFINED)
         && (time >= nextstim) && (time < nextstim + MAXSTIMTIME))
    {
        /*--------------------------------------------------------------+
        | In literature:                                                |
		| Stimulus current of 2 nA (= 20 pA/pF) during 2 milliseconds   |
        | for Human Atrial AP model.                                    |
		|                                                               |
		| We use:                                                       |
        | Stimulus current of 100 pA/pF during at most 1 millisecond.   |
        | Stimulation stops when membrane potential reaches 0.0 mV.     |
        +--------------------------------------------------------------*/
        if (mempot < 0.0)
        {
            Istim = -100.0;
        }

        // DEBUG: STIMULATION FOR SIMPLE MEMBRANE
        if (memtype == MEM_SIMPLE && mempot < 0.0)
        {
            Istim = -1000.0;
        }
    }

    // Update next stimulation time
    if ((isType(STIMNODEA) || isType(STIMNODEB) || isType(STIMNODEC) ||
         isType(SINUSNODE)) &&
        (nextstim != NOTDEFINED) && (time >= nextstim + MAXSTIMTIME))
    {
        if (stiminterval != NOTDEFINED)
        {
            nextstim += stiminterval;
        }
        else
        {
            nextstim = NOTDEFINED;
        }
    }

    /*---- DEBUG LEAVE OUT ----------------------------------*
    // Reset type of re-entry node after first stimulation
    if (isType(REENTRYNODE) && (nextstim != NOTDEFINED)
        && (time >= nextstim + 1000))
    {
        resetType(REENTRYNODE);
    }
    *--------------------------------------------------------*/

    // If node is a refractory node, then node may become excitable
    if (isType(REFRACNODE) && !isRefractory(time) && 
        !isType(SEMIDEADNODE) && !isType(FULLDEADNODE))
    {
        // Change membrane state to excitable
        setExcitable();

        // Reset type of node
        resetType(REFRACNODE);
    }

    // If node is inactive, then membrane current is zero!
    if (polstate == INACTIVE)
    {
        // Define membrane current
        memcurrent = 0.0;
    }
    else // Node is active
    {
        // Check time since last update
        if (lastupdate == NOTDEFINED)
        {
            // Use small time step to update membrane state and ion currents
            memcurrent = updateIonCurrents (mempot,Istim,SMALLTIMESTEP);
        }
        else
        {
            // Check time step
            Time timestep = time - lastupdate;
            if (lutman != NULL && timestep < SIM_LUT_TIMESTEP)
            {
                // Print warning message
                cerr << "WARNING: Small timestep (" << timestep;
                cerr << " microsecs) to update membrane state ";
                cerr << " using look-up tables!\n";
            }
            else
            {                
                // Update membrane state for electroporation
                if (electroporation)
                {
                    // Update membrane conductivity due to electroporation
                    Gdefib += 0.001 * timestep *
                              ELECALPHA * exp(ELECBETA * (mempot - ELECVREST) *
                                           (mempot - ELECVREST)) *
                              (1 - exp(-ELECGAMMA * (mempot - ELECVREST) *
                                           (mempot - ELECVREST)));

                    // Add effect of electroporation to stimulus current
                    Istim = Gdefib * mempot;
                }

                // Update membrane state and ion currents
                memcurrent = updateIonCurrents (mempot,Istim,timestep);
            }
        }
    }

    // Update length of refractory period
    if (refracperiod_start == NOTDEFINED)
    {
        // Start of refractory period is not set
        if (memcurrent < 0.0 && mempot > THRESHOLDVAL)
        {
            // Set start of refractory period
            refracperiod_start = time;
        }
    }
    else 
    {
        // Start of refractory period is set
        if (time-refracperiod_start > MINREFRACPERIOD && mempot < THRESHOLDVAL)
        {
            // Set length of refractory period and
            // reset start of refractory period
            setRefracPeriod(time - refracperiod_start);
        }
    }

    // Update simulation accuracy
    updateAccuracy (mempot,time);

    // Keep track of last update time
    lastupdate = time;

    // Return membrane current
    return (memcurrent);
}


// Protected method to set simulation accuracy
void Membrane::setAccuracy (int new_accuracy)
{
    // Set simulation accuracy
    accuracy = new_accuracy;
}


// Virtual method to update simulation accuracy
void Membrane::updateAccuracy (double mempot, Time time)
{
    // Update simulation accuracy for stimulation and reentry nodes
    if ((isType(STIMNODEA) || isType(STIMNODEB) || isType(STIMNODEC) || 
         isType(SINUSNODE) || isType(REENTRYNODE)) 
         && (nextstim != NOTDEFINED)
         && (time >= nextstim - LARGETIMESTEP))
    {
        // Maximum simulation accuracy
        setAccuracy(MAXACCURACY);
    }
}


// Virtual method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time in microseconds
// Output: membrane current in pA/pF or microA/cm2 (microseconds)
double Membrane::updateIonCurrents (double Vmem, double Istim, Time timestep)
{
    // Inactive membrane behaviour
    return (Istim);
}


// Method to set intracellular calcium concentration (mM)
void Membrane::setCalciumConcentration (double value)
{
    // Set intracellular calcium concentration (mM)
    calcium = value;
}


// Virtual method to update axial current (pA/pF)
void Membrane::updateAxialCurrent (double Iax, double deltaT)
{
    // Update ion concentrations for axial current
	// Nothing
}


// Virtual method to set stretch for stretch-activated current
void Membrane::setStretch (double value)
{
    // Nothing
}


// Virtual method to set sarcomere length for stretch-activated current
void Membrane::setSarcomereLength (double value)
{
    // Nothing
}


// Virtual method to set remodeling factor
void Membrane::setRemodeling (double value)
{
    // DEBUG: Print warning message
    if (value != getRemodeling())
    {
        cerr << "WARNING: Method setRemodeling() not implemented for ";
        cerr << "membrane behaviour type " << memtype << "!\n";
    }
}


// Virtual method to increase remodeling factor
void Membrane::increaseRemodeling()
{
    // Nothing
}


// Virtual method to decrease remodeling factor
void Membrane::decreaseRemodeling()
{
    // Nothing
}


// Virtual method to set cell type
void Membrane::setCellType (double value)
{
    // DEBUG: Print warning message
    if (value != getCellType())
    {
        cerr << "WARNING: Method setCellType() not implemented for ";
        cerr << "membrane behaviour type " << memtype << "!\n";
    }
}


// Virtual method to increase cell type
void Membrane::increaseCellType()
{
    // Nothing
}


// Virtual method to decrease cell type
void Membrane::decreaseCellType()
{
    // Nothing
}


// Virtual method to set look-up table manager for action potential
void Membrane::setLookupTableManager (LookupTableManager *ltm)
{
    // Consistency check
    if (ltm == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set pointer to look-up table manager
    lutman = ltm;
}


// Virtual method to update look-up table
void Membrane::updateLookupTable (double mempotin, double mempot)
{
    // DEBUG: Print warning message
    cerr << "WARNING: Method updateLookupTable() implemented for ";
    cerr << "accurate membrane behaviour only!\n";
}


// Virtual method to copy state from other membrane
void Membrane::copyState (Membrane *membrane)
{
    // Copy membrane state from other membrane
    memcurrent         = membrane->memcurrent;
    lastupdate         = membrane->lastupdate;
    type               = membrane->type;
    polstate           = membrane->polstate;
    nextstim           = membrane->nextstim;
    stiminterval       = membrane->stiminterval;
    refracperiod       = membrane->refracperiod;
    refracperiod_start = membrane->refracperiod_start;
    accuracy           = membrane->accuracy;
    calcium            = membrane->calcium;
    Gdefib             = membrane->Gdefib;

    // Set pointer to look-up table manager when defined
    if (membrane->lutman != NULL)
    {
        // Set pointer to look-up table manager
        setLookupTableManager (membrane->lutman);
    }
}


// Virtual method to print state
void Membrane::print()
{
    // Print membrane state
    cout << "State of membrane behaviour:\n";
    cout << "Membrane current       : " << memcurrent << "\n";
    cout << "Last update            : " << lastupdate << "\n";
    cout << "Node/membrane type     : " << type << "\n";
    cout << "Polarization state     : " << polstate << "\n";
    cout << "Next stimulation       : " << nextstim << "\n";
    cout << "Stimulation interval   : " << stiminterval << "\n";
    cout << "Refractory period      : " << refracperiod << "\n";
    cout << "Start refractory period: " << refracperiod_start << "\n";
    cout << "Required accuracy      : " << accuracy << "\n";
    cout << "Calcium concentration  : " << calcium << "\n";
}


// Virtual method to write membrane information to file
void Membrane::writeInfo (ostream *file)
{
    // Write membrane information to file
    // Nothing interesting to write to file
    *file << "% Passive membrane behaviour\n";
    *file << "% No membrane state information\n";
}


// Virtual method to write membrane state to file
void Membrane::writeState (ostream *file)
{
    // Write membrane state to file
    // Nothing interesting to write to file
}


// Virtual method to write entire membrane state to log file
void Membrane::writeLogFile (ostream *file)
{
    // Write entire membrane state to log file
    *file << memcurrent << "\t" << lastupdate << "\t" << type << "\t";
    *file << polstate << "\t" << nextstim << "\t" << stiminterval << "\t";
    *file << refracperiod << "\t" << refracperiod_start << "\t";
    *file << accuracy << "\t" << calcium << "\t" << Gdefib << "\t";
}


// Virtual method to read entire membrane state from log file
void Membrane::readLogFile (Scanner *scanner)
{
    // Consistency check type
    NodeType check_type;

    // Read membrane state from file
    memcurrent = scanner->expectDouble();
    lastupdate = (Time) scanner->expectInt();

    // Read node type from file and check for consistency
    check_type = (NodeType) scanner->expectInt();
    if (check_type != type)
    {
        // Node type not consistent with configuration
        // Print warning message
        cerr << "WARNING: Node type not consistent with configuration!\n";
        type = check_type;
    }

    // Continue reading membrane state from file
    polstate           = (MemState) scanner->expectInt();
    nextstim           = (Time) scanner->expectInt();
    stiminterval       = (Time) scanner->expectInt();
    refracperiod       = (Time) scanner->expectInt();
    refracperiod_start = (Time) scanner->expectInt();
    accuracy           = scanner->expectInt();
    calcium            = scanner->expectDouble();
    Gdefib             = scanner->expectDouble();
}


// Static method to set electroporation flag
void Membrane::setElectroporation()
{
    // Set electroporation flag
    electroporation = true;
}


// Static method to reset electroporation flag
void Membrane::resetElectroporation()
{
    // Set electroporation flag
    electroporation = false;
}


/// Static method to set time steps for look-up tables for gating variables
void Membrane::setLutTimesteps (Time small, Time medium, Time large)
{
    // Consistency check
    if (large % medium != 0 || medium % small != 0)
    {
        cerr << "ERROR: Wrong simulation time steps for look-up tables\n";
        throw Error (ERR_PARAMETER);
    }

    // Set time steps for look-up tables for gating variables
    small_mem_timestep  = small;
    medium_mem_timestep = medium;
    large_mem_timestep  = large;
}


