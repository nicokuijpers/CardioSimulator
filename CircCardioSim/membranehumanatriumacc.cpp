#include <iostream>
#include <string>
#include <vector>
#include <ctime>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "membranehumanatrium.h"
#include "membranehumanatriumacc.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumAcc                                  |
| Membrane behaviour for the human atrial action potential       |
| to update look-up tables.                                      |
| Depends on MembraneHumanAtrium class for creation of tables.   |
| Inherits from Membrane class.                                  |
|                                                                |
| Membrane capacitance    : 100 pF                               |
| Length of atrium cell   : 100 micrometer                       |
| Diameter of atrium cell :  16 micrometer                       |
|                                                                |
| Literature:                                                    |
| Ionic mechanisms underlying human atrial action potential      |
| properties: insights from a mathematical model                 |
| Marc Courtemanche, Rafael J. Ramirez, and Stanley Nattel       |
| Am. J. Physiol. 275 (Heart Circ. Physiol. 44): H301-H321, 1998 |
|                                                                |
| Nico Kuijpers, December 12, 2002                               |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
MembraneHumanAtriumAcc::MembraneHumanAtriumAcc() 
{
    // Default initialization
    initialize();

    // Set membrane type to Human Atrial AP Model updating LUT
    setMembraneType(MEM_HUMAN_ATRIUM_ACC);

    // Initialize membrane currents of actual and isolated membrane
    actual_memcur = 0.0;
    isolated_memcur = 0.0;

    // Initialize action potential times for actual and isolated membrane
    // Last action potential was one second before
    actual_aptime   = INITAPTIME;
    isolated_aptime = INITAPTIME;

    // Initialize action potential numbers for actual and isolated membrane
    actual_apnumber   = 0;
    isolated_apnumber = 0;

    // Initialize number of stimulations for actual and isolated membrane
    actual_nrstim   = 0;
    isolated_nrstim = 0;

    // Initialize stimulation intervals for actual and isolated membrane
    actual_intervaltime   = actual_aptime;
    isolated_intervaltime = isolated_aptime;

    // Initialize pointers to look-up tables for actual and isolated membrane
    actual_aplut   = NULL;
    isolated_aplut = NULL;

    // Initialize membrane potentials for isolated membrane behaviour
    mempot_old = INITMEMPOT;
    mempot_new = INITMEMPOT;

    // Create actual membrane behaviour
    actual_membrane = new MembraneHumanAtrium();

    // Create isolated membrane behaviour
    isolated_membrane = new MembraneHumanAtrium();

    // Initialize intracellular calcium concentration
    setCalciumConcentration(actual_membrane->getCalciumConcentration());
}


// Destructor
MembraneHumanAtriumAcc::~MembraneHumanAtriumAcc() 
{
    // Destroy actual membrane behaviour
    delete actual_membrane;

    // Destroy isolated membrane behaviour
    delete isolated_membrane;
}


// Override method to set last update time
void MembraneHumanAtriumAcc::setLastUpdateTime (Time time)
{
    // Set last update time for membrane behaviour
    Membrane::setLastUpdateTime(time);

    // Set last update time for actual membrane behaviour
    if (actual_membrane != NULL)
    {
        // Set last update time
        actual_membrane->setLastUpdateTime(time);
    }

    // Set last update time for isolated membrane behaviour
    if (isolated_membrane != NULL)
    {
        // Set last update time
        isolated_membrane->setLastUpdateTime(time);
    }
}


// Override method to set look-up table manager for action potential
void MembraneHumanAtriumAcc::setLookupTableManager (LookupTableManager *ltm)
{
    // Set look-up table manager
    Membrane::setLookupTableManager(ltm);

    // Set look-up table manager for actual membrane behaviour
    if (actual_membrane != NULL)
    {
        // Set look-up table manager
        actual_membrane->setLookupTableManager(ltm);
    }

    // Set look-up table manager for isolated membrane behaviour
    if (isolated_membrane != NULL)
    {
        // Set look-up table manager
        isolated_membrane->setLookupTableManager(ltm);
    }
}


// Override method to update look-up table
void MembraneHumanAtriumAcc::updateLookupTable (double mempotin, double mempot)
{
    /*------------------------------------------------------+
    | Accurate membrane behaviour keeps look-up table for   |
    | membrane potential up-to-date for other membrane      |
    | behaviours.                                           |
    |                                                       |
    | The actual membrane behaviour only updates the        |
    | look-up table till the action potential time equals   |
    | MEDIUMACCURACYAPTIME (27.7 ms). From that point the   |
    | look-up table is updated by the isolated membrane     |
    | behaviour. This way look-up tables are not influenced |
    | by larger timesteps of the environment, nor reentry of|
    | the action potential.                                 |
    |                                                       |
    | Note that both method updateIonCurrents() and         |
    | updateLookupTable() must be invoked each small time   |
    | step.                                                 |
    |                                                       |
    | Nico Kuijpers, 16 December 2002,                      |
    | Technische Universiteit Eindhoven                     |
    +------------------------------------------------------*/

    // Update membrane state
    if (isRefractory())
    {
        // Determine whether end of refractory period is reached
        // using membrane potential of isolated membrane
        if (actual_aptime > MINREFRACPERIOD && mempot_new < THRESHOLDVAL)
        {
            // DEBUG
            cerr << "End of refractory period for accurate membrane.\n";
            cerr << "   Nrstim     = " << actual_nrstim << "\n";
            cerr << "   AP number  = " << actual_apnumber << "\n";
            cerr << "   AP time    = " << actual_aptime << "\n";
            cerr << "   mempot     = " << mempot << "\n";
            cerr << "   mempot_new = " << mempot_new << "\n";

            // Change membrane state to excitable
            setExcitable();

            // Update length of refractory period
            setRefracPeriod(actual_aptime);
        }
    }

    // Determine whether a new action potential starts
    if (isExcitable() && mempot > THRESHOLDVAL && getMemCurrent() < 0.0)
    {
        // Change membrane state to refractory
        setRefractory();

        // Update stimulation interval for actual membrane behaviour
        actual_intervaltime = actual_aptime;

        // New action potential for actual membrane behaviour
        actual_aptime = 0;

        // Consistency check
        if (lutman != NULL)
        {
            // Set pointer to look-up table to write for actual membrane
            actual_aplut = 
            lutman->getLookupTableWrite (actual_nrstim,actual_intervaltime);

            // DEBUG
            cout << "Write LUT: nr_stim = " << actual_nrstim;
            cout << " interval_time = " << actual_intervaltime << "\n";
            cout << " LUT nr_stim   = " << actual_aplut->getNrStimulations();
            cout << "\n";
            cout << " LUT stimint   = " << actual_aplut->getStimulationInterval();
            cout << "\n";
            cout << " Vmem = " << mempot;
            cout << " Actual memcur = " << actual_memcur << "\n";
        }
        else
        {
            // Print error message
            cerr << "ERROR: No look-up table manager for accurate node\n";
            throw Error (ERR_NOTINITIALIZED);
        }

        // Consistency check
        if (actual_aplut != NULL)
        {
            // Generate new action potential number for actual membrane
            actual_apnumber = actual_aplut->newApNumber();
        }
        else
        {
            // Print error message
            cerr << "ERROR: No look-up table to write\n";
            throw Error (ERR_NOTINITIALIZED);
        }

        // Increase number of stimulations for actual membrane
        actual_nrstim++;
    }

    // Update look-up table for actual membrane
    if (actual_aptime < MEDIUMACCURACYAPTIME && mempot >= THRESHOLDVAL)
    {
        // Write actual membrane potential in look-up table
        actual_aplut->
            setMemPot(actual_aptime,mempotin,mempot,actual_apnumber);
    }

    // Update look-up table for isolated membrane
    if (isolated_aptime >= MEDIUMACCURACYAPTIME &&
        isolated_aptime < AP_LUT_MAXTIME &&
        mempot_new >= THRESHOLDVAL)
    {
        // Write isolated membrane potential in look-up table
        isolated_aplut->
            setMemPot(isolated_aptime,mempot_old,mempot_new,isolated_apnumber);
    }

    // Update action potential times
    // REMARK: small time step must be equal to AP_LUT_TIMESTEP
    actual_aptime   += AP_LUT_TIMESTEP;
    isolated_aptime += AP_LUT_TIMESTEP;
}


// Override method to update simulation accuracy
void MembraneHumanAtriumAcc::updateAccuracy (double mempot, Time time)
{
    // At least accurate accuracy is required
    if (actual_aptime < HIGHACCURACYAPTIME)
    {
        // Maximum accuracy during depolarization
        setAccuracy(MAXACCURACY);
    }
    else
    {
        // Accurate accuracy during repolarization and rest
        setAccuracy(ACCURATEACCURACY);
    }

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembraneHumanAtriumAcc::updateIonCurrents 
                               (double Vmem, double Istim, Time timestep)
{
    /*----------------------------------------------------------------+
    | Update membrane state and ion currents of both the actual and   |
    | the isolated membrane behaviour. If the action potential time   |
    | of the actual membrane behaviour equals MEDIUMACCURACYAPTIME    |
    | (27.7 ms) the membrane state of the isolated membrane will be   |
    | exchanged for the membrane state of the actual membrane. From   |
    | that point on, the isolated membrane behaviour is responsible   |
    | for updating the look-up tables. Note that the membrane current |
    | for accurate nodes will be determined by both the accurate and  |
    | the isolated membrane behaviour.                                |
    |                                                                 |
    | Nico Kuijpers, 23 December 2002,                                |
    | Technische Universiteit Eindhoven                               |
    +----------------------------------------------------------------*/

    // Recover current simulation time
    Time simtime = getLastUpdateTime() + timestep;

    // Determine time step in milliseconds
    double deltaT = 0.001 * timestep;

    // Update membrane state and ion currents for actual membrane behaviour
    actual_memcur = actual_membrane->getMemCurrent(Vmem,simtime);

    // Set intracellular calcium concentration
    setCalciumConcentration(actual_membrane->getCalciumConcentration());

    // Update membrane state and ion currents for isolated membrane behaviour
    mempot_old      = mempot_new;
    isolated_memcur = isolated_membrane->getMemCurrent(mempot_old,simtime);
    mempot_new      = mempot_old - deltaT * isolated_memcur;

    // Determine whether isolated membrane state should be updated
    if (actual_aptime == MEDIUMACCURACYAPTIME)
    {
        // DEBUG
        cout << "Isolated membrane stops updating look-up table\n";
        cout << "Vmem = " << mempot_new;
        cout << "   AP time = " << isolated_aptime << "\n";
 
        // Copy state of isolated membrane from actual membrane
        isolated_membrane->copyState(actual_membrane);

        // Copy AP time, AP number, nr.stim, stim.interval and pointer to LUT
        isolated_aptime       = actual_aptime;
        isolated_apnumber     = actual_apnumber;
        isolated_nrstim       = actual_nrstim;
        isolated_intervaltime = actual_intervaltime;
        isolated_aplut        = actual_aplut;

        // Update membrane current and potentials for isolated membrane
        mempot_old      = Vmem;
        isolated_memcur = actual_memcur;
        mempot_new      = mempot_old - deltaT * isolated_memcur;
    }

    // Determine membrane current for accurate node
    if (isExcitable() || actual_aptime < MEDIUMACCURACYAPTIME)
    {
        // Return actual membrane current (in pA/pF or microA/cm2)
		// Add stimulus current
        return (actual_memcur + Istim);
    }
    else
    {
        // Membrane is refractory and AP time >= MEDIUMACCURACYAPTIME
        // Membrane current is determined by both membrane behaviours
        // and influence of environment is taken into account
		// Add stimulus current
        return (REFRACTORYFACTOR  * ((Vmem - mempot_new) / deltaT) +
                (1.0 - REFRACTORYFACTOR) * actual_memcur) + Istim;
    }
}  


// Override method to copy state from other membrane
void MembraneHumanAtriumAcc::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneHumanAtriumAcc*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);

        // Copy actual membrane state from other membrane
        if (actual_membrane != NULL)
        {
            // Copy membrane state
            actual_membrane->copyState(membrane);

            // Reset type to default type
            actual_membrane->resetType(NODE);
        }

        // Copy isolated membrane state from other membrane
        if (isolated_membrane != NULL)
        {
            // Copy membrane state
            isolated_membrane->copyState(membrane);

            // Reset type to default type
            isolated_membrane->resetType(NODE);
        }
    }
}


// Method to copy state from other accurate membrane
void MembraneHumanAtriumAcc::copyState (MembraneHumanAtriumAcc *membrane)
{
    // Copy generic state from other accurate membrane
    Membrane::copyState (membrane);

    // Copy membrane currents of actual and isolated membrane behaviour
    actual_memcur   = membrane->actual_memcur;
    isolated_memcur = membrane->isolated_memcur;

    // Copy AP times, AP numbers, nr. stimulations, stimulation intervals
    actual_aptime         = membrane->actual_aptime;
    isolated_aptime       = membrane->isolated_aptime;
    actual_apnumber       = membrane->actual_apnumber;
    isolated_apnumber     = membrane->isolated_apnumber;
    actual_nrstim         = membrane->actual_nrstim;
    isolated_nrstim       = membrane->isolated_nrstim;
    actual_intervaltime   = membrane->actual_intervaltime;
    isolated_intervaltime = membrane->isolated_intervaltime;

    // Copy pointers to look-up tables
    actual_aplut   = membrane->actual_aplut;
    isolated_aplut = membrane->isolated_aplut;

    // Copy membrane potentials for isolated membrane behaviour
    mempot_old = membrane->mempot_old;
    mempot_new = membrane->mempot_new;

    // Copy membrane state for actual membrane behaviour
    if (actual_membrane != NULL && membrane->actual_membrane != NULL)
    {
        // Copy actual membrane state
        actual_membrane->copyState(membrane->actual_membrane);
    }

    // Copy membrane state for isolated membrane behaviour
    if (isolated_membrane != NULL && membrane->isolated_membrane != NULL)
    {
        // Copy isolated membrane state
        isolated_membrane->copyState(membrane->isolated_membrane);
    }
}


// Override method to print membrane state
void MembraneHumanAtriumAcc::print()
{
    // Print membrane state
    Membrane::print();

    // Print actual membrane state
    cout << "State of actual membrane behaviour:\n";
    if (actual_membrane != NULL)
    {
        actual_membrane->print();
    }

    // Print isolated membrane state
    cout << "State of isolated membrane behaviour:\n";
    if (isolated_membrane != NULL)
    {
        isolated_membrane->print();
    }
}


// Override method to write membrane information to file
void MembraneHumanAtriumAcc::writeInfo (ostream *file)
{
    // Write actual membrane information to file
    *file << "% Actual membrane behaviour:\n";
    if (actual_membrane != NULL)
    {
        actual_membrane->writeInfo(file);
    }

    // Write isolated membrane information to file
    *file << "% Isolated membrane behaviour:\n";
    if (isolated_membrane != NULL)
    {
        isolated_membrane->writeInfo(file);
    }
}


// Override method to write membrane state to file
void MembraneHumanAtriumAcc::writeState (ostream *file)
{
    // Write actual membrane state to file
    if (actual_membrane != NULL)
    {
        actual_membrane->writeState(file);
    }

    // Write isolated membrane state to file
    if (isolated_membrane != NULL)
    {
        isolated_membrane->writeState(file);
    }
}


// Override method to write entire membrane state to log file
void MembraneHumanAtriumAcc::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);

    // Write membrane currents of actual and isolated membrane to file
    *file << actual_memcur << "\t" << isolated_memcur << "\t";

    // Write AP times, AP numbers, nr. stimulations and stimulation intervals
    *file << actual_aptime << "\t" << isolated_aptime << "\t";
    *file << actual_apnumber << "\t" << isolated_apnumber << "\t";
    *file << actual_nrstim << "\t" << isolated_nrstim << "\t";
    *file << actual_intervaltime << "\t" << isolated_intervaltime << "\t";

    // Write membrane potentials for isolated membrane behaviour to file
    *file << mempot_old << "\t" << mempot_new << "\t";

    // Write actual membrane state to file
    if (actual_membrane != NULL)
    {
        actual_membrane->writeLogFile(file);
    }

    // Write isolated membrane state to file
    if (isolated_membrane != NULL)
    {
        isolated_membrane->writeLogFile(file);
    }
}
 
 
// Override method to read entire membrane state from log file
void MembraneHumanAtriumAcc::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read membrane currents of actual and isolated membrane from file
    actual_memcur   = scanner->expectDouble();
    isolated_memcur = scanner->expectDouble();

    // Read AP times, AP numbers, nr. stimulations and stimulation intervals
    actual_aptime         = (Time) scanner->expectInt();
    isolated_aptime       = (Time) scanner->expectInt();
    actual_apnumber       = scanner->expectInt();
    isolated_apnumber     = scanner->expectInt();
    actual_nrstim         = scanner->expectInt();
    isolated_nrstim       = scanner->expectInt();
    actual_intervaltime   = (Time) scanner->expectInt();
    isolated_intervaltime = (Time) scanner->expectInt();

    // Set pointers to look-up tables to write
    if (lutman != NULL)
    {
        actual_aplut = 
            lutman->getLookupTableWrite(actual_nrstim,actual_intervaltime);
        isolated_aplut = 
            lutman->getLookupTableWrite(isolated_nrstim,isolated_intervaltime);
    }
 
    // Read membrane potentials for isolated membrane behaviour from file
    mempot_old = scanner->expectDouble();
    mempot_new = scanner->expectDouble();

    // Read actual membrane state from file
    if (actual_membrane != NULL)
    {
        actual_membrane->readLogFile(scanner);
    }

    // Read isolated membrane state from file
    if (isolated_membrane != NULL)
    {
        isolated_membrane->readLogFile(scanner);
    }
}

