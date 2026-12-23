#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranesinus.h"

/*---------------------------------------------------------------+
| Class: MembraneSinus                                           |
| Class for simulation of sinoatrial node membrane behaviour     |
| using the YNI model. See pp 148 - 149 of                       |
| Mathematical Physiology by Keener and Sneyd.                   |
|                                                                |
| Yanagihara, K., A. Noma, and H. Irisawa (1980)                 |
| Reconstruction of sino-atrial node pacemaker potential based   |
| on voltage clamp experiments, Jap. J. Physiology. 30:841-857.  |
|                                                                |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, June 1, 2001                                    |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
+---------------------------------------------------------------*/

// Constructor
MembraneSinus::MembraneSinus() 
{
    // Default initialization
    initialize();

    // Set membrane type to sino-atrial node membrane behaviour
    setMembraneType(MEM_SINUS);

    // Initialize sino-atrial state variables
    m = 0.0;   // What is initial value for m ???  DEBUG
    h = 1.0;   // What is initial value for h ???  DEBUG
    p = 0.0;   // What is initial value for p ???  DEBUG
    d = 0.0;   // What is initial value for d ???  DEBUG
    f = 1.0;   // What is initial value for f ???  DEBUG
    q = 0.0;   // What is initial value for q ???  DEBUG

    // Initialize sino-atrial ion currents
    Ina   = 0.0;  // Fast inward sodium current
    Ik    = 0.0;  // Potassium current
    Is    = 0.0;  // Slow inward current
    Ih    = 0.0;  // Delayed inward current activated by hyperpolarization
    Ileak = 0.0;  // Time-independent leak current
    Isa   = 0.0;  // Sino-atrial node membrane current
}


// Destructor
MembraneSinus::~MembraneSinus() 
{
    // Nothing
}


// Override method to update simulation accuracy
void MembraneSinus::updateAccuracy (double mempot, Time time)
{
    // Sino-atrial node membrane model requires at least high accuracy
    setAccuracy(HIGHACCURACY);

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembraneSinus::updateIonCurrents 
               (double Vmem, double Istim, Time timestep)
{
    // Declaration help variables
    double am, bm, deltaM;
    double ah, bh, deltaH;
    double ap, bp, deltaP;
    double ad, bd, deltaD;
    double af, bf, deltaF;
    double aq, bq, deltaQ;
    double deltaT;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

    // Update sino-atrial state variable m
    am      = (Vmem + 37) / (1 - exp((Vmem + 37)/-10));
    bm      = 40 * exp((Vmem + 62)/-17.8);
    deltaM  = (am - m*(am+bm)) * deltaT;
    m      += deltaM;
   
    // Update sino-atrial state variable h
    ah      = 1.209e-3 * exp((Vmem + 20)/-6.534);
    bh      = 1 / (1 + exp((Vmem + 30)/-10));
    deltaH  = (ah - h*(ah+bh)) * deltaT;
    h      += deltaH;

    // Compute fast inward sodium current Ina
    Ina     = 0.5 * m*m*m * h * (Vmem - 30);

    // Update sino-atrial state variable p
    ap      = 9e-3 * (1/(1 + exp(-(Vmem + 3.8)/9.71))) + 6e-4;
    bp      = -2.25e-4 * (Vmem + 40) / (1 - exp((Vmem + 40)/13.3));
    deltaP  = (ap - p*(ap+bp)) * deltaT;
    p      += deltaP;

    // Compute transient outward potassium current Ik
    Ik      = 0.7 * p * ( (exp(0.0277 * (Vmem + 90)) - 1) /
                           exp(0.0277 * (Vmem + 40)) );

    // Compute time-independent leak current Ileak
    Ileak   = 0.8 * (1 - exp(-(Vmem + 60)/20));

    // Update sino-atrial state variable d
    ad      = 1.045e-2 * ((Vmem + 35)/(1 - exp(-(Vmem + 35)/2.5))) +
              3.125e-2 * (Vmem/(1 - exp(-Vmem/4.8)));
    bd      = -4.21e-3 * (Vmem - 5) / (1 - exp((Vmem - 5)/2.5));
    deltaD  = (ad - d*(ad+bd)) * deltaT;
    d      += deltaD;

    // Update sino-atrial state variable f
    af      = -3.55e-4 * (Vmem + 20) / (1 - exp((Vmem + 20)/5.633));
    bf      = 9.44e-4 * ( (Vmem + 60) / (1 + exp(-(Vmem + 29.5)/4.16)) );
    deltaF  = (af - f*(af+bf)) * deltaT;
    f      += deltaF;

    // Compute slow inward current Is
    Is      = 12.5 * (0.95 * d + 0.05) * (0.95 * f + 0.05) *
              (exp((Vmem - 10)/15) - 1);

    // Update sino-atrial state variable q
    aq      = 3.4e-4 * ((Vmem + 100) / (exp((Vmem + 100)/4.4) - 1)) + 4.95e-5;
    bq      = 5e-4 * ((Vmem + 40) / (1 - exp(-(Vmem+40)/6))) + 8.45e-5;
    deltaQ  = (aq - q*(aq+bq)) * deltaT;
    q      += deltaQ;

    // Compute delayed inward current activated by hyperpolarization
    Ih      = 0.4 * q * (Vmem + 45);
   
    // Compute sino-atrial node membrane current Isa
    Isa     = Ina + Ik + Ileak + Is + Ih;

    // Return sino-atrial node membrane current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (Isa + Istim);
}


// Override method to copy state from other membrane
void MembraneSinus::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneSinus*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other sinus membrane
void MembraneSinus::copyState (MembraneSinus *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy sino-atrial ion currents from other membrane
    Ina   = membrane->Ina;  // Fast inward sodium current
    Ik    = membrane->Ik;   // Potassium current
    Is    = membrane->Is;   // Slow inward current
    Ih    = membrane->Ih;   // Delayed inward current act. by hyperpolarization
    Ileak = membrane->Ileak;// Time-independent leak current
    Isa   = membrane->Isa;  // Sino-atrial node membrane current

    // Copy sino-atrial state variables m, h, p, d, f, q;
    m = membrane->m;
    h = membrane->h;
    p = membrane->p;
    d = membrane->d;
    f = membrane->f;
    q = membrane->q;
}


// Override method to print membrane state
void MembraneSinus::print()
{
    // Print membrane state
    Membrane::print();

    // Print sino-atrial ion currents
    cout << "Ina   : " << Ina   << "\n";
    cout << "Ik    : " << Ik    << "\n";
    cout << "Is    : " << Is    << "\n";
    cout << "Ih    : " << Ih    << "\n";
    cout << "Ileak : " << Ileak << "\n";
    cout << "Isa   : " << Isa   << "\n";
} 


// Override method to write membrane information to file
void MembraneSinus::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Sino-atrial node membrane behaviour (YNI model)\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Fast inward sodium current (Ina)\n";
    *file << "%     2. Potassium current (Ik)\n";
    *file << "%     3. Slow inward current (Is)\n";
    *file << "%     4. Delayed inward current activated by ";
    *file << "hyperpolarization (Ih)\n";
    *file << "%     5. Time-independent leak current (Ileak)\n";
    *file << "%     6. Sino-atrial node membrane current (Isa)\n";
}


// Override method to write membrane state to file
void MembraneSinus::writeState (ostream *file)
{
    // Write Sino-atrial node ion currents to file
    *file << Ina << "\t" << Ik << "\t" << Is << "\t";
    *file << Ih  << "\t" << Ileak << "\t" << Isa << "\t";
}


// Override method to write entire membrane state to log file
void MembraneSinus::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);
 
    // Write Sino-atrial node ion currents to file
    *file << Ina << "\t" << Ik << "\t" << Is << "\t";
    *file << Ih  << "\t" << Ileak << "\t" << Isa << "\t";

    // Write Sino-atrial state variables to file
    *file << m << "\t" << h << "\t" << p << "\t";
    *file << d << "\t" << f << "\t" << q << "\t";
}


// Override method to read entire membrane state from log file
void MembraneSinus::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);
 
    // Read Sino-atrial node ion currents from file
    Ina   = scanner->expectDouble();
    Ik    = scanner->expectDouble();
    Is    = scanner->expectDouble();
    Ih    = scanner->expectDouble();
    Ileak = scanner->expectDouble();
    Isa   = scanner->expectDouble();

    // Read Sino-atrial state variables from file
    m = scanner->expectDouble();
    h = scanner->expectDouble();
    p = scanner->expectDouble();
    d = scanner->expectDouble();
    f = scanner->expectDouble();
    q = scanner->expectDouble();
}

