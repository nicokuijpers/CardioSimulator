#include <iostream>
#include <fstream>
#include <cstdio>
#include <string>
#include <ctime>
#include "tissuetype.h"
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "mechanicsrice.h"

/*---------------------------------------------------------------+
| Class: TissueType                                              |
| Class to store configuration parameters for different types of |
| tissue.                                                        |
|                                                                |
| Nico Kuijpers, October 12, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Bug fix: destroy scanner in method read()                      |
| Nico Kuijpers, December 14, 2001                               |
|                                                                |
| Bug fix: remove declaration of string name in method read()    |
| Nico Kuijpers, July 30, 2002                                   |
|                                                                |
| Distinction between principal and non-principal external       |
| resistance.                                                    |
| Nico Kuijpers, August 13, 2002                                 |
|                                                                |
| Resistivity replaced by conductivity.                          |
| Nico Kuijpers, April 17, 2002                                  |
|                                                                |
| Parameters for mechanical behaviour added.                     |
| Nico Kuijpers, January 17, 2010                                |
|                                                                |
| Parameters for Rice Model 4 and 5 added.                       |
| Nico Kuijpers, June 19, 2010                                   |
|                                                                |
| Parameters for passive mechanical behaviour describe titin and |
| collagen seperately.                                           |
| Nico Kuijpers, October 22, 2010                                |
+---------------------------------------------------------------*/

// Constructor
TissueType::TissueType()
{
    // Default initialization
    initialize();
}


// Constructor
TissueType::TissueType (string filename)
{
    // Default initialization
    initialize();

    // Read tissue type parameters from file
    CALL (read(filename),ERR_READERR);
}


// Private method for default initialization
// This method should be called by constructors only
void TissueType::initialize()
{
    // Initialize membrane capacitance (unit microF/cm2)
    membrane_capacitance = MEMBRANECAPACITANCE;

    // Initialize surface to volume ratio (unit 1/cm)
    membrane_ratio = MEMBRANERATIO;

    // Initialize conductivities (unit mS/cm)
    long_int_conduct     = LONGINTCONDUCT; 
    trans_int_conduct    = TRANSINTCONDUCT;
    transmur_int_conduct = TRANSMURINTCONDUCT;
    long_ext_conduct     = LONGEXTCONDUCT;
    trans_ext_conduct    = TRANSEXTCONDUCT;
    transmur_ext_conduct = TRANSMUREXTCONDUCT;

    // Initialize ratio gap junctional resistance / internal resistance
    gapjunc_ratio        = GAPJUNCRATIO;

    // Initialize refractory period
    refracperiod = REFRACPERIOD;

    // Initialize rest values potentials
    mempot_rest = INITMEMPOT;
    intpot_rest = INITINTPOT;
    extpot_rest = INITEXTPOT;

    // Initialize node dimensions
    min_nodelength   = NODELENGTH_MIN;
    max_nodelength   = NODELENGTH_MAX;
    aver_nodelength  = NODELENGTH_AVER;
    var_nodelength   = NODELENGTH_VAR;
    min_nodewidth    = NODEWIDTH_MIN;
    max_nodewidth    = NODEWIDTH_MAX;
    aver_nodewidth   = NODEWIDTH_AVER;
    var_nodewidth    = NODEWIDTH_VAR;
    min_nodeheight   = NODEHEIGHT_MIN;
    max_nodeheight   = NODEHEIGHT_MAX;
    aver_nodeheight  = NODEHEIGHT_AVER;
    var_nodeheight   = NODEHEIGHT_VAR;
    min_noderadius   = NODERADIUS_MIN;
    max_noderadius   = NODERADIUS_MAX;
    aver_noderadius  = NODERADIUS_AVER;
    var_noderadius   = NODERADIUS_VAR;

	// Initialize parameters to describe mechanical behaviour
	scale_contractile   = MECHSCALECONTRACTILE; // Contractile elt
	scale_series        = MECHSCALESERIES;      // Series elastic elt
	scale_parallel      = MECHSCALEPARALLEL;    // Parallel elastic elt
	material_series     = MECHMATERIALSERIES;   // Material constant SE
	material_titin      = MECHMATERIALTITIN;    // Material constant PE titin
	material_collagen   = MECHMATERIALCOLLAGEN; // Material constant PE collagen
	ref_length_collagen = REFLENGTHCOLLAGEN;    // Reference length PE collagen
	v_max               = MECHVMAX;             // Maximum sarcomere shortening
	c_v                 = MECHCV;               // Hyperbolic shape Hill rel

	// Initialize parameters for Rice Model 4 and 5
	rice_model  = RICEMODEL;     // Rice Model (4 or 5)
    HTRPN_tot   = RICEHTRPNTOT;  // Total troponin high-affinity site conc.
	LTRPN_tot   = RICELTRPNTOT;  // Total troponin low-affinity site conc.
    k_htrpn_on  = RICEKHTRPNON;  // Ca2+ on-rate for troponin high-affinity
    k_htrpn_off = RICEKHTRPNOFF; // Ca2+ off-rate for troponin high-affinity
    k_ltrpn_on  = RICEKLTRPNON;  // Ca2+ on-rate for troponin low-affinity
    k_ltrpn_off = RICEKLTRPNOFF; // Ca2+ off-rate for troponin low-affinity 
    k_trop_pn   = RICEKTROPPN;   // Tropomyosin rate from permissive to non-perm.
    f_XB        = RICEFXB;       // Basic transition rate from weak to strong XB
	g_XB_star   = RICEGXBSTAR;   // Minimum transition rate from strong to weak XB

    // Initialize identification
    id   = 1;
    name = "default";
}


// Destructor
TissueType::~TissueType() 
{
    // Nothing
}


// Method to set parameters of Rice Model
void TissueType::setRiceModelParameters()
{
	// Set parameters of Rice Model
	MechanicsRice::setRiceModelPars(
		rice_model, HTRPN_tot, LTRPN_tot, 
		k_htrpn_on, k_htrpn_off, 
		k_ltrpn_on, k_ltrpn_off, 
		k_trop_pn, f_XB, g_XB_star);
}


// Method to print contents on screen
void TissueType::print() 
{
    // Print name and identification
    cout << "  Tissue type \"" << name;
    cout << "\" (identification " << id << "):\n";

    // Print membrane capacitance
    cout << "    membrane capacitance               = ";
    cout << membrane_capacitance << " microF/cm2\n";

    // Print membrane surface to volume ratio
    cout << "    membrane surface to volume ratio   = ";
    cout << membrane_ratio << "/cm\n";

    // Print conductivities
    cout << "    longitudinal internal conductivity = ";
    cout << long_int_conduct << " mS/cm\n";
    cout << "    transverse internal conductivity   = ";
    cout << trans_int_conduct << " mS/cm\n";
    cout << "    transmural internal conductivity   = ";
    cout << transmur_int_conduct << " mS/cm\n";
    cout << "    longitudinal external conductivity = ";
    cout << long_ext_conduct << " mS/cm\n";
    cout << "    transverse external conductivity   = ";
    cout << trans_ext_conduct << " mS/cm\n";
    cout << "    transmural external conductivity   = ";
    cout << transmur_ext_conduct << " mS/cm\n";
	cout << "\n";

	// Print ratio gap junctional resistance / internal resistance
    cout << "    gapjunc_ratio                      = ";
    cout << gapjunc_ratio << "\n";

	// Print parameters to describe mechanical behaviour
	cout << "Parameters to describe mechanical behavior:\n";
	cout << "scale_contractile   : " << scale_contractile << " kPa\n";
	cout << "scale_series        : " << scale_series << " kPa\n";
	cout << "scale_parallel      : " << scale_parallel << " kPa\n";
	cout << "material_series     : " << material_series << " mu-1\n";
	cout << "material_titin      : " << material_titin << " mu-1\n";
	cout << "material_collagen   : " << material_collagen << " mu-1\n";
	cout << "ref_length_collagen : " << ref_length_collagen << " mu-1\n";
	cout << "v_max               : " << v_max << " mu/ms\n";
	cout << "c_v                 : " << c_v << "\n";
	cout << "\n";

	// Print parameters for Rice Model 4 and 5
	cout << "Parameters for Rice Model (4 or 5):\n";
	cout << "rice_model          : " << rice_model  << "\n";
	cout << "HTRPN_tot           : " << HTRPN_tot   << "microM\n";
	cout << "LTRPN_tot           : " << LTRPN_tot   << "microM\n";
	cout << "k_htrpn_on          : " << k_htrpn_on  << "muM-1 ms-1\n";
	cout << "k_htrpn_off         : " << k_htrpn_off << "ms-1\n";
	cout << "k_ltrpn_on          : " << k_ltrpn_on  << "microM-1 ms-1\n";
	cout << "k_ltrpn_off         : " << k_ltrpn_off << "ms-1\n";
	cout << "k_trop_pn           : " << k_trop_pn   << "ms-1\n";
	cout << "f_XB                : " << f_XB        << "ms-1\n";
	cout << "g_XB_star           : " << g_XB_star   << "ms-1\n";
}


// Method to write tissue type parameters to file
void TissueType::write(string filename) 
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

    // Write message to screen 
    cout << "Write tissue type nr " << id << " with name " << name;
    cout << " to file " << filename << "\n";

    // Open tissue type file to write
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
    file << "% Tissue type parameters file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write tissue type name to file
    file << "Tissue type = " << name << "\n";
    file << "\n";

    // Write membrane capacitance to file
    file << "% Membrane capacitance (unit microF/cm2)\n";
    file << "   membrane capacitance = " << membrane_capacitance << "\n";
    file << "\n";

    // Write membrane surface to volume ratio to file
    file << "% Membrane surface to volume ratio (unit 1/cm)\n";
    file << "   membrane ratio = " << membrane_ratio << "\n";
    file << "\n";

    // Write conductivities to file
    file << "% Conductivities (unit mS/cm)\n";
    file << "   longitudinal internal conductivity = ";
    file << long_int_conduct << "\n";
    file << "   transverse internal conductivity   = ";
    file << trans_int_conduct << "\n";
    file << "   transmural internal conductivity   = ";
    file << transmur_int_conduct << "\n";
    file << "   longitudinal external conductivity = ";
    file << long_ext_conduct << "\n";
    file << "   transverse external conductivity   = ";
    file << trans_ext_conduct << "\n";
    file << "   transmural external conductivity   = ";
    file << transmur_ext_conduct << "\n";
    file << "\n";

    // Write ratio gap junctional resistance / internal resistance to file
    file << "% Ratio gap junctional resistance / internal resistance\n";
    file << "   relative gapjunctional resistance = ";
    file << gapjunc_ratio << "\n";

    // Write refractory period to file
    file << "% Refractory period (milliseconds)\n";
    file << "   refractory period = " << 0.001*refracperiod << "\n";
    file << "\n";

    // Write rest values potentials to file
    file << "% Rest values potentials (unit mV)\n";
    file << "   membrane potential rest = " << mempot_rest << "\n";
    file << "   internal potential rest = " << intpot_rest << "\n";
    file << "   external potential rest = " << extpot_rest << "\n";
    file << "\n";

    // Write node dimensions to file
    file << "% Node dimensions (unit cm)\n";
    file << "Node dimensions:\n";
    file << "   minimum length  = " << min_nodelength << "\n";
    file << "   maximum length  = " << max_nodelength << "\n";
    file << "   average length  = " << aver_nodelength << "\n";
    file << "   variance length = " << var_nodelength << "\n";
    file << "\n";
    file << "   minimum width   = " << min_nodewidth << "\n";
    file << "   maximum width   = " << max_nodewidth << "\n";
    file << "   average width   = " << aver_nodewidth << "\n";
    file << "   variance width  = " << var_nodewidth << "\n";
    file << "\n";
    file << "   minimum height  = " << min_nodeheight << "\n";
    file << "   maximum height  = " << max_nodeheight << "\n";
    file << "   average height  = " << aver_nodeheight << "\n";
    file << "   variance height = " << var_nodeheight << "\n";
    file << "\n";
    file << "   minimum radius  = " << min_noderadius << "\n";
    file << "   maximum radius  = " << max_noderadius << "\n";
    file << "   average radius  = " << aver_noderadius << "\n";
    file << "   variance radius = " << var_noderadius << "\n";
    file << "\n";

	// Write parameters to describe mechanical behaviour
	file << "% Parameters to describe mechanical behavior\n";
	file << "% Scale factor for contractile element (default 100 kPa)\n";
	file << "scale_contractile   : " << scale_contractile << "\n";
	file << "% Scale factor for series elastic element (default 28 kPa)\n";
	file << "scale_series        : " << scale_series << "\n";
	file << "% Scale factor for parallel elastic element (default 0.006 kPa)\n";
	file << "scale_parallel      : " << scale_parallel << "\n";
	file << "% Material constant for series elastic element (default 14.6 mu-1)\n";
	file << "material_series     : " << material_series << "\n";
	file << "% Material constant for titin (default 14.6 mu-1)\n";
	file << "material_titin      : " << material_titin << "\n";
	file << "% Material constant for collagen (default 30.0 mu-1)\n";
	file << "material_collagen   : " << material_collagen << "\n";
	file << "% Reference length for collagen (default 2.0 mu-1)\n";
	file << "ref_length_collagen : " << ref_length_collagen << "\n";
	file << "% Maximum velocity of sarcomere shortening (default 0.0055 mu/ms)\n";
	file << "v_max               : " << v_max << "\n";
	file << "% Hyperbolic shape of Hill relation (default 2)\n";
	file << "c_v                 : " << c_v << "\n";
	file << "\n";

	// Write parameters for Rice Model 4 and 5
	file << "% Default settings for Rice Model 4\n";
	file << "% rice_model      : " << RICEMODEL     << "\n";
	file << "% HTRPN_tot       : " << RICEHTRPNTOT  << " microM\n";
	file << "% LTRPN_tot       : " << RICELTRPNTOT  << " microM\n";
	file << "% k_htrpn_on      : " << RICEKHTRPNON  << " muM-1 ms-1\n";
	file << "% k_htrpn_off     : " << RICEKHTRPNOFF << " ms-1\n";
	file << "% k_ltrpn_on      : " << RICEKLTRPNON  << " microM-1 ms-1\n";
	file << "% k_ltrpn_off     : " << RICEKLTRPNOFF << " ms-1\n";
	file << "% k_trop_pn       : " << RICEKTROPPN   << " ms-1\n";
	file << "% f_XB            : " << RICEFXB       << " ms-1\n";
	file << "% g_XB_star       : " << RICEGXBSTAR   << " ms-1\n";
	file << "% \n";
	file << "% Parameters for Rice Model (4 or 5):\n";
	file << "rice_model        : " << rice_model  << "\n";
	file << "HTRPN_tot         : " << HTRPN_tot   << "\n";
	file << "LTRPN_tot         : " << LTRPN_tot   << "\n";
	file << "k_htrpn_on        : " << k_htrpn_on  << "\n";
	file << "k_htrpn_off       : " << k_htrpn_off << "\n";
	file << "k_ltrpn_on        : " << k_ltrpn_on  << "\n";
	file << "k_ltrpn_off       : " << k_ltrpn_off << "\n";
	file << "k_trop_pn         : " << k_trop_pn   << "\n";
	file << "f_XB              : " << f_XB        << "\n";
	file << "g_XB_star         : " << g_XB_star   << "\n";

    // End of file
    file << "% End of tissue type parameters file: " << filename << "\n";

    // Close tissue type parameters file
    file.close();
}


// Method to read tissue type parameters from file
void TissueType::read(string filename) 
{
    // Declarations
    Scanner *scanner;
    int      CurSym;      // internal reference to Current Symbol

    // Open tissue type parameters file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Parse tissue type parameters file
    scanner->expectSym (T_TISSUE_TYPE);
    name = scanner->expectString();

    // Initialize tissue type paramaters
    CurSym = scanner->getNextSym();
    while (CurSym == T_MEMBRANECAPACITANCE || CurSym == T_MEMBRANERATIO || 
           CurSym == T_LONGINTCONDUCT || CurSym == T_TRANSINTCONDUCT ||
           CurSym == T_TRANSMURINTCONDUCT || CurSym == T_LONGEXTCONDUCT ||
           CurSym == T_TRANSEXTCONDUCT || CurSym == T_TRANSMUREXTCONDUCT ||
           CurSym == T_GAPJUNCRATIO || CurSym == T_REFRACPERIOD || 
           CurSym == T_MEMPOTREST || CurSym == T_INTPOTREST || 
           CurSym == T_EXTPOTREST || CurSym == T_NODE_DIMENSIONS)
    {
        switch (CurSym) 
        {
        case T_MEMBRANECAPACITANCE:
             membrane_capacitance = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_MEMBRANERATIO:
             membrane_ratio = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_LONGINTCONDUCT:
             long_int_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_TRANSINTCONDUCT:
             trans_int_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_TRANSMURINTCONDUCT:
             transmur_int_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_LONGEXTCONDUCT:
             long_ext_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_TRANSEXTCONDUCT:
             trans_ext_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_TRANSMUREXTCONDUCT:
             transmur_ext_conduct = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_GAPJUNCRATIO:
             gapjunc_ratio = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_REFRACPERIOD:
             refracperiod = (Time) (1000*scanner->expectDouble());
             CurSym = scanner->getNextSym();
             break;
        case T_MEMPOTREST:
             mempot_rest = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_INTPOTREST:
             intpot_rest = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_EXTPOTREST:
             extpot_rest = scanner->expectDouble();
             CurSym = scanner->getNextSym();
             break;
        case T_NODE_DIMENSIONS:
             // Initialize node dimensions for tissue type
             CurSym = scanner->getNextSym();
             while (CurSym == T_LENGTH || CurSym == T_WIDTH || 
                    CurSym == T_HEIGHT || CurSym == T_RADIUS ||
                    CurSym == T_MAXIMUM || CurSym == T_MINIMUM ||
                    CurSym == T_AVERAGE || CurSym == T_VARIANCE ||
					CurSym == T_STRING)
             {
                 switch (CurSym) {
                 case T_LENGTH:
                      aver_nodelength = scanner->expectDouble();
                      break;
                 case T_WIDTH:
                      aver_nodewidth = scanner->expectDouble();
                      break;
                 case T_HEIGHT:
                      aver_nodeheight = scanner->expectDouble();
                      break;
                 case T_RADIUS:
                      aver_noderadius = scanner->expectDouble();
                      break;
                 case T_MAXIMUM:
                      CurSym = scanner->getNextSym();
                      switch (CurSym) {
                      case T_LENGTH:
                           max_nodelength = scanner->expectDouble();
                           break;
                      case T_WIDTH:
                           max_nodewidth = scanner->expectDouble();
                           break;
                      case T_HEIGHT:
                           max_nodeheight = scanner->expectDouble();
                           break;
                      case T_RADIUS:
                           max_noderadius = scanner->expectDouble();
                           break;
                      default:
                           cerr << "length, width, height or radius ";
                           cerr << "expected at line ";
                           cerr << scanner->getCurLine() << "\n";
                           break;
                      } // switch
                      break;
                 case T_MINIMUM:
                      CurSym = scanner->getNextSym();
                      switch (CurSym) {
                      case T_LENGTH:
                           min_nodelength = scanner->expectDouble();
                           break;
                      case T_WIDTH:
                           min_nodewidth = scanner->expectDouble();
                           break;
                      case T_HEIGHT:
                           min_nodeheight = scanner->expectDouble();
                           break;
                      case T_RADIUS:
                           min_noderadius = scanner->expectDouble();
                           break;
                      default:
                           cerr << "length, width, height or radius ";
                           cerr << "expected at line ";
                           cerr << scanner->getCurLine() << "\n";
                           break;
                      } // switch
                      break;
                 case T_AVERAGE:
                      CurSym = scanner->getNextSym();
                      switch (CurSym) {
                      case T_LENGTH:
                           aver_nodelength = scanner->expectDouble();
                           break;
                      case T_WIDTH:
                           aver_nodewidth = scanner->expectDouble();
                           break;
                      case T_HEIGHT:
                           aver_nodeheight = scanner->expectDouble();
                           break;
                      case T_RADIUS:
                           aver_noderadius = scanner->expectDouble();
                           break;
                      default:
                           cerr << "length, width, height or radius ";
                           cerr << "expected at line ";
                           cerr << scanner->getCurLine() << "\n";
                           break;
                      } // switch
                      break;
                 case T_VARIANCE:
                      CurSym = scanner->getNextSym();
                      switch (CurSym) 
                      {
                      case T_LENGTH:
                           var_nodelength = scanner->expectDouble();
                           break;
                      case T_WIDTH:
                           var_nodewidth = scanner->expectDouble();
                           break;
                      case T_HEIGHT:
                           var_nodeheight = scanner->expectDouble();
                           break;
                      case T_RADIUS:
                           var_noderadius = scanner->expectDouble();
                           break;
                      default:
                           cerr << "length, width, height or radius ";
                           cerr << "expected at line ";
                           cerr << scanner->getCurLine() << "\n";
                           break;
                      } // switch
                      break;
				 case T_STRING:
					if (scanner->getCurToken() == "scale_contractile")
					{
						scanner->expectSym (T_COLON);
						scale_contractile = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "scale_series")
					{
						scanner->expectSym (T_COLON);
						scale_series = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "scale_parallel")
					{
						scanner->expectSym (T_COLON);
						scale_parallel = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "material_series")
					{
						scanner->expectSym (T_COLON);
						material_series = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "material_titin")
					{
						scanner->expectSym (T_COLON);
						material_titin = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "material_collagen")
					{
						scanner->expectSym (T_COLON);
						material_collagen = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "ref_length_collagen")
					{
						scanner->expectSym (T_COLON);
						ref_length_collagen = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "v_max")
					{
						scanner->expectSym (T_COLON);
						v_max = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "c_v")
					{
						scanner->expectSym (T_COLON);
						c_v = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "rice_model")
					{
						scanner->expectSym (T_COLON);
						rice_model = scanner->expectInt();
					}
					else if (scanner->getCurToken() == "HTRPN_tot")
					{
						scanner->expectSym (T_COLON);
						HTRPN_tot = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "LTRPN_tot")
					{
						scanner->expectSym (T_COLON);
						LTRPN_tot = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "k_htrpn_on")
					{
						scanner->expectSym (T_COLON);
						k_htrpn_on = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "k_htrpn_off")
					{
						scanner->expectSym (T_COLON);
						k_htrpn_off = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "k_ltrpn_on")
					{
						scanner->expectSym (T_COLON);
						k_ltrpn_on = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "k_ltrpn_off")
					{
						scanner->expectSym (T_COLON);
						k_ltrpn_off = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "k_trop_pn")
					{
						scanner->expectSym (T_COLON);
						k_trop_pn = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "f_XB")
					{
						scanner->expectSym (T_COLON);
						f_XB = scanner->expectDouble();
					}
					else if (scanner->getCurToken() == "g_XB_star")
					{
						scanner->expectSym (T_COLON);
						g_XB_star = scanner->expectDouble();
					}
					else
					{
						cerr << "Error at line " << scanner->getCurLine() << ": ";
                        cerr << scanner->getCurToken() << " not expected\n";
					}
					break;
                 default:
                      cerr << "Error at line " << scanner->getCurLine() << ": ";
                      cerr << scanner->symToString(CurSym) << " not expected\n";
                      break;
                 } // switch
                 CurSym = scanner->getNextSym();
             } // while
             break;
        } // switch
    } // while

    // Close tissue type parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}
