#ifndef _TISSUETYPE_CLASS_
#define _TISSUETYPE_CLASS_

#include <iostream>
#include <string>
#include "settings.h"

/*---------------------------------------------------------------+
| Class: TissueType                                              |
| Class to store configuration parameters for different types of |
| tissue.                                                        |
|                                                                |
| Nico Kuijpers, October 12, 2000                                |
| Eindhoven University of Technology                             |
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

/**
Class to store configuration parameters for different types of tissue.
*/
class TissueType {

public:
    /// Constructor: initialization only
    TissueType();

    /// Constructor: read tissue type parameters from file
    TissueType (string filename);

    /// Destructor
    ~TissueType();

    /// Get minimum node length in cm
    double getMinNodeLength() const { return min_nodelength; }

    /// Get maximum node length in cm
    double getMaxNodeLength() const { return max_nodelength; }

    /// Get average node length in cm
    double getAverNodeLength() const { return aver_nodelength; }

    /// Get node length variance
    double getVarNodeLength() const { return var_nodelength; }

    /// Get minimum node width in cm
    double getMinNodeWidth() const { return min_nodewidth; }

    /// Get maximum node width in cm
    double getMaxNodeWidth() const { return max_nodewidth; }

    /// Get average node width in cm
    double getAverNodeWidth() const { return aver_nodewidth; }

    /// Get node width variance
    double getVarNodeWidth() const { return var_nodewidth; }

    /// Get minimum node height in cm
    double getMinNodeHeight() const { return min_nodeheight; }

    /// Get maximum node height in cm
    double getMaxNodeHeight() const { return max_nodeheight; }

    /// Get average node height in cm
    double getAverNodeHeight() const { return aver_nodeheight; }

    /// Get node height variance
    double getVarNodeHeight() const { return var_nodeheight; }

    /// Get membrane capacitance (unit microF/cm2)
    double getMembraneCapacitance() const { return membrane_capacitance; }

    /// Get membrane surface to volume ratio (unit 1/cm)
    double getMembraneRatio() const { return membrane_ratio; }

    /// Get longitudinal internal conducitivy (unit mS/cm)
    double getLongIntConduct() const { return long_int_conduct; }

    /// Get transverse internal conductivity (unit mS/cm)
    double getTransIntConduct() const { return trans_int_conduct; }

    /// Get transmural internal conductivity (unit mS/cm)
    double getTransmurIntConduct() const { return transmur_int_conduct; }

    /// Get longitudinal external conductivity (unit mS/cm)
    double getLongExtConduct() const { return long_ext_conduct; }

    /// Get transverse external conductivity (unit mS/cm)
    double getTransExtConduct() const { return trans_ext_conduct; }

    /// Get transmural external conductivity (unit mS/cm)
    double getTransmurExtConduct() const { return transmur_ext_conduct; }

    /// Get ratio gap junctional resistance / internal resistance (no unit)
    double getGapJunctionRatio() const { return gapjunc_ratio; }

    /// Get refractory period in microseconds
    Time getRefracPeriod() const { return refracperiod; }

    /// Get rest value membrane potential in mV
    double getMemPotRest() const { return mempot_rest; }

    /// Get rest valua internal potential in mV
    double getIntPotRest() const { return intpot_rest; }

    /// Get rest value external potential in mV
    double getExtPotRest() const { return extpot_rest; }

	/// Get scaling factor contractile element (kPa)
	double getScaleContractileElement() const { return scale_contractile; }

	/// Get scaling factor series elastic element (kPa)
	double getScaleSeriesElasticElement() const { return scale_series; }

	/// Get scaling factor parallel elastic element (kPa)
	double getScaleParallelElasticElement() const { return scale_parallel; }

	/// Get material constant series elastic element (mu-1)
	double getMaterialSeriesElasticElement() const { return material_series; }

	/// Get material constant parallel elastic element titin (mu-1)
	double getMaterialTitin() const { return material_titin; }

	/// Get material constant parallel elastic element collagen (mu-1)
	double getMaterialCollagen() const { return material_collagen; }

	/// Get reference length collagen (mu-1)
	double getRefLengthCollagen() const { return ref_length_collagen; }

	/// Get maximum velocity of sarcomere shortening (mum/ms)
	double getMaxVelocitySarcomereShortening() const { return v_max; }

	/// Get hyperbolic shape of Hill relation (-)
	double getHyperbolicShapeHillRelation() const { return c_v; }

    /// Get tissue type name
    string getName() const { return name; }

	/// Method to set parameters of Rice Model
	void setRiceModelParameters();

    /// Print contents on screen
    void print();

    /// Write contents to file
    void write(string filename);

    /// Read contents from file
    void read(string filename);

private:
    /// Default initialization
    void initialize();

    // Membrane capacitance (unit microF/cm2)
    double membrane_capacitance;

    // Membrane surface to volume ratio (unit 1/cm)
    double membrane_ratio;

    // Conductivities (unit mS/cm)
    double long_int_conduct;      // Longitudinal internal conductivity 
    double trans_int_conduct;     // Transverse internal conductivity 
    double transmur_int_conduct;  // Transmural internal conductivity 
    double long_ext_conduct;      // Longitudinal external conductivity 
    double trans_ext_conduct;     // Transverse external conductivity 
    double transmur_ext_conduct;  // Transmural external conductivity

    // Ratio gap junctional resistance / internal resistance (no unit)
    double gapjunc_ratio;         // Ratio gap junctional resistance

    // Refractory period (microseconds)
    Time refracperiod;         // Refractory period

    // Rest values potentials (unit mV)
    double mempot_rest;       // Rest value membrane potential
    double intpot_rest;       // Rest value internal potential
    double extpot_rest;       // Rest value external potential

    // Node dimensions (unit cm)
    double min_nodelength;    // Minimum node length
    double max_nodelength;    // Maximum node length
    double aver_nodelength;   // Average node length
    double var_nodelength;    // Node length variance
    double min_nodewidth;     // Minimum node width
    double max_nodewidth;     // Maximum node width
    double aver_nodewidth;    // Average node width
    double var_nodewidth;     // Node width variance
    double min_nodeheight;    // Minimum node height
    double max_nodeheight;    // Maximum node height
    double aver_nodeheight;   // Average node height
    double var_nodeheight;    // Node height variance
    double min_noderadius;    // Minimum node radius
    double max_noderadius;    // Maximum node radius
    double aver_noderadius;   // Average node radius
    double var_noderadius;    // Node radius variance

	// Parameters to describe mechanical behaviour
	double scale_contractile;   // Scaling factor contractile elt
	double scale_series;        // Scaling factor series elastic elt
	double scale_parallel;      // Scaling factor parallel elastic elt
	double material_series;     // Material constant series elastic elt
	double material_titin;      // Material constant titin
	double material_collagen;   // Material constant collagen
	double ref_length_collagen; // Reference length collagen
	double v_max;               // Maximum velocity of sarcomere shortening
	double c_v;                 // Hyperbolic shape of Hill relation

	// Parameters for Rice Model 4 and 5
	int    rice_model;  // Rice Model (4 or 5)
    double HTRPN_tot;   // Total troponin high-affinity site concentration
	double LTRPN_tot;   // Total troponin low-affinity site concentration
    double k_htrpn_on;  // Ca2+ on-rate for troponin high-affinity sites
    double k_htrpn_off; // Ca2+ off-rate for troponin high-affinity sites
    double k_ltrpn_on;  // Ca2+ on-rate for troponin low-affinity sites
    double k_ltrpn_off; // Ca2+ off-rate for troponin low-affinity sites
    double k_trop_pn;   // Tropomyosin rate from permissive to non-permissive
    double f_XB;        // Basic transition rate from weak to strong XB 
	double g_XB_star;   // Minimum transition rate from strong to weak XB

    // Identification
    int     id;         // Tissue type identification number
    string  name;       // Tissue type name
};

#endif
