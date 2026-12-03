////////////////////////////////////////////////////////////////////////////////////
//  - DOCS -                                                                        
////////////////////////////////////////////////////////////////////////////////////

/**
 * \file constants.hpp
 * \brief Physical, astronomical, geodetic, and mathematical constants.
 * \author [Insert Authors]
 * \date 2025-12-06
 */

////////////////////////////////////////////////////////////////////////////////////
// - HEADER - 
////////////////////////////////////////////////////////////////////////////////////

#pragma once

#include <cmath>

////////////////////////////////////////////////////////////////////////////////////
// - CONSTANTS - 
////////////////////////////////////////////////////////////////////////////////////

/// \namespace Const
/// \brief Collection of physical, astronomical, geodetic, and mathematical constants.
namespace Const {

    ////////////////// - CONSTANTS FOR EARTH ELLIPSOIDAL MODEL - ////////////////////

    // Enhanced WGS-84 (1984)

    inline constexpr double aE    = 6'378'137.00;          // Equatorial radius [m]
    inline constexpr double flatE = 1.0 / 298.257223563;   // Earth flattening [-]
    inline constexpr double rE    = 6'375'253.0;           // Mean radius [m]
    inline constexpr double wE    = 7.292115e-5;           // Angular rotation [rad/s]

    inline constexpr double bE    = aE * (1.0 - flatE);    // Polar radius [m]
    inline constexpr double eE2   = flatE * (2.0 - flatE); // Eccentricity squared [-]
    inline const     double eE    = std::sqrt(eE2);     // First eccentricity [-]

    ////////////////////////// - GRAVITATIONAL CONSTANTS - //////////////////////////

    inline constexpr double g0 = 9.80665;         // Gravity at sea level [m/s²]
    inline constexpr double mu = 3.986004418e14;  // Std. Grav. Param. (μ=GM) [m³/s²]
    inline constexpr double J2 = 1.0826359e-3;    // Second zonal harmonic [-]
    inline constexpr double J3 = 2.532153e-7;     // Third zonal harmonic  [-]
    inline constexpr double J4 = 1.6109876e-7;    // Fourth zonal harmonic [-]

    /////////////////////////// - ASTRONOMICAL CONSTANTS - ///////////////////////////

    // inline constexpr double AU = 149597870.691e3;   // Astronomical Unit [m] (IAU 2009)
    inline constexpr double AU = 149597870700.0;    // Astronomical Unit [m] (IAU 2012)

    //////////////////////////// - PHYSICAL CONSTANTS - /////////////////////////////

    inline constexpr double c     = 299'792'458.0;  // Speed of light [m/s]
    inline constexpr double T_abs = 273.15;         // Absolute temperature [K]
    inline constexpr double kB    = 1.3806488e-23;  // Boltzmann constant [J/K]
    inline constexpr double sb    = 5.670373e-8;    // Stefan-Boltzmann constant [W/m²·K⁴]
    inline constexpr double NA    = 6.02214076e23;  // Avogadro's number [1/mol]
    inline constexpr double R_gas = NA * kB;        // Universal gas constant [J/(K·mol)]

    ////////////////////////// - AIR PHYSICAL CONSTANTS - //////////////////////////

    inline constexpr double M     = 0.0289644; // Molar mass of Earth's air [kg/mol]
    inline constexpr double R_sp  = R_gas * M; // Specific gas constant for dry air [J/(kg·K)]
    inline constexpr double gamma = 1.4;       // Heat capacity ratio for air [-]
} // namespace Const

////////////////////////////////////////////////////////////////////////////////////
// - END - 
////////////////////////////////////////////////////////////////////////////////////
