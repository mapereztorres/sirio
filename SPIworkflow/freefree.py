# The expressions used here are from the following links:
#https://scholarlypublications.universiteitleiden.nl/access/item%3A3485847/view
#https://ar5iv.labs.arxiv.org/html/0803.4507
from setup import *
import scipy.integrate as integral
from functools import lru_cache

import SPIworkflow.SPIutils as spi
import numpy as np

def get_gaunt(T,nu):
    """
    Computes the thermally averaged free-free Gaunt factor in the radio regime
    (h nu << k T), using its two asymptotic forms (Rybicki & Lightman 1979, Sect. 5.3;
    Dulk 1985, ARA&A 23, 169):

    - Classical regime, T < 3.16e5 Z^2 K (= 2 Ry Z^2 / k; Oster 1961):
          g = sqrt(3)/pi * [ln((2kT)^(3/2) / (pi Z e^2 m_e^(1/2) nu)) - 5 gamma/2]
            = 9.77 + 1.27 log10(T^(3/2) / (Z nu))
    - Quantum (uncertainty-principle) regime, T > 3.16e5 Z^2 K, which applies to
      stellar coronae:
          g = sqrt(3)/pi * ln(4 k T / (zeta h nu)),  zeta = exp(gamma)
            = 13.55 + 1.27 log10(T / nu)

    gamma is Euler's constant. At the boundary the two forms differ by about 0.3 (3%).

    OUTPUT - g:  float or array - Gaunt factor
    INPUT  - T:  float - Temperature of the wind,  in Kelvin
           - nu: float or array - Observing frequency, in Hz
    It also takes into account the ionization state (Z - read from setup.py)
    """
    g_classical = 9.77 + 1.27 * np.log10(T**1.5 / (Z * nu))
    g_quantum   = 13.55 + 1.27 * np.log10(T / nu)
    g = np.where(T < 3.16e5 * Z**2, g_classical, g_quantum)
    return g

@lru_cache(maxsize=8)
def wind_profile(R_ff_in, R_ff_out, NSTEPS_FF, M_star, T_wind, m_av):
    """
    Distance grid and stellar wind speed along the line of sight used by ff_absorption.
    The wind speed does not depend on the mass-loss rate, so it is computed once per
    target and reused for every value of M_dot (and every field geometry).
    The arrays are read-only, since they are shared between calls.
    """
    #dist_absorption = np.linspace(R_ff_in, R_ff_out, NSTEPS_FF)
    # Logarithmic spacing is better if R_ff_out >> R_ff_in
    dist_absorption = np.logspace(np.log10(R_ff_in), np.log10(R_ff_out), NSTEPS_FF)
    v_sound, r_sonic, v_sw = spi.v_stellar_wind(dist_absorption, M_star, T_wind, m_av)
    dist_absorption.flags.writeable = False
    v_sw.flags.writeable = False
    return dist_absorption, v_sw

def ff_absorption(M_star, nu_ecm, T_wind, m_av, X_p, M_dot, R_ff_in, R_ff_out, NSTEPS_FF):
    '''
    Computes the optical depth, taunu, of free-free absorption at a given frequency, nu_ecm
    It uses the expression for the effective linear absorption coefficient, as given in
    Cox (2000), with a slight modification of the nomenclature. 

    OUTPUT - tau_nu   - Optical depth of free-free absoption
             kappa_nu - effective linear absorption coefficient 
             alpha_nu - kappa_nu / (ne * np)
    INPUT: 

    M_star - Star mass, in grams
    nu_ecm - Electron cyclotron frequency, in Hz
    T_wind - Temperature of the wind, in K (equal to T_corona for an isoth wind)
    m_av   - average particle mass of the stellar wind, in gr    
    X_p    - Fraction of protons
    M_dot   - stellar mass-loss rate, in units of the Sun mass-loss rate
    R_ff_in- Distance (from stellar center) where SPI emission takes place, in cm (>= 1.0)
    R_ff_out- Distance from stellar center where free-free absorption becomes negligible, in cm
    NSTEPS_FF - Number of steps for the computation of free-free absorption 

    Other parameters: 
    Z - ionisation state
    h - Planck constant
    k_B - Boltzmann constant
    '''
    dist_absorption, v_sw = wind_profile(R_ff_in, R_ff_out, NSTEPS_FF, M_star, T_wind, m_av)

    # Computing densities n_p and n_e to estimate kappa_nu
    n_sw = spi.n_wind(M_dot, dist_absorption, v_sw, m_av) 
    n_p  = n_sw * X_p
    n_e  = n_sw * (1 - X_p)

    # Gaunt factor
    g = get_gaunt(T_wind, nu_ecm)

    alpha_nu = 3.692 * 10**8 * (1 - np.exp((-h * nu_ecm)/(k_B * T_wind))) * Z**2 * g * T_wind**(-1/2) * nu_ecm**(-3)
    
    # Effective linear absorption coefficient
    kappa_nu = alpha_nu * n_e * n_p

    # Optical depth
    tau_nu = integral.trapezoid(kappa_nu, dist_absorption)

    return tau_nu, kappa_nu, alpha_nu
