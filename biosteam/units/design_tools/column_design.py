# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
General functional algorithms for the design and purchase cost estimation
of distillation columns.

References
----------
.. [1] Seider, W. D., Lewin,  D. R., Seader, J. D., Widagdo, S., Gani, R.,
    & Ng, M. K. (2017). Product and Process Design Principles. Wiley.
    Cost Accounting and Capital Cost Estimation (Chapter 16)
.. [2] M. Duss, R. Taylor. (2018)
    Predict Distillation Tray Efficiency. AICHE 
.. [3] Green, D. W. Distillation. In Perry’s Chemical Engineers’
    674 Handbook, 9 ed.; McGraw-Hill Education, 2018.

"""
import numpy as np
from numba import njit, objmode
import biosteam as bst
from warnings import warn

__all__ = ('compute_purchase_cost_of_trays',
           'compute_empty_tower_cost',
           'compute_plaform_ladder_cost',
           'compute_tower_weight',
           'compute_tower_wall_thickness',
           'compute_tray_base_purchase_cost',
           'compute_n_trays_factor',
           'compute_murphree_stage_efficiency',
           'compute_flow_parameter',
           'compute_max_capacity_parameter',
           'compute_max_vapor_velocity',
           'compute_downcomer_area_fraction',
           'compute_tower_diameter',
           'compute_tower_height')

# Minimum wall thicknesses [in] for vessel rigidity; one for each range of 
# inside diameters [ft] (up to 4, 4-6, 6-8, 8-10, and over 10) [1]_.
rigidity_diameters = np.array([4., 6., 8., 10.])
rigidity_wall_thicknesses = np.array([1/4, 5/16, 3/8, 7/16, 1/2])

# Vessels are fabricated from metal plates with thicknesses [in] in 
# increments of 1/16 (3/16 to 1/2), 1/8 (5/8 to 2), and 1/4 (2 1/4 to 3) [1]_.
plate_thicknesses = np.concatenate((
    np.arange(3, 9) / 16,
    np.arange(5, 17) / 8,
    np.arange(9, 13) / 4,
))

@njit(cache=True)
def _compute_purchase_cost_of_trays(N_T, Di, CE):
    F_CE = CE/500.
    C_BT = compute_tray_base_purchase_cost(Di)
    F_NT = compute_n_trays_factor(N_T)
    return N_T * F_CE * F_NT * C_BT

def compute_purchase_cost_of_trays(N_T, Di):
    """
    Return total cost of all trays at BioSTEAM's CEPCI.
    
    Parameters
    ----------
    N_T : int
        Number of trays.
    Di : float
        Inner diameter [ft].
    
    Notes
    -----
    The purchase cost is given by [1]_. See source code for details.
    The purchase cost is scaled according to BioSTEAM's Chemical
    Plant Cost Index, `biosteam.CE`.
    
    """
    return _compute_purchase_cost_of_trays(N_T, Di, bst.CE)

@njit(cache=True)
def _compute_empty_tower_cost(W, CE):
    logW = np.log(W)
    return CE/567. * np.exp(10.5449 - 0.4672*logW + 0.05482*logW*logW)

def compute_empty_tower_cost(W):
    """
    Return the cost [C_V; in USD] of an empty tower vessel at BioSTEAM's CEPCI.
    
    Parameters
    ----------
    W : float
        Weight [lb].
    
    
    Notes
    -----
    The purchase cost is given by [1]_. See source code for details.
    
    """
    return _compute_empty_tower_cost(W, bst.CE)

@njit(cache=True)
def _compute_plaform_ladder_cost(Di, L, CE):
    return CE/500. * 300.9*Di**0.63316*L**0.80161

def compute_plaform_ladder_cost(Di, L):
    """
    Return the cost [C_PL; in USD] of platforms and ladders at BioSTEAM's CEPCI.
    
    Parameters
    ----------
    Di: float
        Inner diameter [ft].
    L: float
        Legnth [ft].
    
    Notes
    -----
    The purchase cost is given by [1]_. See source code for details.
    
    """
    return _compute_plaform_ladder_cost(Di, L, bst.CE)

@njit(cache=True)
def compute_tower_weight(Di, L, tv, rho_M):
    """
    Return the weight [W; in lb] of the tower assuming 2:1 elliptical head.
    
    Parameters
    ----------
    Di : float
        Inner diameter [ft].
    L :  float
        Legnth [ft].
    tv : float
        Shell thickness [in].
    rho_M: floa
        Density of material [lb/in^3].
    
    Notes
    -----
    The tower weight is given by [1]_. See source code for details.
    
    """
    Di = Di*12.
    L = L*12.
    return np.pi*(Di+tv)*(L+0.8*Di)*tv*rho_M

@njit(cache=True)
def compute_tower_wall_thickness(Po, Di, L, S=15000., E=None, M=29.5):
    """
    Return the wall thinkness [ts; in inches] designed to withstand the
    internal pressure (or the external pressure if under vacuum) and the 
    wind/earthquake load at the bottom.
    
    Parameters
    ----------
    Po : float
        Operating internal pressure [psia].
    Di : float
        Internal diameter [ft].
    L : float
        Height [ft].
    S : float
        Maximum allowable stress [psi].
    E : float
        Fractional weld efficiency. Defaults to 0.85 for wall thicknesses 
        up to 1.25 in and 1 otherwise.
    M : float
        Modulus of elasticity [10^6 psi]. Defaults to 29.5 for carbon steel 
        and low-alloy steel at 200 °F.
    
    Notes
    -----
    The wall thickness is given by [1]_. See source code for details.
    Vacuum vessels are designed to withstand the external pressure
    without stiffening rings. The wall thickness includes a corrosion 
    allowance of 1/8 in.
    
    """
    # TODO: Incorporate temperature for choosing S and M
    # Equations and recommendations are from [1]_.
    Di_ft = Di
    Di = Di*12. # ft to in
    L = L*12.
    
    # Minimum thickness for vessel rigidity
    ts_min = rigidity_wall_thicknesses[np.searchsorted(rigidity_diameters, Di_ft)]
    
    Po_gauge = Po - 14.69
    if Po_gauge < 0.:
        # Vacuum vessels must withstand the external (collapsing) pressure 
        # without stiffening rings.
        Pe = -Po_gauge # Maximum pressure difference [psi]
        # Thickness to withstand the external pressure, Eq. (16.63); assumes 
        # a thin wall (Do = Di) and is applicable to tE/Do < 0.05.
        tE = 1.3*Di*(Pe*L/(M*1e6*Di))**0.4
        # Correction to thickness, Eq. (16.64)
        tEC = L*(0.18*Di - 2.2)*1e-5 - 0.19
        tp = tE + tEC
    else:
        # Get design pressure [psig], which should be higher than operating pressure.
        if Po_gauge > 1000.:
            Pd = 1.1*Po_gauge
        else:
            Pd = 10. # Recommended for 0 to 5 psig, also the lowest design pressure
            if Po_gauge > 5.:
                logPo = np.log(Po_gauge)
                Pd_high = np.exp(0.60608 + 0.91615*logPo + 0.0015655*logPo*logPo) # Eq. (16.61)
                if Pd_high > Pd: Pd = Pd_high
        
        # Calculate thinkess to withstand the internal pressure according 
        # to the ASME pressure-vessel code, Eq. (16.60).
        E_check = E is None
        if E_check:
            # Assume carbon steel with thickness more than 1.25 in
            E = 1.0 
        tp = Pd*Di/(2.*S*E-1.2*Pd)
        if E_check:
            # Weld efficiency of 0.85 for low thickness carbon steel
            if tp < 1.25:
                E = 0.85
                tp = Pd*Di/(2.*S*E-1.2*Pd)
    if tp < ts_min: tp = ts_min
    
    # Calculate thickness to withstand wind/earthquake load at the 
    # bottom of the tower, Eq. (16.62).
    Do = Di + 2.*tp
    tw = 0.22*(Do + 18.)*L*L/(S*Do*Do)
    
    # Average of the thickness at the top (tp) and at the bottom (tp + tw)
    tv = tp + 0.5*tw
    
    # Add corrosion allowence
    ts = tv + 1/8.
    
    # Round up to the next plate thickness (if available)
    if ts <= 3.: ts = plate_thicknesses[np.searchsorted(plate_thicknesses, ts)]
    return ts

@njit(cache=True)
def compute_tray_base_purchase_cost(Di):
    """Return the base cost of a tray [C_BT; USD] at a CE of 500.
    
    Parameters
    ----------
    Di : float
        Inner diameter [ft].
    
    Notes
    -----
    The purchase cost is given by [1]_. See source code for details.
    
    """
    return 412.6985 * np.exp(0.1482*Di)

@njit(cache=True)
def compute_n_trays_factor(N_T):
    """
    Return the cost factor for number of trays, F_NT.
    
    Parameters
    ----------
    N_T: Number of trays
    
    Notes
    -----
    The cost factor is given by [1]_. See source code for details.
    
    """
    if N_T < 20.:
        F_NT = 2.25/1.0414**N_T
    else:
        F_NT = 1.
    return F_NT

@njit(cache=True)
def compute_murphree_stage_efficiency(mu, alpha, L, V):
    """
    Return the sectional murphree efficiency, E_mv.
    
    Parameters
    ----------
    mu: float
        Viscosity [mPa*s]
    alpha: float
        Relative volatility.    
    L: float
        Liquid flow rate by mol.
    V: float
        Vapor flow rate by mol.
    
    Notes
    -----
    The efficiency is given by [2]_. See source code for details.
    
    """
    S = alpha*V/L # Stripping factor
    e = 0.503*mu**(-0.226)*(S if S > 1. else 1./S)**(-0.08 )
    if e < 1.: return e
    else: return 1.

@njit(cache=True)
def compute_flow_parameter(L, V, rho_V, rho_L):
    """
    Return the flow parameter, F_LV.
    
    Parameters
    ----------
    L : float
        Liquid flow rate by mass.
    V : float
        Vapor flow rate by mass.
    rho_V : float
        Vapor density.
    rho_L : float
        Liquid density.
    
    Notes
    -----
    The flow parameter is given by [3]_. See source code for details.
    
    """
    return L/V*(rho_V/rho_L)**0.5

@njit(cache=True)
def compute_max_capacity_parameter(TS, F_LV):
    """Return the maximum capacity parameter before flooding [C_sbf; in m/s].
    
    Parameters
    ----------
    TS : float
        Tray spacing [mm].
    F_LV : float
        Flow parameter.
    
    Notes
    -----
    The max capacity parameter is given by [3]_. See source code for details.
    
    """
    return 0.0105 + 8.127e-4*TS**0.755*np.exp(-1.463*F_LV**0.842)

@njit(cache=True)
def compute_max_vapor_velocity(C_sbf, sigma, rho_L, rho_V, F_F, A_ha):
    """
    Return the maximum allowable vapor velocity
    through the net area of flow before flooding [U_f; in m/s].
    
    Parameters
    ----------
    C_sbf : 
        Maximum Capacity Parameter (m/s)
    sigma : 
        Liquid surface tension (dyn/cm)
    rho_L : 
        Liquid density
    rho_V : 
        Vapor density
    F_F : 
        Foaming factor
    A_ha : 
        Ratio of open area, A_h, to active area, A_a.
    
    Notes
    -----
    The max vapor velocity is given by [3]_. See source code for details.
    
    """
    F_ST = (sigma/20.)**0.2 # Surface tension factor
    
    # Working area factor
    if A_ha >= 0.1 and A_ha <= 1.:
        F_HA = 1.
    elif A_ha >= 0.06:
        F_HA = 5.*A_ha + 0.5
    else:
        raise ValueError("ratio of open to active area, 'A', must be between 0.06 and 1") 
    
    return C_sbf * F_HA * F_ST * np.sqrt((rho_L-rho_V)/rho_V)

@njit(cache=True)
def compute_downcomer_area_fraction(F_LV):
    """
    Return the ratio of downcomer area to net (total) area, `A_dn`.
    
    Parameters
    ----------
    F_LV : float
        Flow parameter.

    Notes
    -----
    The fraction of downcomer area is given by [3]_. See source code for details.

    """
    if F_LV < 0.1:
        A_dn = 0.1
    elif F_LV < 1.:
        A_dn = 0.1 + (F_LV-0.1)/9.
    else:
        A_dn = 0.2
    return A_dn

@njit(cache=True)
def compute_tower_diameter(V_vol, U_f, f, A_dn):
    """Return tower diameter [D_T; in meter].
    
    Parameters
    ----------
    V_vol : float
        Vapor volumetric flow rate [m^3/s].
    U_f : float
        Maximum vapor velocity before flooding [m/s].
    f : float
        Ratio of actual velocity to `U_f`.
    A_dn : float
        Ratio of downcomer area to net (total) area.
    
    Notes
    -----
    The tower diameter is given by [3]_. See source code for details.
    
    """
    Di = np.sqrt(4. * V_vol/(f * U_f * np.pi* (1. - A_dn)))
    if Di < 0.914:
        # Make sure diameter is not too small
        Di = 0.914
    return Di

@njit(cache=True)
def compute_tower_height(TS, N_stages: int, top=True, bottom=True):
    """
    Return the height of a tower [H; in meter].
    
    Parameters
    ----------
    TS : float
        Tray spacing [mm].
    N_stages : float
        Number of stages.
    
    Notes
    -----
    The tower height is given by [3]_. See source code for details.
    
    """
    # 3 m bottoms surge capacity, 1.25 m above top tray to remove entrained liquid
    H = TS*N_stages/1000.
    if top:
        H += 1.2672
    if bottom:
        H += 3.
    return H 