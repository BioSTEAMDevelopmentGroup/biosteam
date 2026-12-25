# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
This module contains abstract classes for modeling stage-wise separations/reactions in unit operations.

"""
import thermosteam as tmo
from thermosteam.utils import jitdata, JitSignature
from thermosteam.base.sparse import SparseVector, sum_sparse_vectors
from inspect import signature
from thermosteam import separations as sep
import biosteam as bst
import flexsolve as flx
import numpy as np
import pandas as pd
import biosteam as bst
from scipy.optimize import minimize, differential_evolution
from scipy.interpolate import LinearNDInterpolator, CubicSpline
from math import inf
from typing import Callable, Optional
from copy import copy
from scipy.optimize import fsolve, least_squares
# from cyipopt import minimize_ipopt
from scipy.optimize._numdiff import approx_derivative
from scipy.spatial.distance import cdist
from collections import deque
from .. import Unit
from .._unit import design_input
from .design_tools import MESH
from numba import float64, int16, types, njit
from typing import NamedTuple, Iterable
import matplotlib.cm as cm
import matplotlib.colors as clr
import matplotlib.pyplot as plt
from thermosteam import (
    equilibrium, VariableNode,
)

__all__ = (
    'SinglePhaseStage',
    'ReactivePhaseStage',
    'StageEquilibrium',
    'MultiStageEquilibrium',
    'PhasePartition',
)

class IterationResult(NamedTuple):
    x: np.ndarray #: Point
    r: float #: Residual

class ResidualProfile(NamedTuple):
    time: np.ndarray
    iteration: np.ndarray
    log_residual: np.ndarray

# %% Inside-out tools

def algorithm_name(algorithm):
    # Dashes are accepted in place of spaces (e.g., 'inside-out')
    algorithm = algorithm.replace('-', ' ').replace('_', ' ')
    return 'inside out lle/rxn' if algorithm == 'inside out rxn/lle' else algorithm

compiled_surrogate_column_function = JitSignature(
    # Output variables
    residuals=float64[:],
    jacobian=float64[:, :],
    point=float64[:, :],
    
    # Intermediate variables
    T=float64[:],  
    x=float64[:, :], 
    y=float64[:, :], 
    K=float64[:, :], 
    T1=float64[:],
    T2=float64[:],
    K_T1=float64[:, :],
    K_T2=float64[:, :],
    hV=float64[:],
    hL=float64[:], 
    
    # Input variables
    Sb=float64[:],
    logSb=float64[:],
    variables=float64[:],
    
    # Column variables
    N_stages=int16,
    N_chemicals=int16,
    specified_variables=types.unicode_type,
    specified_values=float64[:],
    neg_asplit=float64[:],
    neg_bsplit=float64[:],
    top_split=float64[:],
    bottom_split=float64[:],
    feed_and_invariable_enthalpies=float64[:],
    feed_flows=float64[:, :],
    total_feed_flows=float64[:],
    bulk_feed=float64,
    alpha=float64[:, :],
    alpha_intercept=float64[:, :],
    alpha_slope=float64[:, :],
    logalpha=float64[:, :],
    logKb=float64[:],
    conversions=float64[:, :],
    conversion_directions=float64[:, :],
    conversion_slopes=float64[:, :],
    x_ref=float64[:, :],
    conversion_homotopy=float64,
    Hf=float64[:],
    Kb=float64[:],
    full_condenser=types.bool,
    H_magnitude=types.float64,
    MWs=float64[:],
    specifications_by_weight=types.bool,
    purity_weights=float64[:, :],
    
    # Stage variables
    A=float64[:],
    B=float64[:],
    hV_ref=float64[:],
    hL_ref=float64[:],
    CV=float64[:],
    CL=float64[:],
    
    # For invariable components
    iV=float64[:],
    iL=float64[:],
    ihV_ref=float64[:],
    ihL_ref=float64[:],
    iCV=float64[:],
    iCL=float64[:],
)

@njit(float64(float64[:], float64[:]), cache=True)
def Kb_bubble_point(x, alpha): # Eq. (39) in Wang et al. (2020)
    mask = x < 0
    if mask.any():
        x[mask] = 0
        x /= x.sum()
    return 1 / (alpha * x).sum()

@compiled_surrogate_column_function(output='logKb, logalpha')
def surrogate_reference_values(y, K):
    # K-value model of the improved inside-out method in 
    # Wang et al. (2020), Processes 8, 604, https://doi.org/10.3390/pr8050604.
    # Weighting factors, Eq. (32)
    y_over_K = y / (K + 1e-64)
    w = y_over_K / np.expand_dims(y_over_K.sum(axis=1), -1)
    # K value of the reference component, Eq. (15)
    logKb = (np.log(K + 1e-64) * w).sum(axis=1)
    # Relative volatilities, alpha = K / Kb; chemicals that do not 
    # vaporize have a relative volatility of 0
    logalpha = np.log(np.maximum(K / np.expand_dims(np.exp(logKb), -1), 1e-32))
    return logKb, logalpha

@compiled_surrogate_column_function(output='A, B')
def fit_Kb_model(T, y, logKb, logalpha, T1, K_T1, T2, K_T2):
    # Weighting factors, Eq. (32) in Wang et al. (2020)
    y_over_K = y / (np.exp(logalpha + np.expand_dims(logKb, -1)) + 1e-64)
    w = y_over_K / np.expand_dims(y_over_K.sum(axis=1), -1)
    # ln Kb = A + B / T, Eqs. (17-19). B is fit to the reference component 
    # K value at the temperatures of the adjacent stages, T1 and T2, and
    # A gives the K value of the reference component at T.
    logKb_T1 = (np.log(K_T1 + 1e-64) * w).sum(axis=1)
    logKb_T2 = (np.log(K_T2 + 1e-64) * w).sum(axis=1)
    B = (logKb_T1 - logKb_T2) / (1 / T1 - 1 / T2)
    A = logKb - B / T
    return A, B

@compiled_surrogate_column_function(output='alpha_intercept, hV_ref, hL_ref')
def fit_surrogate_intercepts(T, x, logalpha, alpha_slope, hV, CV, hL, CL):
    # The models give the reference values (logalpha, hV, and hL) at the 
    # reference temperatures and compositions (T and x), whatever the slopes.
    # log(alpha) = alpha_intercept + alpha_slope * x
    alpha_intercept = logalpha - alpha_slope * x
    # h = h_ref + C * T
    hV_ref = hV - CV * T
    hL_ref = hL - CL * T
    return alpha_intercept, hV_ref, hL_ref

@compiled_surrogate_column_function(output='point')
def Sb_to_point(Sb, N_stages, alpha, feed_flows, neg_asplit, neg_bsplit,
                A, B, N_chemicals):
    S = alpha * np.expand_dims(Sb, -1)
    xL = MESH.bottom_flow_rates(
        S, 
        feed_flows, 
        neg_asplit, 
        neg_bsplit,
        N_stages,
    )
    L = xL.sum(axis=1)
    x = xL / np.expand_dims(L, -1)
    yV = xL * S
    Kb = np.zeros(N_stages)
    for i in range(N_stages):
        Kb[i] = Kb_bubble_point(x[i], alpha[i])
    T = B / (np.log(Kb) - A)
    n = N_chemicals
    point = np.zeros((N_stages, n * 2 + 1))
    point[:, :n] = yV
    point[:, n] = T
    point[:, -n:] = xL
    return point

@compiled_surrogate_column_function(output='residuals')
def surrogate_residuals(
        logSb, N_stages, alpha, feed_flows, neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    if full_condenser:
        Sb = np.zeros(N_stages)
        Sb[1:] = np.exp(logSb)
    else:
        Sb = np.exp(logSb)
    S = alpha * np.expand_dims(Sb, -1)
    xL = MESH.bottom_flow_rates(
        S, 
        feed_flows, 
        neg_asplit, 
        neg_bsplit,
        N_stages,
    )
    L = xL.sum(axis=1)
    x = xL / np.expand_dims(L, -1)
    yV = xL * S
    V = yV.sum(axis=1)
    Kb = np.zeros(N_stages)
    for i in range(N_stages):
        Kb[i] = Kb_bubble_point(x[i], alpha[i])
    T = B / (np.log(Kb) - A)
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    ihV = ihV_ref + iCV * T
    ihL = ihL_ref + iCL * T
    HV = hV * V + ihV * iV
    HL = hL * L + ihL * iL
    residuals = np.zeros(N_stages - full_condenser)
    # Flow rate residuals are relative to the feed, as energy balance 
    # residuals are relative to H_magnitude
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for i in range(full_condenser, N_stages):
        var = specified_variables[i]
        value = specified_values[i]
        ri = i - full_condenser
        if var == 'Q':
            H_out = HV[i] + HL[i]
            H_in = feed_and_invariable_enthalpies[i]
            i0 = i - 1
            if i0 != -1: 
                H_in += (1 - bottom_split[i0]) * HL[i0]
            i1 = i + 1
            if i1 != N_stages: 
                H_in += (1 - top_split[i1]) * HV[i1]
            residuals[ri] = (H_out - H_in - value) / H_magnitude
        elif var == 'T':
            residuals[ri] = value - T[i]
        elif var == 'B':
            residuals[ri] = (V[i] - L[i] * value) / bulk_feed
        elif var == 'W':
            yi = yV[i]
            yi /= yi.sum()
            residuals[ri] = (V[i] * (MWs * yi).sum() - L[i] * (MWs * x[i]).sum() * value) / feed_mass
        elif var == 'F':
            if specifications_by_weight:
                residuals[ri] = value - L[i] * (MWs * x[i]).sum() / feed_mass
            else:
                residuals[ri] = value - L[i] / bulk_feed
        elif var == 'X':
            # Fraction of the specified chemicals in the liquid minus the 
            # specified fraction: ((keys - purity) * basis * xL).sum() / (basis * xL).sum().
            # A stage without liquid cannot divide by zero.
            residuals[ri] = (purity_weights[i] * xL[i]).sum() / ((purity_basis * xL[i]).sum() + 1e-64)
        elif var == 'Y':
            # Fraction of the specified chemicals in the vapor minus the 
            # specified fraction: ((keys - purity) * basis * yV).sum() / (basis * yV).sum().
            # A stage without vapor cannot divide by zero.
            residuals[ri] = (purity_weights[i] * yV[i]).sum() / ((purity_basis * yV[i]).sum() + 1e-64)
        else:
            raise RuntimeError('unknown specification')
    return residuals

@compiled_surrogate_column_function(output='jacobian')
def surrogate_jacobian(
        logSb, N_stages, alpha, feed_flows, neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    # Analytic Jacobian of `surrogate_residuals` with respect to logSb;
    # jacobian[i, j] is the derivative of residual i with respect to logSb[j].
    if full_condenser:
        Sb = np.zeros(N_stages)
        Sb[1:] = np.exp(logSb)
    else:
        Sb = np.exp(logSb)
    S = alpha * np.expand_dims(Sb, -1)
    last = N_stages - 1
    
    # The component material balances are tridiagonal, M @ xL = feed_flows,
    # with `neg_bsplit` as the lower diagonal, (1 + S) as the diagonal, and
    # (neg_asplit * S) as the upper diagonal. The factors of Thomas' algorithm
    # (m, b, c) are reused to solve for the derivatives of xL.
    b = 1. + S
    c = np.expand_dims(neg_asplit[1:], -1) * S[1:]
    m = np.zeros((last, alpha.shape[1]))
    xL = feed_flows.copy()
    for i in range(last):
        inext = i + 1
        m[i] = neg_bsplit[i] / b[i]
        b[inext] -= m[i] * c[i]
        xL[inext] -= m[i] * xL[i]
    xL[last] /= b[last]
    for i in range(last - 1, -1, -1):
        xL[i] = (xL[i] - c[i] * xL[i + 1]) / b[i]
    yV = xL * S
    L = xL.sum(axis=1)
    V = yV.sum(axis=1)
    
    # Negative liquid flow rates do not count towards the liquid 
    # composition (as in `Kb_bubble_point`).
    positive = np.ones(xL.shape)
    for i in range(N_stages):
        negative = xL[i] / L[i] < 0
        if negative.any(): positive[i][negative] = 0.
    xLp = xL * positive
    Lp = xLp.sum(axis=1)
    
    # Kb = Lp / (alpha * xLp).sum(), Eq. (39) in Wang et al. (2020)
    alphap = alpha * positive
    alphaLp = (alphap * xLp).sum(axis=1)
    logKb_minus_A = np.log(Lp / alphaLp) - A
    T = B / logKb_minus_A
    dTdlogKb = - T / logKb_minus_A
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    dHVdT = CV * V + iCV * iV
    dHLdT = CL * L + iCL * iL
    
    # Mass flow rates
    MWp = MWs * positive
    mean_MW_L = (MWp * xLp).sum(axis=1) / Lp
    MW_S = MWs * S
    mV = (MW_S * xL).sum(axis=1)
    
    N = N_stages - full_condenser
    jacobian = np.zeros((N, N))
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for j in range(full_condenser, N_stages):
        # Derivative of the material balance with respect to logSb[j]:
        # M @ dxL = - dM @ xL, which is only nonzero at stages j - 1 and j.
        dxL = np.zeros(xL.shape)
        dxL[j] = -yV[j]
        if j == 0: 
            start = 0
        else:
            start = j - 1
            dxL[start] = -neg_asplit[j] * yV[j]
        for i in range(start, last):
            dxL[i + 1] -= m[i] * dxL[i]
        dxL[last] /= b[last]
        for i in range(last - 1, -1, -1):
            dxL[i] = (dxL[i] - c[i] * dxL[i + 1]) / b[i]
        
        # Bulk flow rates
        dL = dxL.sum(axis=1)
        dV = (S * dxL).sum(axis=1)
        dV[j] += V[j]
        
        # Temperatures, T = B / (log(Kb) - A)
        dLp = (positive * dxL).sum(axis=1)
        dT = dTdlogKb * (dLp / Lp - (alphap * dxL).sum(axis=1) / alphaLp)
        
        # Enthalpy flow rates
        dHV = dHVdT * dT + hV * dV
        dHL = dHLdT * dT + hL * dL
        
        # Mass flow rates
        dmV = (MW_S * dxL).sum(axis=1)
        dmV[j] += mV[j]
        dmL = (
            mean_MW_L * dL 
            + L * ((MWp * dxL).sum(axis=1) - mean_MW_L * dLp) / Lp
        )
        
        cj = j - full_condenser
        for i in range(full_condenser, N_stages):
            var = specified_variables[i]
            value = specified_values[i]
            ri = i - full_condenser
            if var == 'Q':
                dH = dHV[i] + dHL[i]
                i0 = i - 1
                if i0 != -1: 
                    dH -= (1 - bottom_split[i0]) * dHL[i0]
                i1 = i + 1
                if i1 != N_stages: 
                    dH -= (1 - top_split[i1]) * dHV[i1]
                jacobian[ri, cj] = dH / H_magnitude
            elif var == 'T':
                jacobian[ri, cj] = -dT[i]
            elif var == 'B':
                jacobian[ri, cj] = (dV[i] - dL[i] * value) / bulk_feed
            elif var == 'W':
                jacobian[ri, cj] = (dmV[i] - dmL[i] * value) / feed_mass
            elif var == 'F':
                if specifications_by_weight:
                    jacobian[ri, cj] = -dmL[i] / feed_mass
                else:
                    jacobian[ri, cj] = -dL[i] / bulk_feed
            elif var == 'X':
                flow = (purity_basis * xL[i]).sum() + 1e-64
                residual = (purity_weights[i] * xL[i]).sum() / flow
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dxL[i]).sum() / flow
            elif var == 'Y':
                flow = (purity_basis * yV[i]).sum() + 1e-64
                residual = (purity_weights[i] * yV[i]).sum() / flow
                dyVi = S[i] * dxL[i] # yV = S * xL
                if i == j: dyVi = dyVi + yV[j]
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dyVi).sum() / flow
            else:
                raise RuntimeError('unknown specification')
    return jacobian

@compiled_surrogate_column_function(output='residuals')
def composition_dependent_surrogate_residuals(
        variables, N_stages, N_chemicals, alpha_intercept, alpha_slope, 
        feed_flows, neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    # The variables are log(Sb) of each stage (except for a full condenser)
    # followed by log(alpha) of each chemical in each stage.
    N_specifications = N_stages - full_condenser
    Sb = np.zeros(N_stages)
    Sb[full_condenser:] = np.exp(variables[:N_specifications])
    logalpha = np.ascontiguousarray(variables[N_specifications:]).reshape((N_stages, N_chemicals))
    alpha = np.exp(logalpha)
    S = alpha * np.expand_dims(Sb, -1)
    xL = MESH.bottom_flow_rates(
        S,
        feed_flows, 
        neg_asplit, 
        neg_bsplit,
        N_stages,
    )
    L = xL.sum(axis=1)
    x = xL / np.expand_dims(L, -1)
    yV = xL * S
    V = yV.sum(axis=1)
    Kb = np.zeros(N_stages)
    for i in range(N_stages):
        Kb[i] = Kb_bubble_point(x[i], alpha[i])
    T = B / (np.log(Kb) - A)
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    ihV = ihV_ref + iCV * T
    ihL = ihL_ref + iCL * T
    HV = hV * V + ihV * iV
    HL = hL * L + ihL * iL
    residuals = np.zeros(N_specifications + N_stages * N_chemicals)
    # Relative volatilities depend on the liquid composition (Boston, 1980):
    # log(alpha) = alpha_intercept + alpha_slope * x
    residuals[N_specifications:] = (logalpha - alpha_intercept - alpha_slope * x).ravel()
    # Flow rate residuals are relative to the feed, as energy balance 
    # residuals are relative to H_magnitude
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for i in range(full_condenser, N_stages):
        var = specified_variables[i]
        value = specified_values[i]
        ri = i - full_condenser
        if var == 'Q':
            H_out = HV[i] + HL[i]
            H_in = feed_and_invariable_enthalpies[i]
            i0 = i - 1
            if i0 != -1: 
                H_in += (1 - bottom_split[i0]) * HL[i0]
            i1 = i + 1
            if i1 != N_stages: 
                H_in += (1 - top_split[i1]) * HV[i1]
            residuals[ri] = (H_out - H_in - value) / H_magnitude
        elif var == 'T':
            residuals[ri] = value - T[i]
        elif var == 'B':
            residuals[ri] = (V[i] - L[i] * value) / bulk_feed
        elif var == 'W':
            yi = yV[i]
            yi /= yi.sum()
            residuals[ri] = (V[i] * (MWs * yi).sum() - L[i] * (MWs * x[i]).sum() * value) / feed_mass
        elif var == 'F':
            if specifications_by_weight:
                residuals[ri] = value - L[i] * (MWs * x[i]).sum() / feed_mass
            else:
                residuals[ri] = value - L[i] / bulk_feed
        elif var == 'X':
            # Fraction of the specified chemicals in the liquid minus the 
            # specified fraction: ((keys - purity) * basis * xL).sum() / (basis * xL).sum().
            # A stage without liquid cannot divide by zero.
            residuals[ri] = (purity_weights[i] * xL[i]).sum() / ((purity_basis * xL[i]).sum() + 1e-64)
        elif var == 'Y':
            # Fraction of the specified chemicals in the vapor minus the 
            # specified fraction: ((keys - purity) * basis * yV).sum() / (basis * yV).sum().
            # A stage without vapor cannot divide by zero.
            residuals[ri] = (purity_weights[i] * yV[i]).sum() / ((purity_basis * yV[i]).sum() + 1e-64)
        else:
            raise RuntimeError('unknown specification')
    return residuals

@compiled_surrogate_column_function(output='jacobian')
def composition_dependent_surrogate_jacobian(
        variables, N_stages, N_chemicals, alpha_intercept, alpha_slope, 
        feed_flows, neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    # Analytic Jacobian of `composition_dependent_surrogate_residuals`; jacobian[i, j] is the 
    # derivative of residual i with respect to variable j.
    N_specifications = N_stages - full_condenser
    Sb = np.zeros(N_stages)
    Sb[full_condenser:] = np.exp(variables[:N_specifications])
    alpha = np.exp(np.ascontiguousarray(variables[N_specifications:]).reshape((N_stages, N_chemicals)))
    S = alpha * np.expand_dims(Sb, -1)
    last = N_stages - 1
    
    # The component material balances are tridiagonal, M @ xL = feed_flows,
    # with `neg_bsplit` as the lower diagonal, (1 + S) as the diagonal, and
    # (neg_asplit * S) as the upper diagonal. The factors of Thomas' algorithm
    # (m, b, c) are reused to solve for the derivatives of xL.
    b = 1. + S
    c = np.expand_dims(neg_asplit[1:], -1) * S[1:]
    m = np.zeros((last, N_chemicals))
    xL = feed_flows.copy()
    for i in range(last):
        inext = i + 1
        m[i] = neg_bsplit[i] / b[i]
        b[inext] -= m[i] * c[i]
        xL[inext] -= m[i] * xL[i]
    xL[last] /= b[last]
    for i in range(last - 1, -1, -1):
        xL[i] = (xL[i] - c[i] * xL[i + 1]) / b[i]
    yV = xL * S
    L = xL.sum(axis=1)
    V = yV.sum(axis=1)
    
    # Negative liquid flow rates do not count towards the liquid 
    # composition (as in `Kb_bubble_point`).
    positive = (xL / np.expand_dims(L, -1) >= 0) * 1.
    xLp = xL * positive
    Lp = xLp.sum(axis=1)
    xp = xLp / np.expand_dims(Lp, -1)
    
    # Kb = Lp / (alpha * xLp).sum(), Eq. (39) in Wang et al. (2020)
    alphap = alpha * positive
    alphaLp = (alphap * xLp).sum(axis=1)
    logKb_minus_A = np.log(Lp / alphaLp) - A
    T = B / logKb_minus_A
    dTdlogKb = - T / logKb_minus_A
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    dHVdT = CV * V + iCV * iV
    dHLdT = CL * L + iCL * iL
    
    # Mass flow rates
    MWp = MWs * positive
    mean_MW_L = (MWp * xLp).sum(axis=1) / Lp
    MW_S = MWs * S
    # mV = (MW_S * xL).sum(axis=1)
    
    N = N_specifications + N_stages * N_chemicals
    jacobian = np.zeros((N, N))
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for cj in range(N):
        # Derivative of the stripping factors of stage j, S[j] = alpha[j] * Sb[j], 
        # with respect to log(Sb[j]) or log(alpha[j, k]), and of
        # the denominator of Kb with respect to log(alpha[j, k]).
        dS = np.zeros(N_chemicals)
        dalphaLp = 0.
        if cj < N_specifications:
            j = cj + full_condenser
            dS[:] = S[j]
        else:
            j = (cj - N_specifications) // N_chemicals
            k = (cj - N_specifications) % N_chemicals
            dS[k] = S[j, k]
            dalphaLp = alphap[j, k] * xLp[j, k]
        
        # Derivative of the material balance, M @ dxL = - dM @ xL, 
        # which is only nonzero at stages j - 1 and j.
        dyV = dS * xL[j]
        dxL = np.zeros(xL.shape)
        dxL[j] = -dyV
        if j == 0: 
            start = 0
        else:
            start = j - 1
            dxL[start] = -neg_asplit[j] * dyV
        for i in range(start, last):
            dxL[i + 1] -= m[i] * dxL[i]
        dxL[last] /= b[last]
        for i in range(last - 1, -1, -1):
            dxL[i] = (dxL[i] - c[i] * dxL[i + 1]) / b[i]
        
        # Bulk flow rates
        dL = dxL.sum(axis=1)
        dV = (S * dxL).sum(axis=1)
        dV[j] += dyV.sum()
        
        # Liquid compositions
        dxLp = positive * dxL
        dLp = dxLp.sum(axis=1)
        dx = (dxLp - xp * np.expand_dims(dLp, -1)) / np.expand_dims(Lp, -1)
        
        # Temperatures, T = B / (log(Kb) - A)
        dlogKb = dLp / Lp - (alphap * dxL).sum(axis=1) / alphaLp
        dlogKb[j] -= dalphaLp / alphaLp[j]
        dT = dTdlogKb * dlogKb
        
        # Enthalpy flow rates
        dHV = dHVdT * dT + hV * dV
        dHL = dHLdT * dT + hL * dL
        
        # Mass flow rates
        dmV = (MW_S * dxL).sum(axis=1)
        dmV[j] += (MWs * dyV).sum()
        dmL = (
            mean_MW_L * dL 
            + L * ((MWp * dxL).sum(axis=1) - mean_MW_L * dLp) / Lp
        )
        
        # log(alpha) - alpha_intercept - alpha_slope * x
        jacobian[N_specifications:, cj] = (-alpha_slope * dx).ravel()
        if cj >= N_specifications: jacobian[cj, cj] += 1.
        
        for i in range(full_condenser, N_stages):
            var = specified_variables[i]
            value = specified_values[i]
            ri = i - full_condenser
            if var == 'Q':
                dH = dHV[i] + dHL[i]
                i0 = i - 1
                if i0 != -1: 
                    dH -= (1 - bottom_split[i0]) * dHL[i0]
                i1 = i + 1
                if i1 != N_stages: 
                    dH -= (1 - top_split[i1]) * dHV[i1]
                jacobian[ri, cj] = dH / H_magnitude
            elif var == 'T':
                jacobian[ri, cj] = -dT[i]
            elif var == 'B':
                jacobian[ri, cj] = (dV[i] - dL[i] * value) / bulk_feed
            elif var == 'W':
                jacobian[ri, cj] = (dmV[i] - dmL[i] * value) / feed_mass
            elif var == 'F':
                if specifications_by_weight:
                    jacobian[ri, cj] = -dmL[i] / feed_mass
                else:
                    jacobian[ri, cj] = -dL[i] / bulk_feed
            elif var == 'X':
                flow = (purity_basis * xL[i]).sum() + 1e-64
                residual = (purity_weights[i] * xL[i]).sum() / flow
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dxL[i]).sum() / flow
            elif var == 'Y':
                flow = (purity_basis * yV[i]).sum() + 1e-64
                residual = (purity_weights[i] * yV[i]).sum() / flow
                dyVi = S[i] * dxL[i] # yV = S * xL
                if i == j: dyVi = dyVi + dyV
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dyVi).sum() / flow
            else:
                raise RuntimeError('unknown specification')
    return jacobian

@compiled_surrogate_column_function(output='residuals')
def reactive_composition_dependent_surrogate_residuals(
        variables, N_stages, N_chemicals, alpha_intercept, alpha_slope, 
        feed_flows, conversions, conversion_directions, conversion_slopes, x_ref, conversion_homotopy, Hf,
        neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    # The variables are log(Sb) of each stage (except for a full condenser),
    # log(alpha) of each chemical in each stage, and the change in extent of
    # reaction of each stage [kmol/h]. The given conversions change along 
    # their own direction, so the stoichiometry of each stage is constant.
    N_specifications = N_stages - full_condenser
    N_conversions = N_specifications + N_stages * N_chemicals
    Sb = np.zeros(N_stages)
    Sb[full_condenser:] = np.exp(variables[:N_specifications])
    logalpha = np.ascontiguousarray(variables[N_specifications:N_conversions]).reshape((N_stages, N_chemicals))
    extents = variables[N_conversions:]
    reacted = conversion_homotopy * (conversions + conversion_directions * np.expand_dims(extents, -1))
    alpha = np.exp(logalpha)
    S = alpha * np.expand_dims(Sb, -1)
    xL = MESH.bottom_flow_rates(
        S,
        feed_flows + reacted, 
        neg_asplit, 
        neg_bsplit,
        N_stages,
    )
    L = xL.sum(axis=1)
    x = xL / np.expand_dims(L, -1)
    yV = xL * S
    V = yV.sum(axis=1)
    Kb = np.zeros(N_stages)
    for i in range(N_stages):
        Kb[i] = Kb_bubble_point(x[i], alpha[i])
    T = B / (np.log(Kb) - A)
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    ihV = ihV_ref + iCV * T
    ihL = ihL_ref + iCL * T
    HV = hV * V + ihV * iV
    HL = hL * L + ihL * iL
    reaction_enthalpies = (reacted * Hf).sum(axis=1)
    residuals = np.zeros(N_conversions + N_stages)
    # Relative volatilities depend on the liquid composition (Boston, 1980):
    # log(alpha) = alpha_intercept + alpha_slope * x
    residuals[N_specifications:N_conversions] = (logalpha - alpha_intercept - alpha_slope * x).ravel()
    # Conversions are linear with respect to the liquid composition:
    # extent = conversion_slopes @ (x - x_ref)
    residuals[N_conversions:] = (extents - (conversion_slopes * (x - x_ref)).sum(axis=1)) / bulk_feed
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for i in range(full_condenser, N_stages):
        var = specified_variables[i]
        value = specified_values[i]
        ri = i - full_condenser
        if var == 'Q':
            H_out = HV[i] + HL[i]
            H_in = feed_and_invariable_enthalpies[i] - reaction_enthalpies[i]
            i0 = i - 1
            if i0 != -1: 
                H_in += (1 - bottom_split[i0]) * HL[i0]
            i1 = i + 1
            if i1 != N_stages: 
                H_in += (1 - top_split[i1]) * HV[i1]
            residuals[ri] = (H_out - H_in - value) / H_magnitude
        elif var == 'T':
            residuals[ri] = value - T[i]
        elif var == 'B':
            residuals[ri] = (V[i] - L[i] * value) / bulk_feed
        elif var == 'W':
            yi = yV[i]
            yi /= yi.sum()
            residuals[ri] = (V[i] * (MWs * yi).sum() - L[i] * (MWs * x[i]).sum() * value) / feed_mass
        elif var == 'F':
            if specifications_by_weight:
                residuals[ri] = value - L[i] * (MWs * x[i]).sum() / feed_mass
            else:
                residuals[ri] = value - L[i] / bulk_feed
        elif var == 'X':
            # Fraction of the specified chemicals in the liquid minus the 
            # specified fraction: ((keys - purity) * basis * xL).sum() / (basis * xL).sum().
            # A stage without liquid cannot divide by zero.
            residuals[ri] = (purity_weights[i] * xL[i]).sum() / ((purity_basis * xL[i]).sum() + 1e-64)
        elif var == 'Y':
            # Fraction of the specified chemicals in the vapor minus the 
            # specified fraction: ((keys - purity) * basis * yV).sum() / (basis * yV).sum().
            # A stage without vapor cannot divide by zero.
            residuals[ri] = (purity_weights[i] * yV[i]).sum() / ((purity_basis * yV[i]).sum() + 1e-64)
        else:
            raise RuntimeError('unknown specification')
    return residuals

@compiled_surrogate_column_function(output='jacobian')
def reactive_composition_dependent_surrogate_jacobian(
        variables, N_stages, N_chemicals, alpha_intercept, alpha_slope, 
        feed_flows, conversions, conversion_directions, conversion_slopes, x_ref, conversion_homotopy, Hf,
        neg_asplit, neg_bsplit,
        A, B, hV_ref, CV, hL_ref, CL,
        specified_variables, specified_values, feed_and_invariable_enthalpies, top_split, bottom_split,
        bulk_feed, full_condenser, H_magnitude, MWs, specifications_by_weight, purity_weights,
        ihV_ref, iCV, ihL_ref, iCL, iV, iL
    ):
    # Analytic Jacobian of `reactive_composition_dependent_surrogate_residuals`; 
    # columns follow the variables: log(Sb), log(alpha), and then the 
    # changes in extent of reaction.
    N_specifications = N_stages - full_condenser
    N_conversions = N_specifications + N_stages * N_chemicals
    Sb = np.zeros(N_stages)
    Sb[full_condenser:] = np.exp(variables[:N_specifications])
    alpha = np.exp(np.ascontiguousarray(variables[N_specifications:N_conversions]).reshape((N_stages, N_chemicals)))
    S = alpha * np.expand_dims(Sb, -1)
    last = N_stages - 1
    
    # Thomas' algorithm for the component material balances, as in 
    # `surrogate_jacobian`; the factors (m, b, c) are reused to solve for 
    # the derivatives of xL. Pivots, b = 1 + q, are built without 
    # subtractions (as in `MESH.bottom_flow_rates`).
    b = 1. + S
    c = np.expand_dims(neg_asplit[1:], -1) * S[1:]
    m = np.zeros((last, N_chemicals))
    q = S[0]
    xL = feed_flows + conversion_homotopy * (conversions + conversion_directions * np.expand_dims(variables[N_conversions:], -1))
    for i in range(last):
        inext = i + 1
        m[i] = neg_bsplit[i] / b[i]
        q = S[inext] * (q + (1. - neg_bsplit[i] * neg_asplit[inext])) / b[i]
        b[inext] = 1. + q
        xL[inext] -= m[i] * xL[i]
    xL[last] /= b[last]
    for i in range(last - 1, -1, -1):
        xL[i] = (xL[i] - c[i] * xL[i + 1]) / b[i]
    yV = xL * S
    L = xL.sum(axis=1)
    V = yV.sum(axis=1)
    
    # Negative liquid flow rates do not count towards the liquid 
    # composition (as in `Kb_bubble_point`).
    positive = (xL / np.expand_dims(L, -1) >= 0) * 1.
    xLp = xL * positive
    Lp = xLp.sum(axis=1)
    xp = xLp / np.expand_dims(Lp, -1)
    
    # Kb = Lp / (alpha * xLp).sum(), Eq. (39) in Wang et al. (2020)
    alphap = alpha * positive
    alphaLp = (alphap * xLp).sum(axis=1)
    logKb_minus_A = np.log(Lp / alphaLp) - A
    T = B / logKb_minus_A
    dTdlogKb = - T / logKb_minus_A
    hV = hV_ref + CV * T
    hL = hL_ref + CL * T
    dHVdT = CV * V + iCV * iV
    dHLdT = CL * L + iCL * iL
    
    # Mass flow rates
    MWp = MWs * positive
    mean_MW_L = (MWp * xLp).sum(axis=1) / Lp
    MW_S = MWs * S
    
    N = N_conversions + N_stages
    jacobian = np.zeros((N, N))
    feed_mass = (MWs * feed_flows).sum()
    purity_basis = MWs if specifications_by_weight else np.ones(MWs.size)
    for cj in range(N):
        # Derivative of the stripping factors of stage j, S[j] = alpha[j] * Sb[j], 
        # with respect to log(Sb[j]) or log(alpha[j, k]), of the denominator 
        # of Kb with respect to log(alpha[j, k]), and of the material reacted
        # in stage j with respect to its change in extent of reaction.
        dS = np.zeros(N_chemicals)
        dreacted = np.zeros(N_chemicals)
        dalphaLp = 0.
        if cj < N_specifications:
            j = cj + full_condenser
            dS[:] = S[j]
        elif cj < N_conversions:
            j = (cj - N_specifications) // N_chemicals
            k = (cj - N_specifications) % N_chemicals
            dS[k] = S[j, k]
            dalphaLp = alphap[j, k] * xLp[j, k]
        else:
            j = cj - N_conversions
            dreacted[:] = conversion_homotopy * conversion_directions[j]
        
        # Derivative of the material balance, M @ dxL = dreacted - dM @ xL, 
        # which is only nonzero at stages j - 1 and j.
        dyV = dS * xL[j]
        dxL = np.zeros(xL.shape)
        dxL[j] = dreacted - dyV
        if j == 0: 
            start = 0
        else:
            start = j - 1
            dxL[start] = -neg_asplit[j] * dyV
        for i in range(start, last):
            dxL[i + 1] -= m[i] * dxL[i]
        dxL[last] /= b[last]
        for i in range(last - 1, -1, -1):
            dxL[i] = (dxL[i] - c[i] * dxL[i + 1]) / b[i]
        
        # Bulk flow rates
        dL = dxL.sum(axis=1)
        dV = (S * dxL).sum(axis=1)
        dV[j] += dyV.sum()
        
        # Liquid compositions
        dxLp = positive * dxL
        dLp = dxLp.sum(axis=1)
        dx = (dxLp - xp * np.expand_dims(dLp, -1)) / np.expand_dims(Lp, -1)
        
        # Temperatures, T = B / (log(Kb) - A)
        dlogKb = dLp / Lp - (alphap * dxL).sum(axis=1) / alphaLp
        dlogKb[j] -= dalphaLp / alphaLp[j]
        dT = dTdlogKb * dlogKb
        
        # Enthalpy flow rates
        dHV = dHVdT * dT + hV * dV
        dHL = dHLdT * dT + hL * dL
        
        # Mass flow rates
        dmV = (MW_S * dxL).sum(axis=1)
        dmV[j] += (MWs * dyV).sum()
        dmL = (
            mean_MW_L * dL 
            + L * ((MWp * dxL).sum(axis=1) - mean_MW_L * dLp) / Lp
        )
        
        # log(alpha) - alpha_intercept - alpha_slope * x, and
        # (extent - conversion_slopes @ (x - x_ref)) / bulk_feed
        jacobian[N_specifications:N_conversions, cj] = (-alpha_slope * dx).ravel()
        jacobian[N_conversions:, cj] = -(conversion_slopes * dx).sum(axis=1) / bulk_feed
        if cj >= N_conversions: jacobian[cj, cj] += 1. / bulk_feed
        elif cj >= N_specifications: jacobian[cj, cj] += 1.
        
        # The heat of reaction is a part of the enthalpy coming in
        dreaction_enthalpy = (dreacted * Hf).sum()
        for i in range(full_condenser, N_stages):
            var = specified_variables[i]
            value = specified_values[i]
            ri = i - full_condenser
            if var == 'Q':
                dH = dHV[i] + dHL[i]
                if i == j: dH += dreaction_enthalpy
                i0 = i - 1
                if i0 != -1: 
                    dH -= (1 - bottom_split[i0]) * dHL[i0]
                i1 = i + 1
                if i1 != N_stages: 
                    dH -= (1 - top_split[i1]) * dHV[i1]
                jacobian[ri, cj] = dH / H_magnitude
            elif var == 'T':
                jacobian[ri, cj] = -dT[i]
            elif var == 'B':
                jacobian[ri, cj] = (dV[i] - dL[i] * value) / bulk_feed
            elif var == 'W':
                jacobian[ri, cj] = (dmV[i] - dmL[i] * value) / feed_mass
            elif var == 'F':
                if specifications_by_weight:
                    jacobian[ri, cj] = -dmL[i] / feed_mass
                else:
                    jacobian[ri, cj] = -dL[i] / bulk_feed
            elif var == 'X':
                flow = (purity_basis * xL[i]).sum() + 1e-64
                residual = (purity_weights[i] * xL[i]).sum() / flow
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dxL[i]).sum() / flow
            elif var == 'Y':
                flow = (purity_basis * yV[i]).sum() + 1e-64
                residual = (purity_weights[i] * yV[i]).sum() / flow
                dyVi = S[i] * dxL[i] # yV = S * xL
                if i == j: dyVi = dyVi + dyV
                jacobian[ri, cj] = ((purity_weights[i] - residual * purity_basis) * dyVi).sum() / flow
            else:
                raise RuntimeError('unknown specification')
    return jacobian

# %% Equation-oriented tools

@jitdata
class JacobianData:
    dEdx: float64[:, :]
    dHdFtop: float64[:]
    dHdFbot: float64[:]
    dHdTtop: float
    dHdTbot: float
    split_top: float
    split_bot: float
    variable: str
    dSpecdFtop: float64[:] # Derivatives of the specification residual (if not 'Q')
    dSpecdFbot: float64[:]
    dSpecdT: float

@jitdata
class InterstageData:
    H: float
    mol: float64[:]
    split: float
    
@jitdata
class FeedData:
    H: float
    mol: float64[:]
    
@jitdata
class StageData:
    T: float
    top: InterstageData
    bottom: InterstageData
    feed: FeedData

# We can order the variables following standard convention.
# Variable order for reference stage j given n chemicals:
# [A] j-1 (previous stage), [B] j (reference stage), [C] j+1 (bottom stage) 
# For each A, B, and C:
# s_top_i, ... s_top_n, T, s_bottom_i, ... s_bottom_n.

@jitdata
class EquationIndex:
    H: int
    M: types.slice2_type
    E: types.slice2_type
    
    
@jitdata
class VariableIndex:
    Ftop: types.slice2_type
    Fbot: types.slice2_type
    T: int


@jitdata
class JacobianConstructor:
    equation_index: EquationIndex
    variable_index: VariableIndex
    
    def __init__(self, N_chemicals: int):
        N_plus_1 = N_chemicals + 1
        end = N_plus_1 + N_chemicals
        self.equation_index = EquationIndex(
            0,
            slice(1, N_plus_1),
            slice(N_plus_1, end),
        )
        self.variable_index = VariableIndex(
            slice(N_chemicals),
            slice(N_plus_1, end),
            N_chemicals,
        )
    
    def fill_A(self, 
            A: float64[:, :], 
            upper: JacobianData, 
            center: JacobianData
        ):
        variable = center.variable
        eq = self.equation_index
        var = self.variable_index
        if upper.split_bot != 0:
            split = upper.split_bot - 1
            if variable == 'Q':
                # Otherwise, zeros, energy balance is decoupled from top stage
                A[eq.H, var.Fbot] = split * upper.dHdFbot
                A[eq.H, var.T] = split * upper.dHdTbot
            np.fill_diagonal(A[eq.M, var.Fbot], split)
        else:
            if variable == 'Q':
                # Otherwise, zeros, energy balance is decoupled from top stage
                A[eq.H, var.Fbot] = -upper.dHdFbot 
                A[eq.H, var.T] = -upper.dHdTbot
            np.fill_diagonal(A[eq.M, var.Fbot], -1)
        
    def fill_B(self, 
            B: float64[:, :], 
            center: JacobianData
        ):
        variable = center.variable
        eq = self.equation_index
        var = self.variable_index
        if variable == 'Q':
            B[eq.H, var.Ftop] = center.dHdFtop
            B[eq.H, var.Fbot] = center.dHdFbot
            B[eq.H, var.T] = center.dHdTtop + center.dHdTbot
        else:
            B[eq.H, var.Ftop] = center.dSpecdFtop
            B[eq.H, var.Fbot] = center.dSpecdFbot
            B[eq.H, var.T] = center.dSpecdT
        np.fill_diagonal(B[eq.M, var.Ftop], 1)
        np.fill_diagonal(B[eq.M, var.Fbot], 1)
        B[eq.E] = center.dEdx
    
    def fill_C(self, 
            C: float64[:, :], 
            center: JacobianData, 
            lower: JacobianData
        ):
        variable = center.variable
        eq = self.equation_index
        var = self.variable_index
        if lower.split_top:
            split = lower.split_top - 1
            if variable == 'Q':
                # Otherwise, zeros, energy balance is decoupled from bottom stage
                C[eq.H, var.Ftop] = split * lower.dHdFtop
                C[eq.H, var.T] = split * lower.dHdTtop
            np.fill_diagonal(C[eq.M, var.Ftop], split)
        else:
            if variable == 'Q':
                # Otherwise, zeros, energy balance is decoupled from bottom stage
                C[eq.H, var.Ftop] = -lower.dHdFtop
                C[eq.H, var.T] = -lower.dHdTtop
            np.fill_diagonal(C[eq.M, var.Ftop], -1)


@njit(types.UniTuple(float64[:, :, :], 3)(types.List(JacobianData.class_type.instance_type, reflected=True), int16, int16, int16))
def jacobian_blocks(jacobian_data, N_stages, N_chemicals, N_variables):
    JC = JacobianConstructor(N_chemicals)
    A_blocks = np.zeros((N_stages-1, N_variables, N_variables))
    B_blocks = np.zeros((N_stages, N_variables, N_variables))
    C_blocks = np.zeros((N_stages-1, N_variables, N_variables))
    center = jacobian_data[0]
    lower = jacobian_data[1]
    JC.fill_B(B_blocks[0], center)
    JC.fill_C(C_blocks[0], center, lower)
    for i in range(1, N_stages-1):
        upper = center
        center = lower
        lower = jacobian_data[i + 1]
        JC.fill_A(A_blocks[i - 1], upper, center)
        JC.fill_B(B_blocks[i], center)
        JC.fill_C(C_blocks[i], center, lower)
    upper = center
    center = lower
    JC.fill_A(A_blocks[-1], upper, center)
    JC.fill_B(B_blocks[-1], center)
    return A_blocks, B_blocks, C_blocks


# %% Single phase, only partially supported in BioSTEAM (no active tests)

class SinglePhaseStage(Unit):
    _N_ins = 2
    _N_outs = 1
    _ins_size_is_fixed = False
    
    def _init(self, T=None, P=None, Q=None, phase=None):
        self.specify_variables(T, P, Q)
        self.T = T
        self.Q = Q
        self.P = P
        self.phase = phase
        
    def specify_variables(self, T=None, P=None, Q=None):
        if T is not None:
            self.specified_variable = 'T'
            for i in self.outs: i.T = T
        elif Q is not None:
            self.specified_variable = 'Q'
        else:
            self.specified_variable = 'Q'
            Q = 0
        self.T = T
        self.P = P
        self.Q = Q
        
    def _run(self):
        outlet = self.outs[0]
        outlet.mix_from(self.ins, energy_balance=False)
        if self.P is not None: outlet.P = self.P
        if self.phase is None: 
            outlet.phase = self.ins[0].phase
        else:
            outlet.phase = self.phase
        if self.specified_variable == 'Q':
            outlet.H = sum([i.H for i in self.ins], self.Q)
        else:
            outlet.T = self.T

    def _update_energy_coefficient(self, stream, coefficients):
        if self.specified_variable == 'Q':
            C = stream.C
            coefficients[self, 'T'] = -C
            return C * stream.T
        return 0
    
    def _create_bulk_balance_equations(self):
        fresh_inlets, process_inlets, equations = self._begin_bulk_equations()
        outlet = self.outs[0]
        coeff = {(outlet, 'F_mol'): 1}
        for i in process_inlets: coeff[i, 'F_mol'] = -1
        return [(coeff, sum([i.F_mol for i in fresh_inlets]))]
    
    def _create_energy_balance_equations(self):
        if self.specified_variable == 'Q':
            fresh_inlets, process_inlets, equations = self._begin_energy_equations()
            outlet = self.outs[0]
            C = outlet.C
            coeff = {(self, 'T'): C,
                     (outlet, 'F_mol'): outlet.h}
            Q = self.Q + outlet.T * C + sum([i.H for i in fresh_inlets])
            for i in process_inlets: 
                coeff[i, 'F_mol'] = -i.h
                Q -= i._update_energy_coefficient(coeff)
            return [(coeff, Q)]
        else:
            return []
        
    def _create_material_balance_equations(self, composition_sensitive):
        outlet = self.outs[0]
        fresh_inlets, process_inlets, equations = self._begin_material_equations(composition_sensitive)
        ones = np.ones(self.chemicals.size)
        minus_ones = -ones
        zeros = np.zeros(self.chemicals.size)
        
        # Overall flows
        eq_overall = {outlet: ones}
        for i in process_inlets: 
            if i in eq_overall:
                del eq_overall[i]
            else:
                eq_overall[i] = minus_ones
        equations.append(
            (eq_overall, sum([i.mol for i in fresh_inlets], zeros))
        )
        return equations

    def _update_variable(self, variable, value):
        self.outs[0].T = value
        
    def get_output_phenomena_variables(self, phenomena):
        if phenomena == 'material':
            return ('flows',) if self._get_independent_streams() else ()
        elif phenomena == 'energy':
            return ('T',) if self.specified_variable == 'Q' else ()
        elif phenomena == 'nonlinearities':
            return ()
        else:
            raise ValueError(f'invalid phenomena {phenomena!r}')
        
    def _update_nonlinearities(self): pass
    
    @property
    def equation_node_names(self): 
        return (
            'overall_material_balance_node', 
            'energy_balance_node',
        )
    
    def initialize_overall_material_balance_node(self):
        self.overall_material_balance_node.set_equations(
            outputs=[i.F_node for i in self.outs],
            inputs=[j for i in self.ins if (j:=i.F_node)],
        )
        
    def initialize_energy_balance_node(self):
        if self.specified_variable == 'Q':
            self.energy_balance_node.set_equations(
                inputs=(
                    self.T_node, 
                    *[i.T_node for i in (*self.ins, *self.outs)],
                    *[i.F_node for i in (*self.ins, *self.outs)],
                    *[j for i in self.ins if (j:=i.E_node)]
                ),
                outputs=[j for i in self.outs if (j:=i.E_node)],
            )
        else:
            self.energy_balance_node.set_equations(
                inputs=[i.F_node for i in (*self.ins, *self.outs)],
            )
    
    @property
    def T_node(self):
        if hasattr(self, '_T_node'): return self._T_node
        self._T_node = var = VariableNode(f"{self.node_tag}.T", lambda: self.T)
        return var 
        
    @property
    def E_node(self):
        if self.specified_variable == 'Q':
            return None
        else:
            return self.T_node
    

class ReactivePhaseStage(bst.Unit): # Does not include VLE
    _N_outs = _N_ins = 1
    _ins_size_is_fixed = False
    conversion_homotopy = 1. # Fraction of the reaction rate in phenomena-based iterations of a system; the rest is the hot start conversion.
    hot_start_conversion = 0. # Conversion in the sequential run of a system.
    
    @property
    def equation_node_names(self): 
        return (
            'overall_material_balance_node', 
            'reaction_phenomenode',
            'energy_balance_node',
        )
    
    def _init(self, reaction, T=None, P=None, Q=None, phase=None):
        self.specify_variables(T, P, Q)
        self.reaction = reaction
        self.phase = phase
        self.conversion = SparseVector.from_size(self.chemicals.size)
        
    def specify_variables(self, T=None, P=None, Q=None):
        if T is not None:
            self.specified_variable = 'T'
            for i in self.outs: i.T = T
        elif Q is not None:
            self.specified_variable = 'Q'
        else:
            self.specified_variable = 'Q'
            Q = 0
        self.T = T
        self.P = P
        self.Q = Q
        
    def _run(self):
        feed = self.ins[0]
        outlet, = self.outs
        outlet.copy_like(feed)
        if self.P is not None: outlet.P = self.P
        if self.phase is not None: outlet.phase = self.phase
        if self.T is None: 
            self.reaction.adiabatic_reaction(outlet, Q=self.Q)
        else:
            self.reaction(outlet)
            outlet.T = self.T
        self.conversion[:] = outlet.mol - feed.mol
        
    def _create_material_balance_equations(self, composition_sensitive=False):
        product, = self.outs
        n = self.chemicals.size
        ones = np.ones(n)
        minus_ones = -ones
        fresh_inlets, process_inlets, equations = self._begin_material_equations(composition_sensitive)
        # Overall flows
        eq_overall = {}
        predetermined_flow = SparseVector.from_dict(sum_sparse_vectors([i.mol for i in fresh_inlets]), size=n)
        rhs = predetermined_flow + self.conversion
        eq_overall[product] = ones
        for i in process_inlets: eq_overall[i] = minus_ones
        equations.append(
            (eq_overall, rhs)
        )
        return equations
    
    def _update_variable(self, variable, value):
        self.outs[0].T = value
    
    def _update_energy_coefficient(self, stream, coefficients):
        if self.specified_variable == 'Q':
            C = stream.C
            coefficients[self, 'T'] = -C
            return C * stream.T
        return 0
    
    def _create_bulk_balance_equations(self):
        fresh_inlets, process_inlets, equations = self._begin_bulk_equations()
        outlet = self.outs[0]
        coeff = {(outlet, 'F_mol'): 1}
        for i in process_inlets: coeff[i, 'F_mol'] = -1
        return [(coeff, self.conversion.sum() + sum([i.F_mol for i in fresh_inlets]))]
    
    def _create_energy_balance_equations(self):
        if self.specified_variable == 'Q':
            fresh_inlets, process_inlets, equations = self._begin_energy_equations()
            outlet = self.outs[0]
            C = outlet.C
            coeff = {(self, 'T'): C,
                     (outlet, 'F_mol'): outlet.h + outlet.hf}
            Q = self.Q + C * outlet.T + sum([i.H + i.Hf for i in fresh_inlets])
            for i in process_inlets: 
                coeff[i, 'F_mol'] = -i.h - i.hf
                Q -= i._update_energy_coefficient(coeff)
            return [(coeff, Q)]
        else:
            return []
    
    def _get_phenomena_tear_parameters(self):
        parameters = super()._get_phenomena_tear_parameters()
        parameters = np.append(parameters, self.conversion)
        return parameters
    
    def _set_phenomena_tear_parameters(self, parameters):
        N = len(self.conversion)
        self.conversion[:] = parameters[-N:]
        parameters = parameters[:-N]
        super()._set_phenomena_tear_parameters(parameters)
    
    def _get_phenomena_variable(self, name):
        if name == 'conversion': return self.conversion.to_array()
        return super()._get_phenomena_variable(name)
    
    def _set_phenomena_variable(self, name, value):
        if name == 'conversion':
            self.conversion[:] = value
        else:
            super()._set_phenomena_variable(name, value)
    
    def _update_nonlinearities(self):
        f = PhasePartition.conversion_relaxation_factor
        old = self.conversion
        h = self.conversion_homotopy
        new = h * self.reaction.conversion(self.ins[0]) + (1. - h) * self.hot_start_conversion
        self.conversion[:] = f * old + (1 - f) * new
    
    def initialize_reaction_phenomenode(self):
        self.reaction_phenomenode.set_equations(
            inputs=[j for i in self.ins if (j:=i.F_node)],
            outputs=[self.R_node],
        )
    
    def initialize_overall_material_balance_node(self):
        self.overall_material_balance_node.set_equations(
            inputs=[j for i in self.ins if (j:=i.F_node)] + [self.R_node],
            outputs=[i.F_node for i in self.outs],
        )
            
    def initialize_energy_balance_node(self):
        if self.specified_variable == 'Q':
            self.energy_balance_node.set_equations(
                inputs=(
                    self.T_node, 
                    *[i.T_node for i in (*self.ins, *self.outs)],
                    *[i.F_node for i in (*self.ins, *self.outs)],
                    *[j for i in self.ins if (j:=i.E_node)]
                ),
                outputs=[j for i in self.outs if (j:=i.E_node)],
            )
        else:
            self.energy_balance_node.set_equations(
                inputs=[i.F_node for i in (*self.ins, *self.outs)],
            )
    
    @property
    def R_node(self):
        if hasattr(self, '_R_node'): return self._R_node
        self._R_node = var = VariableNode(f"{self.node_tag}.R", lambda: np.array(self.conversion, float))
        return var 
    
    @property
    def T_node(self):
        if hasattr(self, '_T_node'): return self._T_node
        if self.T is None: 
            var = VariableNode(f"{self.node_tag}.T", lambda: self.T)
        else:
            var = None
        self._T_node = var
        return var 
    
    def get_E_node(self, stream):
        if self.specified_variable == 'Q':
            return self.E_node
        else:
            return None


# %% Two phases (fully supported in BioSTEAM)

class StageEquilibrium(Unit):
    _N_ins = 0
    _N_outs = 2
    _ins_size_is_fixed = False
    _outs_size_is_fixed = False
    auxiliary_unit_names = ('partition', 'mixer', 'splitters')
    
    def __init__(self, ID='', ins=None, outs=(), thermo=None, *, 
            phases, partition_data=None, top_split=0, bottom_split=0,
            top_chemical=None, reaction=None, vlle=False, **specifications
        ):
        self._N_outs = 2 + int(top_split) + int(bottom_split)
        self.phases = phases
        self._vlle = vlle
        Unit.__init__(self, ID, ins, outs, thermo)
        mixer = self.auxiliary(
            'mixer', bst.Mixer, ins=self.ins, 
        )
        mixer.outs[0].phases = phases
        partition = self.auxiliary(
            'partition', PhasePartition, ins=mixer-0, phases=phases,
            partition_data=partition_data, top_chemical=top_chemical,
            outs=(
                None if top_split else self.outs[0],
                None if bottom_split else self.outs[1],
            ),
            vlle=vlle
        )
        self.reaction = reaction
        self.top_split = top_split
        self.bottom_split = bottom_split
        self.splitters = []
        if top_split:
            self.auxiliary(
                'splitters', bst.Splitter, 
                partition-0, [self.outs[2], self.outs[0]],
                split=top_split,
            )
        if bottom_split:
            self.auxiliary(
                'splitters', bst.Splitter, 
                partition-1, [self.outs[-1], self.outs[1]],
                split=bottom_split, 
            )
        self.specify_variables(**specifications)
    
    def _update_auxiliaries(self):
        for i in self.splitters: i.ins[0].mix_from(i.outs, energy_balance=False)
        self.mixer.outs[0].mix_from(self.ins, energy_balance=False)
    
    # %% Streams
    
    @property
    def extract(self):
        return self.outs[0]
    @property
    def raffinate(self):
        return self.outs[1]
    @property
    def extract_side_draw(self):
        if self.top_split: return self.outs[2]
    @property
    def raffinate_side_draw(self):
        if self.bottom_split: return self.outs[-1]
    
    @property
    def vapor(self):
        return self.outs[0]
    @property
    def liquid(self):
        return self.outs[1]
    @property
    def vapor_side_draw(self):
        if self.top_split: return self.outs[2]
    @property
    def liquid_side_draw(self):
        if self.bottom_split: return self.outs[-1]
        
    @property
    def top(self):
        return self.outs[0]
    @property
    def bottom(self):
        return self.outs[1]
    @property
    def top_side_draw(self):
        if self.top_split: return self.outs[2]
    @property
    def bottom_side_draw(self):
        if self.bottom_split: return self.outs[-1]
    
    def add_feed(self, stream):
        self.ins.append(stream)
        self.mixer.ins.append(
            self.auxlet(
                stream
            )
        )
    
    # %% Variables and specifications
    
    @property
    def specified_variable(self):
        return self.partition.specified_variable
    @specified_variable.setter
    def specified_variable(self, specified_variable):
        self.partition.specified_variable = specified_variable
    
    @property
    def wt(self):
        return self.partition.wt
    @wt.setter
    def wt(self, wt):
        self.partition.wt = wt
    
    @property
    def Q(self):
        return self.partition.Q
    @Q.setter
    def Q(self, Q):
        self.partition.Q = Q
    
    @property
    def B(self):
        return self.partition.B
    @B.setter
    def B(self, B):
        self.partition.B = B
    
    @property
    def W(self):
        return self.partition.W
    @W.setter
    def W(self, W):
        self.partition.W = W
    
    @property
    def F(self):
        return self.partition.F
    @F.setter
    def F(self, F):
        self.partition.F = F
    
    @property
    def X(self):
        return self.partition.X
    @X.setter
    def X(self, X):
        self.partition.X = X
    
    @property
    def Y(self):
        return self.partition.Y
    @Y.setter
    def Y(self, Y):
        self.partition.Y = Y
    
    @property
    def T(self):
        return self.partition.T
    @T.setter
    def T(self, T):
        self.partition.T = T
        for i in self.partition.outs: i.T = T
    
    @property
    def P(self):
        return self.partition.P
    @P.setter
    def P(self, P):
        self.partition.P = P
        for i in self.partition.outs: i.P = P
    
    @property
    def K(self):
        return self.partition.K
    @K.setter
    def K(self, K):
        self.partition.K = K
    
    @property
    def x(self):
        return self.partition.x
    @x.setter
    def x(self, x):
        self.partition.x = x
        
    @property
    def y(self):
        return self.partition.y
    @y.setter
    def y(self, y):
        self.partition.y = y
    
    @property
    def reaction(self):
        return self.partition.reaction
    @reaction.setter
    def reaction(self, reaction):
        self.partition.reaction = reaction
        
    def specify_variables(self, *, wt=None, **specifications):
        partition = self.partition
        partition.Q = partition.B = partition.T = partition.F = partition.P = None
        partition.X = partition.Y = partition.purity_IDs = None
        specified_variable = None
        P_specified = False
        partition.wt = wt
        for name, value in specifications.items():
            if value is None: return
            if name in ('Q', 'Duty'):
                specified_variable = 'Q'
                partition.Q = value
            elif name == 'Reflux':
                if wt: 
                    partition.W = inf if value == 0 else 1 / value
                    specified_variable = 'W'
                else:
                    partition.B = inf if value == 0 else 1 / value
                    specified_variable = 'B'
            elif name in ('B', 'Boilup'):
                if wt: 
                    partition.W = partition.B = value
                    specified_variable = 'W'
                else:
                    partition.B = value
                    specified_variable = 'B'
            elif name in ('T', 'Temperature'):
                partition.T = value
                for i in partition.outs: i.T = value
                for i in self.outs: i.T = value
                specified_variable = 'T'
            elif name in ('F', 'Flow'):
                partition.F = value
                specified_variable = 'F'
            elif name in ('X', 'Bottoms purity', 'Bottom purity', 'Y', 'Top purity'):
                # Fraction of the given chemicals in the bottom (X) or top (Y) phase
                IDs, fraction = value
                partition.purity_IDs = (IDs,) if isinstance(IDs, str) else tuple(IDs)
                if name in ('Y', 'Top purity'):
                    partition.Y = fraction
                    specified_variable = 'Y'
                else:
                    partition.X = fraction
                    specified_variable = 'X'
            elif name in ('P', 'Pressure'):
                partition.P = value
                P_specified = True
            else:
                raise RuntimeError(f"specification '{name}' not implemented for stage")
        N_specs = len(specifications)
        if N_specs == 0:
            specified_variable = 'Q'
            self.P = 101325
            self.Q = 0
        elif N_specs == 1:
            if specified_variable is None:
                specified_variable = 'Q'
                self.Q = 0
            else:
                self.P = 101325
        elif N_specs == 2:
            if not P_specified: raise ValueError('can only specify one of Q, T, F, B, X, Y; 2 specified')
        elif N_specs > 2:
            raise ValueError('cannot specify over 2 variables')
        self.specified_variable = specified_variable
    
    # %% Modular simulation
    
    def _run(self):
        if self.specified_variable == 'T':
            mix = self.mixer.outs[0]
            mix.phase = 'l'
            mix.mol = sum([i.mol for i in self.ins])
            mix.T = self.T
        else:
            self.mixer._run()
        self.partition._run()
        for i in self.splitters: i._run()
        self._update_separation_factors()
        
    def _update_separation_factors(self, f=None):
        IDs = self.partition.IDs
        if self.B == inf:
            self.S = np.ones(len(IDs)) * inf
        elif self.B == 0: 
            self.S = np.zeros(len(IDs))
        else:
            K = self.K
            B = self.B
            S = K * B
            if f is None: f = self.partition.S_relaxation_factor
            if f == 0:
                self.S = S
            else:
                self.S = np.exp((1 - f) * np.log(S) + f * np.log(self.S)) if f else S
    
    # %% Equation-oriented simulation
    
    def _stage_data(self, x, H_feed, mol_feed, H_magnitude, H_model):
        IDs = self.partition.IDs
        P = self.P
        phase_top, phase_bot = self.phases
        N_chemicals = len(IDs)
        mol_top = x[:N_chemicals]
        T = x[N_chemicals]
        mol_bot = x[-N_chemicals:]
        Htop = H_model(phase_top, mol_top, T, P) / H_magnitude
        Hbot = H_model(phase_bot, mol_bot, T, P) / H_magnitude
        # The duty adds to the enthalpy of the feed, so that it is scaled 
        # like all other enthalpies in the energy balance
        if self.specified_variable == 'Q': H_feed = H_feed + self.Q
        return StageData(
            T=T,
            top=InterstageData(Htop, mol_top, self.top_split),
            bottom=InterstageData(Hbot, mol_bot, self.bottom_split),
            feed=FeedData(H_feed / H_magnitude, mol_feed),
        )
    
    def _jacobian_data(self, x, H_magnitude, mixture, tC_model, bC_model, tmol, bmol):
        IDs = self.partition.IDs
        chemicals = self.chemicals[IDs]
        P = self.P
        phase_top, phase_bot = self.phases
        N_chemicals = len(IDs)
        mol_top = x[:N_chemicals]
        T = x[N_chemicals]
        mol_bot = x[-N_chemicals:]
        # dEdx = jacobian(self._equilibrium_residuals_vectorized, x).df
        dEdx = approx_derivative(self._equilibrium_residuals_vectorized, x)
        htop = np.array([i.H(phase_top, T, P) for i in chemicals]) 
        hbot = np.array([i.H(phase_bot, T, P) for i in chemicals])
        if hasattr(mixture, 'active_eos'):
            try:
                mixture.active_eos[phase_top] = mixture.eos_args(phase_top, mol_top, T, P)
                mixture.active_eos[phase_bot] = mixture.eos_args(phase_bot, mol_bot, T, P)
                Ctop = mixture.Cn(phase_top, mol_top, T, P) / H_magnitude
                Cbot = mixture.Cn(phase_bot, mol_bot, T, P) / H_magnitude
                htop += mixture.dh_dep_dzs(phase_top, mol_top, T, P)
                hbot += mixture.dh_dep_dzs(phase_bot, mol_bot, T, P)
            finally:
                mixture.active_eos.clear()
        elif hasattr(mixture, 'dh_dep_dzs'):
            Ctop = mixture.Cn(phase_top, mol_top, T, P) / H_magnitude
            Cbot = mixture.Cn(phase_bot, mol_bot, T, P) / H_magnitude
            htop += mixture.dh_dep_dzs(phase_top, mol_top, T, P)
            hbot += mixture.dh_dep_dzs(phase_bot, mol_bot, T, P)
        elif mixture.include_excess_energies:
            htop += np.array([i.H_excess(phase_top, T, P) for i in chemicals]) 
            hbot += np.array([i.H_excess(phase_bot, T, P) for i in chemicals])
            Ctop = mixture.Cn(phase_top, mol_top, T, P) / H_magnitude
            Cbot = mixture.Cn(phase_bot, mol_bot, T, P) / H_magnitude
        else:
            Ctop = mixture.Cn(phase_top, mol_top, T, P) / H_magnitude
            Cbot = mixture.Cn(phase_bot, mol_bot, T, P) / H_magnitude
        htop /= H_magnitude
        hbot /= H_magnitude
        # Derivatives of the specification residual (see `_energy_balance_residual`)
        variable = self.specified_variable
        dSpecdFtop = np.zeros(N_chemicals)
        dSpecdFbot = np.zeros(N_chemicals)
        dSpecdT = 0.
        if variable == 'T':
            dSpecdT = -1.
        elif variable == 'B':
            dSpecdFtop[:] = 1.
            dSpecdFbot[:] = -self.B
        elif variable == 'W':
            MW = np.array([i.MW for i in chemicals])
            dSpecdFtop[:] = MW
            dSpecdFbot[:] = -self.W * MW
        elif variable == 'F':
            if self.wt:
                dSpecdFbot[:] = -np.array([i.MW for i in chemicals])
            else:
                dSpecdFbot[:] = -1.
        JD = JacobianData(
            dEdx=dEdx,
            dHdFtop=htop,
            dHdFbot=hbot,
            dHdTtop=Ctop + tC_model(phase_top, tmol, T, P),
            dHdTbot=Cbot + bC_model(phase_bot, bmol, T, P),
            split_top=self.top_split,
            split_bot=self.bottom_split,
            variable=variable,
            dSpecdFtop=dSpecdFtop,
            dSpecdFbot=dSpecdFbot,
            dSpecdT=dSpecdT,
        )
        return JD
    
    @property
    def K_model(self):
        return self.partition.K_model
    
    @property
    def _equilibrium_residuals_vectorized(self):
        try:
            return self._vectorized_equilibrium_residuals
        except:
            K_model = self.K_model
            P = self.P
            def residuals(x):
                N_chemicals = (x.size - 1) // 2
                mol_top = x[:N_chemicals]
                mol_bottom = x[-N_chemicals:]
                T = x[N_chemicals]
                bulk_top = mol_top.sum()
                bulk_bottom = mol_bottom.sum()
                if bulk_top and bulk_bottom:
                    y = mol_top / bulk_top
                    x = mol_bottom / bulk_bottom
                    K = K_model(y, x, T, P)
                    eq_mol_top = K * mol_bottom * bulk_top / bulk_bottom
                    error = eq_mol_top - mol_top
                elif self.B == 0 or bulk_top:
                    error = -mol_top
                else:
                    error = mol_bottom
                return 0.1 * error
            self._vectorized_equilibrium_residuals = lambda x: np.apply_along_axis(residuals, axis=0, arr=x)
            return self._vectorized_equilibrium_residuals
    
    def _equilibrium_residuals(self, center):
        T = center.T
        mol_top = center.top.mol
        mol_bottom = center.bottom.mol
        bulk_top = mol_top.sum()
        bulk_bottom = mol_bottom.sum()
        if bulk_top and bulk_bottom:
            y = mol_top / bulk_top
            x = mol_bottom / bulk_bottom
            if self._vlle:
                K = self.partition._K_vlle(y, x, T, self.P)
            else:
                K = self.K_model(y, x, T, self.P)
            eq_mol_top = K * mol_bottom * bulk_top / bulk_bottom
            error = eq_mol_top - mol_top
        elif self.B == 0 or bulk_top:
            error = -mol_top
        else:
            error = mol_bottom
        return 0.1 * error
    
    def _material_balance_residuals(self, upper, center, lower):
        mol_out = center.top.mol + center.bottom.mol
        mol_in = center.feed.mol.copy()
        inlets = []
        if upper: inlets.append(upper.bottom)
        if lower: inlets.append(lower.top)
        for inlet in inlets:
            if inlet.split:
                mol_in += (1 - inlet.split) * inlet.mol
            else:
                mol_in += inlet.mol
        return mol_out - mol_in
    
    def _energy_balance_residual(self, upper, center, lower, MW):
        var = self.specified_variable
        if var == 'Q':
            H_out = (center.top.H + center.bottom.H) 
            H_in = center.feed.H
            inlets = []
            if upper: inlets.append(upper.bottom)
            if lower: inlets.append(lower.top)
            for i in inlets:
                H_in += (1 - i.split) * i.H
            return H_out - H_in # The duty is in the enthalpy of the feed
        elif var == 'T':
            return self.T - center.T
        elif var == 'B':
            return center.top.mol.sum() - center.bottom.mol.sum() * self.B
        elif var == 'W':
            return (center.top.mol * MW).sum() - (center.bottom.mol * MW).sum() * self.W
        elif var == 'F':
            if self.wt:
                F = (center.bottom.mol * MW).sum()
                return self.F * self._bulk_feed_wt - F
            else:
                F = center.bottom.mol.sum()
                return self.F * self._bulk_feed - F
        elif var == 'X' or var == 'Y':
            # Specified chemicals in the phase minus the specified fraction of the phase
            partition = self.partition
            IDs = partition.IDs
            mol = center.bottom.mol if var == 'X' else center.top.mol
            if self.wt: mol = mol * MW
            return mol[[IDs.index(i) for i in partition.purity_IDs if i in IDs]].sum() - getattr(self, var) * mol.sum()
        else:
            raise RuntimeError('unknown specification')
    
    def _get_point(self, x=None):
        IDs = self.partition.IDs
        N_chemicals = len(IDs)
        if x is None:
            x = np.zeros(N_chemicals * 2 + 1)
        top, bottom = self.partition.outs
        x[:N_chemicals] = top.imol[IDs]
        x[N_chemicals] = self.T
        x[-N_chemicals:] = bottom.imol[IDs]
        return x
    
    def _set_point(self, x):
        index = self._eq_index
        N_chemicals = self._N_chemicals
        top, bottom = self.partition.outs
        top.mol[index] = mol_top = x[:N_chemicals]
        if self.specified_variable != 'T':
            self.T = x[N_chemicals]
        bottom.mol[index] = mol_bot = x[-N_chemicals:]
        if self.specified_variable not in 'BW':
            bulk_bot = mol_bot.sum()
            if bulk_bot:
                self.B = mol_top.sum() / bulk_bot
            else:
                self.B = float('inf')
        mask = mol_bot == 0
        if mask.any():
            mol_bot = mol_bot.copy()
            mol_bot[mask] = 1e-32
        self.S = mol_top / mol_bot
        if self.B == 0: 
            self.K = np.zeros(N_chemicals)
        else:
            self.K = self.S / self.B
        for i in self.splitters: i._run()

    # %% Phenomena-based simulation
    
    @property
    def composition_sensitive(self):
        return self.phases == ('L', 'l')
    
    def _update_energy_coefficient(self, stream, coefficients):
        if self.specified_variable == 'Q' and self.phases == ('L', 'l'):
            C = stream.C
            coefficients[self, 'T'] = -C
            H_ref = C * self.T
        else:
            H_ref = 0
        return H_ref
    
    def _create_energy_balance_equations(self):
        if self.specified_variable != 'Q': return []
        fresh_inlets, process_inlets, equations = self._begin_energy_equations()
        if self.reaction: # Enthalpies include the heat of formation
            Q = self.Q + sum([i.H + i.Hf for i in fresh_inlets])
            coeff = {(i, 'F_mol'): i.h + i.hf for i in self.outs}
        else:
            Q = self.Q + sum([i.H for i in fresh_inlets])
            coeff = {(i, 'F_mol'): i.h for i in self.outs}
        if self.phases == ('L', 'l'):
            coeff[self, 'T'] = C = sum([i.C for i in self.outs])
            Q += C * self.T
        for i in process_inlets: 
            if i.isempty(): continue
            if self.reaction:
                coeff[i, 'F_mol'] = -i.h - i.hf
            else:
                coeff[i, 'F_mol'] = -i.h
            Q -= i._update_energy_coefficient(coeff)
        return [(coeff, Q)]
    
    def _create_bulk_balance_equations(self):
        top_split = self.top_split
        bottom_split = self.bottom_split
        fresh_inlets, process_inlets, equations = self._begin_bulk_equations()
        top, bottom, *_ = self.outs
        top_side_draw = self.top_side_draw
        bottom_side_draw = self.bottom_side_draw

        # # Overall flows
        eq_overall = {}
        reaction = self.reaction
        if reaction: # Reactive liquid
            # As in the material balance, the chemicals consumed react in 
            # proportion to the flow of the liquid:
            # outs - ins + consumed / liquid * liquid outs = fresh + produced
            conversion = self.partition.conversion
            liquid = self.partition.outs[1].mol.to_array()
            predetermined_flow = sum([i.F_mol for i in fresh_inlets])
            rhs = predetermined_flow + conversion[conversion > 0].sum()
            for i in self.outs: eq_overall[i, 'F_mol'] = 1
            liquid_coefficient = 1 - conversion[conversion < 0].sum() / liquid.sum()
            eq_overall[bottom, 'F_mol'] = liquid_coefficient
            if bottom_side_draw: eq_overall[bottom_side_draw, 'F_mol'] = liquid_coefficient
            for i in process_inlets: eq_overall[i, 'F_mol'] = -1
            equations.append(
                (eq_overall, rhs)
            )
        else:
            for i in self.outs: eq_overall[i, 'F_mol'] = 1
            for i in process_inlets:
                if i in eq_overall: del eq_overall[i, 'F_mol']
                else: eq_overall[i, 'F_mol'] = -1
            equations.append(
                (eq_overall, sum([i.F_mol for i in fresh_inlets]))
            )
        if self.specified_variable != 'Q' or self.phases == ('L', 'l'):
            eq_outs = {}
            # The phase ratio is by chemicals in equilibrium; chemicals 
            # that are not in equilibrium stay in their phase
            partition = self.partition
            IDs = partition.IDs
            B = self.B
            top_flow = partition.outs[0].F_mol
            bottom_flow = partition.outs[1].F_mol
            if IDs:
                top_equilibrium = partition.outs[0].imol[IDs].sum()
                bottom_equilibrium = partition.outs[1].imol[IDs].sum()
                equilibrium = top_equilibrium + bottom_equilibrium
                top_flow -= top_equilibrium
                bottom_flow -= bottom_equilibrium
                if B == inf:
                    top_flow += equilibrium
                elif equilibrium:
                    top_flow += B * equilibrium / (1 + B)
                    bottom_flow += equilibrium / (1 + B)
                else: # Without flow, only the ratio is known
                    top_flow += B
                    bottom_flow += 1
            # Top to bottom flow: top * bottom_flow = bottom * top_flow
            if top_split == 1:
                if bottom_split == 1:
                    eq_outs[top_side_draw, 'F_mol'] = -bottom_flow
                    eq_outs[bottom_side_draw, 'F_mol'] = top_flow
                else:
                    eq_outs[top_side_draw, 'F_mol'] = (bottom_split - 1) * bottom_flow
                    eq_outs[bottom, 'F_mol'] = top_flow
            elif bottom_split == 1:
                eq_outs[top, 'F_mol'] = -bottom_flow
                eq_outs[bottom_side_draw, 'F_mol'] = top_flow * (1 - top_split) 
            else:
                eq_outs[top, 'F_mol'] = (bottom_split - 1) * bottom_flow
                eq_outs[bottom, 'F_mol'] = top_flow * (1 - top_split) 
            equations.append(
                (eq_outs, 0)
            )
            # Top split flows
            if top_side_draw:
                if top_split == 1:
                    eq_top_split = {
                        (top, 'F_mol'): 1,
                    }
                else:
                    eq_top_split = {
                        (top_side_draw, 'F_mol'): 1,
                        (top, 'F_mol'): -top_split / (1 - top_split),
                    }
                equations.append(
                    (eq_top_split, 0)
                )
            # Bottom split flows
            if bottom_side_draw:
                if bottom_split == 1:
                    eq_bottom_split = {
                        (bottom, 'F_mol'): 1,
                    }
                else:
                    eq_bottom_split = {
                        (bottom_side_draw, 'F_mol'): 1,
                        (bottom, 'F_mol'): -bottom_split / (1 - bottom_split),
                    }
                equations.append(
                    (eq_bottom_split, 0)
                )
        return equations
    
    def _create_material_balance_equations(self, composition_sensitive):
        self._update_separation_factors()
        partition = self.partition
        chemicals = self.chemicals
        pIDs = partition.IDs
        IDs = chemicals.IDs
        if pIDs != IDs:
            S = np.ones(chemicals.size)
            index = [IDs.index(i) for i in pIDs]
            for i, j in zip(index, self.S): S[i] = j
            pIDs = set(pIDs)
            data = self.partition.partition_data
            if data:
                top = data.get('extract_chemicals') or data.get('top_chemicals', ())
                bottom = data.get('raffinate_chemicals') or data.get('bottom_chemicals', ())
                for i in top: S[chemicals.index(i)] = inf
                for i in bottom: S[chemicals.index(i)] = 0
                pIDs.update(top)
                pIDs.update(bottom)
            for index, ID in enumerate(IDs):
                if ID in pIDs: continue
                top = partition.outs[0].mol[index]
                bottom = partition.outs[1].mol[index]
                if top:
                    if bottom:
                        S[index] =  top / bottom
                    else:
                        S[index] =  inf
                else:
                    S[index] =  0
        else:
            S = self.S.copy()
        top_split = self.top_split
        bottom_split = self.bottom_split
        fresh_inlets, process_inlets, equations = self._begin_material_equations(composition_sensitive)
        top, bottom, *_ = self.outs
        top_side_draw = self.top_side_draw
        bottom_side_draw = self.bottom_side_draw
        N = self.chemicals.size
        ones = np.ones(N)
        minus_ones = -ones
        zeros = np.zeros(N)
        
        # # Overall flows
        eq_overall = {}
        reaction = self.reaction
        if reaction: # Reactive liquid
            # Each chemical consumed reacts in proportion to its flow in the 
            # liquid, so that its flow cannot become negative (linearization 
            # of the sinks of always-positive variables; Patankar, S. V. 
            # Numerical Heat Transfer and Fluid Flow; Hemisphere, 1980). 
            # Chemicals produced are sources:
            # outs - ins + consumed / liquid * liquid outs = fresh + produced
            conversion = self.partition.conversion
            liquid = self.partition.outs[1].mol.to_array()
            consumed = conversion < 0
            liquid_coefficients = ones.copy()
            liquid_coefficients[consumed] -= conversion[consumed] / liquid[consumed]
            predetermined_flow = SparseVector.from_dict(sum_sparse_vectors([i.mol for i in fresh_inlets]), size=N)
            rhs = predetermined_flow + np.maximum(conversion, 0.)
            for i in self.outs: eq_overall[i] = ones
            eq_overall[bottom] = liquid_coefficients
            if bottom_side_draw: eq_overall[bottom_side_draw] = liquid_coefficients
            for i in process_inlets: eq_overall[i] = minus_ones
            equations.append(
                (eq_overall, rhs)
            )
        else:
            for i in self.outs: eq_overall[i] = ones
            for i in process_inlets:
                if i in eq_overall: del eq_overall[i]
                else: eq_overall[i] = minus_ones
            equations.append(
                (eq_overall, sum([i.mol for i in fresh_inlets], zeros))
            )
        
        # Top to bottom flows
        eq_outs = {}
        infmask = ~np.isfinite(S)
        S[infmask] = 1
        if top_split == 1:
            if bottom_split == 1:
                eq_outs[top_side_draw] = -ones
                eq_outs[bottom_side_draw] = S
            else:
                eq_outs[top_side_draw] = -ones * (1 - bottom_split)
                eq_outs[bottom] = S
        elif bottom_split == 1:
            eq_outs[top] = coef = -ones
            eq_outs[bottom_side_draw] = S * (1 - top_split) 
            coef[infmask] = 0
        else:
            eq_outs[top] = coef = -ones * (1 - bottom_split)
            eq_outs[bottom] = S * (1 - top_split) 
            coef[infmask] = 0
        equations.append(
            (eq_outs, zeros)
        )
        # Top split flows
        if top_side_draw:
            if top_split == 1:
                eq_top_split = {
                    top: ones,
                }
            else:
                eq_top_split = {
                    top_side_draw: ones,
                    top: -top_split / (1 - top_split),
                }
            equations.append(
                (eq_top_split, zeros)
            )
        # Bottom split flows
        if bottom_side_draw:
            if bottom_split == 1:
                eq_bottom_split = {
                    bottom: ones,
                }
            else:
                eq_bottom_split = {
                    bottom_side_draw: ones,
                    bottom: -bottom_split / (1 - bottom_split),
                }
            equations.append(
                (eq_bottom_split, zeros)
            )
        return equations
    
    def _reset_bulk_variable(self):
        self._update_auxiliaries()
        if self.specified_variable != 'B' and self.phases != ('L', 'l'):
            partition = self.partition
            top, bottom = self.partition.outs
            IDs = partition.IDs
            F_mol_top = top.imol[IDs].sum()
            F_mol_bottom = bottom.imol[IDs].sum()
            if F_mol_bottom:
                partition._update_B(F_mol_top / F_mol_bottom)
            elif F_mol_top:
                partition._update_B(1e3)
            else:
                pass
            
    def _update_variable(self, variable, value):
        if variable == 'T':
            self.T = value
            for i in self.outs: i.T = value
        else:
            raise ValueError('cannot update variable')
            
    def _update_composition_parameters(self):
        partition = self.partition
        data = partition.partition_data
        if data and 'K' in data: return
        partition._run_decoupled_Kgamma()
    
    def _update_net_flow_parameters(self):
        mixer = self.mixer
        mixer.outs[0].mix_from(mixer.ins, energy_balance=False)
        self.partition._run_decoupled_B()
    
    def _get_phenomena_tear_streams(self):
        if self.phases != ('g', 'l'): return super()._get_phenomena_tear_streams()
        partition = self.partition
        top, bottom, *_ = self.outs
        streams = [i for i in self.ins if i.material_equations]
        # The bubble point of the liquid gives the temperature, the partition 
        # coefficients, and the composition of the vapor
        streams.append(bottom)
        if self.bottom_split: streams.append(self.bottom_side_draw)
        # The flow rates of the vapor are only needed for specifications on 
        # the flow rates of the phases, reaction rates that depend on the 
        # liquid holdup, other units, and chemicals not in equilibrium
        if (self.specified_variable in ('F', 'X', 'Y', 'T')
            or partition.uses_liquid_holdup
            or top.sink and top.sink.owner is not self.owner
            or any([i.ID not in partition.IDs for i in top.available_chemicals])):
            streams.append(top)
            if self.top_split: streams.append(self.top_side_draw)
        return streams
    
    def _get_phenomena_tear_parameters(self):
        if self.phases != ('g', 'l'): return super()._get_phenomena_tear_parameters()
        partition = self.partition
        parameters = [i.mol.to_array() for i in self._get_phenomena_tear_streams()]
        # Relaxed variables depend on their last value
        if self.reaction:
            parameters.append(partition.conversion)
        if partition.B_relaxation_factor and self.specified_variable not in ('B', 'W'): 
            parameters.append(partition.B)
        if partition.T_relaxation_factor and self.specified_variable != 'T': 
            parameters.append(partition.T)
        return np.hstack(parameters)
    
    def _set_phenomena_tear_parameters(self, parameters):
        if self.phases != ('g', 'l'): return super()._set_phenomena_tear_parameters(parameters)
        partition = self.partition
        N = self.chemicals.size
        index = 0
        for i in self._get_phenomena_tear_streams():
            i.mol[:] = np.maximum(parameters[index:(index:=index + N)], 0.)
        if self.reaction:
            N = len(partition.conversion)
            partition.conversion[:] = parameters[index:(index:=index + N)]
        if partition.B_relaxation_factor and self.specified_variable not in ('B', 'W'): 
            partition.B = parameters[index]
            index += 1
        if partition.T_relaxation_factor and self.specified_variable != 'T': 
            partition.T = parameters[index]
    
    def get_output_phenomena_variables(self, phenomena):
        """
        Return the names of the variables solved by the equations of a 
        phenomena in phenomena-based simulation.
        
        Parameters
        ----------
        phenomena : str
            Can be 'nonlinearities', 'energy', or 'material'.
        
        Notes
        -----
        The nonlinearities give the partition coefficients, K, and the 
        conversion of reactive stages. The temperature, T, and the phase 
        ratio, B, depend on the phases:
        
        * Vapor-liquid: T is given by the nonlinearities (bubble point). B is 
          given by the energy balance if Q is specified. Otherwise, it is given
          by the nonlinearities.
        
        * Liquid-liquid: B is given by the nonlinearities. T is given by the 
          energy balance.
        
        Specified values are not variables.
        
        With only one phase (B is 0 or infinity), neither K nor B are 
        variables. The composition of the vapor is not a variable either; it 
        follows from K and the composition of the liquid.
        
        """
        if phenomena == 'material': return ('flows',)
        specified_variable = self.specified_variable
        VLE = self.phases == ('g', 'l')
        if phenomena == 'energy':
            if specified_variable != 'Q': return ()
            return ('B',) if VLE else ('T',)
        elif phenomena == 'nonlinearities':
            names = []
            if VLE and specified_variable != 'T': names.append('T')
            if self.B not in (0, inf):
                partition_data = self.partition.partition_data
                if not (partition_data and 'K' in partition_data): names.append('K')
                if specified_variable != 'B' and not (VLE and specified_variable == 'Q'): names.append('B')
            if self.reaction: names.append('conversion')
            return tuple(names)
        else:
            raise ValueError(f'invalid phenomena {phenomena!r}')
    
    def _get_phenomena_variable(self, name):
        partition = self.partition
        if name == 'K':
            # Chemicals without flow have no effect
            return np.array(self.K)[partition.outs[1].imol[partition.IDs] != 0]
        elif name == 'B':
            return self.B
        elif name == 'T':
            return self.T
        elif name == 'conversion':
            return np.array(partition.conversion, float)
        else:
            return super()._get_phenomena_variable(name)
    
    def _set_phenomena_variable(self, name, value):
        partition = self.partition
        if name == 'K':
            self.K[partition.outs[1].imol[partition.IDs] != 0] = value
        elif name == 'B':
            self.B = value.item()
        elif name == 'conversion':
            partition.conversion[:] = value
        else:
            super()._set_phenomena_variable(name, value)
    
    def _update_dependent_variables(self):
        if self.phases != ('g', 'l') or self.B in (0, inf): return
        # The vapor is in equilibrium with the liquid, y = K * x
        partition = self.partition
        IDs = partition.IDs
        y = self.K * partition.outs[1].imol[IDs]
        y /= y.sum()
        for i in self.outs:
            if i.phase == 'g': i.imol[IDs] = y * i.imol[IDs].sum()
    
    def _update_nonlinearities(self):
        self._update_equilibrium_variables()
        self._update_reaction_conversion()
    
    def _update_equilibrium_variables(self):
        phases = self.phases
        if phases == ('g', 'l'):
            partition = self.partition
            partition._run_decoupled_KTvle()
            T = partition.T
            for i in (*partition.outs, *self.outs): i.T = T
        elif phases == ('L', 'l'):
            pass
            # self.partition._run_lle()
        else:
            raise NotImplementedError(f'K for phases {phases} is not yet implemented')
        
    def _update_reaction_conversion(self):    
        if self.reaction and self.phases == ('g', 'l'):
            self.partition._run_decoupled_reaction()
    
    # %% Graph representations and profiling
    
    @property
    def equation_node_names(self): 
        balances = (
            'overall_material_balance_node', 
            'separation_material_balance_node',
            'energy_balance_node',
        )
        if self.phases == ('g', 'l'):
            phenomenode = 'vle_phenomenode'
        else: # Assume LLE
            phenomenode = 'lle_phenomenode'
        if self.reaction:
            return (*balances, phenomenode, 'reaction_phenomenode')
        else:
            return (*balances, phenomenode)
    
    @property
    def phenomenode(self):
        return self.vle_phenomenode if self.phases == ('g', 'l') else self.lle_phenomenode
    
    def initialize_overall_material_balance_node(self):
        self.overall_material_balance_node.set_equations(
            inputs=[*[i.F_node for i in self.ins], self.R_node],
            outputs=[i.F_node for i in self.outs],
        )
    
    def initialize_reaction_phenomenode(self):
        # Reaction rates depend on the liquid and its temperature
        self.reaction_phenomenode.set_equations(
            inputs=[self.T_node, *[i.F_node for i in self.outs if i.phase == 'l']],
            outputs=[self.R_node],
        )
    
    def initialize_separation_material_balance_node(self):
        self.separation_material_balance_node.set_equations(
            outputs=[i.F_node for i in self.outs],
            inputs=[self.K_node, self.Phi_node],
        )
        
    def initialize_lle_phenomenode(self):
        intermediates = [
            i.F_node for i in self.outs 
            if hasattr(i.sink, 'lle_phenomenode')
        ]
        self.lle_phenomenode.set_equations(
            inputs=[self.T_node, *[i.F_node for i in self.ins]],
            outputs=[self.K_node, self.Phi_node, *intermediates],
            tracked_outputs=[self.K_node, self.Phi_node],
        )
    
    def initialize_vle_phenomenode(self):
        if self.specified_variable == 'T':
            self.vle_phenomenode.set_equations(
                inputs=[self.T_node, *[i.F_node for i in self.outs]],
                outputs=[self.K_node, self.Phi_node],
            )
        else:
            self.vle_phenomenode.set_equations(
                inputs=[i.F_node for i in self.outs if i.phase == 'l'],
                outputs=[self.T_node, self.K_node],
            )
            
    def initialize_energy_balance_node(self):
        self.energy_balance_node.set_equations(
            inputs=(
                self.T_node, # Outlets are at the temperature of the stage
                *[i.T_node for i in self.ins],
                *[i.F_node for i in (*self.ins, *self.outs)],
                *[j for i in self.ins if (j:=i.E_node)]
            ),
            outputs=[j for i in self.outs if (j:=i.E_node)],
        )
        
    @property
    def K_node(self):
        if hasattr(self, '_K_node'): return self._K_node
        partition_data = self.partition.partition_data
        if (self.specified_variable == 'B') and (self.B == 0 or self.B == inf):
            var = None 
        elif  (partition_data and 'K' in partition_data):
            var = None
        else:
            var = VariableNode(f"{self.node_tag}.K", lambda: self._by_chemical(self.K))
        self._K_node = var
        return var
    
    def _by_chemical(self, values):
        # Tracked arrays cover all chemicals, not only those in the stage
        chemicals = self.chemicals
        values = np.array(values, float)
        if values.size == chemicals.size: return values
        array = np.zeros(chemicals.size)
        array[chemicals.indices(self.partition.IDs)] = values
        return array
    
    @property
    def T_node(self):
        if hasattr(self, '_T_node'): return self._T_node
        if self.specified_variable == 'T': 
            var = None
        else:
            var = VariableNode(f"{self.node_tag}.T", lambda: self.T)
        self._T_node = var
        return var 
    
    @property
    def R_node(self):
        if hasattr(self, '_R_node'): return self._R_node
        if self.reaction:
            var = VariableNode(f"{self.node_tag}.R", lambda: self._by_chemical(self.partition.conversion))
        else:
            var = None
        self._R_node = var
        return var
    
    @property
    def Phi_node(self):
        if hasattr(self, '_Phi_node'): return self._Phi_node
        if self.phases == ('g', 'l'):
            self._Phi_node = var = VariableNode(f"{self.node_tag}.Phi", lambda: self.B)
        else:
            self._Phi_node = var = VariableNode(f"{self.node_tag}.Phi", lambda: self.B)
        return var
    
    def get_E_node(self, stream):
        if self.phases == ('g', 'l'):
            return self.Phi_node
        else:
            return self.T_node
    
    
# %%

class PhasePartition(Unit):
    _N_ins = 1
    _N_outs = 2
    strict_infeasibility_check = False
    conversion_homotopy = 1. # Fraction of the reaction rate in phenomena-based iterations of a system; the rest is the hot start conversion.
    hot_start_conversion = 0. # Conversion in the sequential run of a system.
    conversion_relaxation_factor = 0.8
    S_relaxation_factor = 0
    B_relaxation_factor = 0
    K_relaxation_factor = 0
    T_relaxation_factor = 0
    F_relaxation_factor = 0
    gamma_y_relaxation_factor = 0
    fgas_relaxation_factor = 0
    
    def _init(self, phases, partition_data, top_chemical=None, reaction=None, vlle=False, wt=None):
        self.partition_data = partition_data
        self.phases = phases
        self.top_chemical = top_chemical
        self.reaction = reaction
        self.gamma_y = None
        self.fgas = None
        self.IDs = None
        self.K = None
        self.B = None
        self.T = None
        self.P = None
        self.Q = None
        self.X = None
        self.Y = None
        self.purity_IDs = None
        self.wt = None
        self.specified_variable = None
        self.conversion = None if reaction is None else SparseVector.from_size(self.chemicals.size)
        self._vlle = vlle
        self.use_cache = True
        if phases == ('L', 'g', 'l'):
            top, bottom = self.outs
            top.phase = 'g'
            bottom.phases = ('L', 'l')
        else:
            for i, j in zip(self.outs, phases): i.phase = j 
        
    @property
    def K_model(self):
        if 'K' in self.partition_data:
            return lambda y, x, T, P: self.partition_data['K']
        # The model is rebuilt when the chemicals in equilibrium change 
        # (e.g., a recycle brings in a new chemical)
        IDs = self.IDs
        if getattr(self, '_K_model_IDs', None) != IDs:
            self._K_model = tmo.equilibrium.PartitionCoefficients(''.join(self.phases), self.chemicals[IDs], self.thermo)
            self._K_model_IDs = IDs
        return self._K_model
        
    _equilibrium_point = None
    uses_liquid_holdup = False # Whether the reaction rate depends on the liquid holdup
    
    @property
    def liquid_holdup_volume(self):
        self.uses_liquid_holdup = True
        return self._liquid_holdup_volume
    @liquid_holdup_volume.setter
    def liquid_holdup_volume(self, volume):
        self._liquid_holdup_volume = volume
    
    def _K_vlle(self, y, x, T, P):
        # K with respect to the overall composition of both liquids, x
        bubble_point = self.outs[1].get_bubble_point(self.IDs)
        x_liquid = bubble_point._lle_phases(x, T, P)[0]
        K = self.K_model(y, x_liquid, T, P)
        present = x > 0
        K[present] *= x_liquid[present] / x[present]
        return K
    
    def _get_mixture(self, linked=True):
        if linked:
            try:
                ms = self._linked_multistream 
            except:
                self._linked_multistream = ms = tmo.MultiStream.from_streams(self.outs)
            if self.specified_variable == 'T': ms.T = self.T
            return ms
        else:
            try:
                ms = self._unlinked_multistream
                ms.copy_like(self._get_mixture())
            except:
                self._unlinked_multistream = ms = self._get_mixture().copy()
            if self.specified_variable == 'T': ms.T = self.T
            return ms
    
    def _get_arrays(self):
        if self.gamma_y is None:
            return {'K': self.K}
        else:
            return {'K': self.K, 'gamma_y': self.gamma_y}
    
    def _set_arrays(self, IDs, **kwargs):
        IDs_last = self.IDs
        IDs = tuple(IDs)
        if IDs_last and IDs_last != IDs:
            if all([i in IDs_last for i in IDs]):
                # Chemicals without flow keep their last values
                index = [IDs_last.index(i) for i in IDs]
                for name, array in kwargs.items():
                    f = getattr(self, name + '_relaxation_factor', 0.)
                    last = getattr(self, name)
                    if last is None or len(last) != len(IDs_last):
                        setattr(self, name, np.asarray(array)) # No last values for these chemicals
                    else:
                        last[index] = (1. - f) * array + f * last[index] if f else array
            else:
                # New chemicals take their new values and, if any chemical 
                # is left without flow, it keeps its last value
                if all([i in IDs for i in IDs_last]): 
                    IDs_all = IDs
                else:
                    IDs_all = tuple([i for i in self.chemicals.IDs if i in IDs_last or i in IDs])
                for name, array in kwargs.items():
                    f = getattr(self, name + '_relaxation_factor', 0.)
                    last = getattr(self, name)
                    last = {} if last is None else dict(zip(IDs_last, last))
                    new = dict(zip(IDs, array))
                    setattr(self, name, np.array([
                        ((1. - f) * new[i] + f * last[i] if f and i in last else new[i]) if i in new else last[i]
                        for i in IDs_all
                    ]))
                self.IDs = IDs_all
        else:
            for i, j in kwargs.items(): setattr(self, i, j)
            self.IDs = IDs
    
    def _get_activity_model(self):
        chemicals = self.chemicals
        index = chemicals.get_lle_indices(sum([i.mol for i in self.ins]).nonzero_keys())
        chemicals = chemicals.tuple
        lle_chemicals = [chemicals[i] for i in index]
        return self.thermo.Gamma(lle_chemicals), [i.ID for i in lle_chemicals], index
    
    def _get_fugacity_models(self):
        chemicals = self.chemicals
        index = chemicals.get_vle_indices(sum([i.mol for i in self.ins]).nonzero_keys())
        chemicals = chemicals.tuple
        vle_chemicals = [chemicals[i] for i in index]
        return (equilibrium.GasFugacities(vle_chemicals, thermo=self.thermo),
                equilibrium.LiquidFugacities(vle_chemicals, thermo=self.thermo), 
                [i.ID for i in vle_chemicals],
                index)
    
    def _update_fgas(self, P=None):
        F_gas, F_liq, IDs, index = self._get_fugacity_models()
        top, bottom = self.outs
        T = self.T
        y = top.mol[index]
        y_sum = y.sum()
        if y_sum: 
            y /= y_sum
        else:
            y = np.ones(y.size) / y.size
        if P is None: P = self.P
        self.fgas = F_gas.unweighted(y, T, P) * np.ones(y.size) # An ideal gas gives a single value
    
    def _run_decoupled_Kfgas(self, P=None):
        top, bottom = self.outs
        F_gas, F_liq, IDs, index = self._get_fugacity_models()
        if P is None: P = self.P
        T = self.T
        x = bottom.mol[index]
        x_sum = x.sum()
        if x_sum:
            x /= x_sum
        else:
            x = np.ones(x.size) / x.size
        try:
            fgas = self.fgas
            init = fgas is None or fgas.size != len(index)
        except:
            init = True
        if init:
            y = top.mol[index]
            y_sum = y.sum()
            if y_sum: 
                y /= y_sum
            else:
                y = np.ones(y.size) / y.size
            fgas = F_gas.unweighted(y, T, P) * np.ones(y.size) # An ideal gas gives a single value
        fliq = F_liq.unweighted(x, T, P)
        K = fliq / fgas 
        y = K * x
        y /= y.sum()
        fgas = F_gas.unweighted(y, T, P) * np.ones(y.size)
        K = fliq / fgas
        good = (x != 0) | (y != 0)
        if not good.all():
            index, = np.where(good)
            IDs = [IDs[i] for i in index]
            fgas = fgas[index]
            K = K[index]
            x = x[index]
            y = y[index]
        self._set_arrays(IDs, fgas=fgas, K=K, x=x, y=y)
    
    def _run_decoupled_Kgamma(self, P=None): # Psuedo-equilibrium
        top, bottom = self.outs
        f_gamma, IDs, index = self._get_activity_model()
        T = self.T
        x = bottom.mol[index]
        x_sum = x.sum()
        if x_sum:
            x /= x_sum
        else:
            x = np.ones(x.size) / x.size
        gamma_x = f_gamma(x, T)
        gamma_y = self.gamma_y
        try:
            init_gamma = gamma_y is None or gamma_y.size != len(index)
        except:
            init_gamma = True
        if init_gamma:
            y = top.mol[index]
            y_sum = y.sum()
            if y_sum: 
                y /= y_sum
            else:
                y = np.ones(y.size) / y.size
            self.gamma_y = gamma_y = f_gamma(y, T)
        K = gamma_x / gamma_y 
        y = K * x
        y /= y.sum()
        gamma_y = f_gamma(y, T)
        K = gamma_x / gamma_y
        good = (x != 0) | (y != 0)
        if not good.all():
            index, = np.where(good)
            IDs = [IDs[i] for i in index]
            gamma_y = [gamma_y[i] for i in index]
            K = [K[i] for i in index]
        self._set_arrays(IDs, gamma_y=gamma_y, K=K)
        
    def _run_decoupled_B(self, stacklevel=1): # Flash Rashford-Rice
        if self.feed.isempty(): return # Nothing to split
        ms = self.feed.copy()
        ms.phases = self.phases
        top, bottom = ms
        data = self.partition_data
        if data and 'K' in data:
            # A solution of the stage may leave partition coefficients that 
            # differ slightly from those specified
            self.K = K = data['K']
            phi = sep.partition(
                ms, top, bottom, self.IDs, K, 0.5, 
                data.get('extract_chemicals') or data.get('top_chemicals'),
                data.get('raffinate_chemicals') or data.get('bottom_chemicals'),
                self.strict_infeasibility_check, stacklevel+1
            )
            if 0 < phi < 1: self.B = phi / (1 - phi)
        else:
            phi = sep.partition(
                ms, top, bottom, self.IDs, self.K, 0.5, 
                None, None, self.strict_infeasibility_check,
                stacklevel+1
            )
            if 0 < phi < 1: 
                self.B = phi / (1 - phi)
            else:
                # Pseudo-equilibrium partition coefficients are only valid 
                # near a tie line; without a phase split, they stay at the
                # trivial solution (K = 1) and the phase ratio is never 
                # updated again. Solve the equilibrium to recover both.
                self._run_lle(update=False)
        # TODO: set S using relaxation factor and use different separation factors for lle and vle
    
    def _run_decoupled_KTvle(self, P=None, 
                             T_relaxation_factor=None,
                             K_relaxation_factor=None): # Bubble point
        top, bottom = self.outs
        if P is not None: top.P = bottom.P = P
        var = self.specified_variable
        if var == 'T':
            # The phase ratio is that of the stage at its specification
            self._run_vle(update=False)
            for i in self.outs: i.T = self.T
        else:
            flows_specified = var in ('F', 'X', 'Y')
            if flows_specified:
                top_flows = top.mol.to_array()
                bottom_flows = bottom.mol.to_array()
                if self.wt:
                    MW = self.chemicals.MW
                    top_flows *= MW
                    bottom_flows *= MW
            if bottom.isempty():
                if top.isempty(): return
                p = top.dew_point_at_P(P, lle=self._vlle)
            else:
                p = bottom.bubble_point_at_P(P, lle=self._vlle)
            # TODO: Note that solution decomposition method is bubble point
            x = p.x
            x[x == 0] = 1.
            K_new = p.y / p.x
            IDs = p.IDs
            top.imol[IDs] = p.y * top.imol[IDs].sum()
            f = self.T_relaxation_factor if T_relaxation_factor is None else T_relaxation_factor
            if self.T:
                self.T = f * self.T + (1 - f) * p.T
            else:
                self.T = p.T
            self._equilibrium_point = p
            self._set_arrays(IDs, K=K_new, x=p.x, y=p.y)
            if len(IDs) < len(self.IDs):
                # Chemicals without flow are left out of the bubble point.
                # Their K values are at infinite dilution; they must not 
                # depend on the flow rates.
                absent = [n for n, i in enumerate(self.IDs) if i not in IDs]
                self.K[absent] = self.K_model(self.y, self.x, p.T, top.P)[absent]
            if flows_specified:
                if var == 'F':
                    # The bottom phase is a fraction of the feed
                    specified = self.F * (self._bulk_feed_wt if self.wt else self._bulk_feed)
                else:
                    # The specified phase follows the specified chemicals:
                    # specified phase = specified chemicals in it / purity
                    index = self.chemicals.indices(self.purity_IDs)
                    specified = (bottom_flows if var == 'X' else top_flows)[index].sum() / getattr(self, var)
                if self.wt:
                    # Ratio of the molecular weight of the liquid to the vapor
                    MW = MW[self.chemicals.indices(IDs)]
                    MW_ratio = (p.x * MW).sum() / (p.y * MW).sum()
                else:
                    MW_ratio = 1.
                # The other phase is the rest of the stage (total balance)
                other = top_flows.sum() + bottom_flows.sum() - specified
                self._update_B(MW_ratio * (specified / other if var == 'Y' else other / specified))
            elif var == 'W':
                # The phase ratio by mol follows that specified by weight
                MW = self.chemicals.MW[self.chemicals.indices(IDs)]
                self.B = self.W * (p.x * MW).sum() / (p.y * MW).sum()
    
    def _run_decoupled_reaction(self, P=None, relaxation_factor=None):
        # Always assumes liquid phase reaction (for now)
        top, bottom = self.outs
        f = self.conversion_relaxation_factor if relaxation_factor is None else relaxation_factor
        old = self.conversion
        index = self.chemicals.indices(self.IDs)
        h = self.conversion_homotopy
        new = h * self.reaction.conversion(bottom)[index] + (1. - h) * self.hot_start_conversion
        self.conversion[:] = f * old + (1 - f) * new
    
    def _run_lle(self, P=None, update=True, top_chemical=None):
        if top_chemical is None: top_chemical = self.top_chemical
        else: self.top_chemical = top_chemical
        ms = self._get_mixture(update)
        eq = ms.lle
        data = self.partition_data
        if data and 'K' in data:
            ms.phases = self.phases
            top, bottom = ms
            IDs = data['IDs']
            K = data['K']
            phi = sep.partition(
                ms, top, bottom, IDs, K, 0.5, 
                data.get('extract_chemicals') or data.get('top_chemicals'),
                data.get('raffinate_chemicals') or data.get('bottom_chemicals'),
                self.strict_infeasibility_check, 1
            )
            if phi == 1:
                self.B = inf
            else:
                self.B = phi / (1 - phi)
            self.K = K
            self.T = ms.T
            self.IDs = IDs
        else:
            if update:
                eq(T=ms.T, P=P or self.P, top_chemical=top_chemical, update=update, use_cache=self.use_cache)
                lle_chemicals, K_new, gamma_y, phi = eq._lle_chemicals, eq._K, eq._gamma_y, eq._phi
            else:
                lle_chemicals, K_new, gamma_y, phi = eq(T=ms.T, P=P or self.P, top_chemical=top_chemical, update=update, use_cache=self.use_cache)
            if phi == 1 or phi is None:
                self.B = inf
                self.T = ms.T
                return
            else:
                self.B = phi / (1 - phi)
            self.T = ms.T
            IDs = tuple([i.ID for i in lle_chemicals])
            self._set_arrays(IDs, K=K_new, gamma_y=gamma_y)
    
    def _update_B(self, B):
        # The phase ratio is relaxed through the fraction of the top phase, 
        # phi = B / (1 + B), which is between 0 and 1
        f = self.B_relaxation_factor
        B_last = self.B
        if f and B_last is not None:
            phi = (
                f * (1. if B_last == inf else B_last / (1. + B_last)) 
                + (1. - f) * (1. if B == inf else B / (1. + B))
            )
            B = inf if phi == 1. else phi / (1. - phi)
        self.B = B
    
    def _purity_residual(self, vle):
        # Fraction of the specified chemicals in the bottom (X) or top (Y) 
        # phase minus the specified fraction. Both phases are present at 
        # the vapor fractions where VLE evaluates an objective function.
        var = self.specified_variable
        mol = vle.imol['l' if var == 'X' else 'g'].to_array()
        if self.wt: mol *= vle.chemicals.MW
        return mol[vle.chemicals.indices(self.purity_IDs)].sum() / mol.sum() - getattr(self, var)
    
    def _run_vle(self, P=None, update=True):
        ms = self._get_mixture(update)
        var = self.specified_variable
        if var == 'X' or var == 'Y':
            var = 'f'
            value = self._purity_residual
        elif var == 'F':
            if self.wt:
                bottom = self.F * self._bulk_feed_wt
                feed = ms.F_mass
            else:
                bottom = self.F * self._bulk_feed
                feed = ms.F_mol
            var = 'B'
            value = feed / bottom - 1
            if value < 1e-6: value = 1e-6
        elif var == 'W':
            var = 'B'
            value = self.W
        else:
            value = getattr(self, var)
        kwargs = {
            var: value,
            'P': self.P if P is None else P,
            'wt': self.wt,
        }
        if self.reaction: kwargs['liquid_conversion'] = self.reaction.conversion_handle(self.outs[1])
        ms.vle(**kwargs)
        index = ms.vle._index
        if self.reaction: conversion = ms.mol - self.feed.mol
        IDs = ms.chemicals.IDs
        IDs = tuple([IDs[i] for i in index])
        L_mol = ms.imol['l', IDs]
        L_total = L_mol.sum()
        if L_total: 
            x_mol = L_mol / L_total
            x_mol[x_mol == 0] = 1e-9
        else:
            N = len(IDs)
            x_mol = np.ones(N) / N
        V_mol = ms.imol['g', IDs]
        V_total = V_mol.sum()
        if V_total: 
            y_mol = V_mol / V_total
            if not L_total: x_mol = y_mol
            K_new = y_mol / x_mol
        else:
            y_mol = x_mol
            K_new = np.ones(len(index)) * 1e-16
        if 'B' != var:
            B = V_total / L_total if L_total else inf
            if update:
                self.B = B
            else:
                # The phase ratio is an iteration variable when the outlets are not updated
                self._update_B(B)
        self.T = ms.T
        if self.reaction:
            self._set_arrays(IDs, K=K_new, x=x_mol, y=y_mol, conversion=conversion)
        else:
            self._set_arrays(IDs, K=K_new, x=x_mol, y=y_mol)
    
    def _simulation_error(self):
        cache = self.T, self.B, copy(self.K), copy(self.conversion), copy(self.S), copy(self.gamma_y)
        um = getattr(self, '_unlinked_multistream', None)
        m = getattr(self, '_linked_multistream', None)
        if um is not None: self._unlinked_multistream = copy(um)
        if m is not None: self._linked_multistream = copy(m)
        error = super()._simulation_error()
        self.T, self.B, self.K, self.conversion, self.S, self.gamma_y = cache
        if um is not None: self._unlinked_multistream = um
        if m is not None: self._linked_multistream = um
        return error
    
    def _run(self):
        mixture = self._get_mixture()
        mixture.copy_like(self.feed)
        if self.phases == ('g', 'l'):
            self._run_vle()
        else:
            self._run_lle()


def bounded_least_squares(f, x, N_fractions, maxiter=50, xtol=5e-8, rtol=0., args=(), **kwargs):
    # Solve x = f(x) by least squares; the first variables are fractions (between 0 and 1)
    lb = np.full(x.size, -inf)
    ub = np.full(x.size, inf)
    lb[:N_fractions] = 0.
    ub[:N_fractions] = 1.
    return least_squares(
        lambda x: f(x, *args) - x, np.clip(x, lb, ub), bounds=(lb, ub), 
        xtol=max(xtol, rtol), max_nfev=maxiter, **kwargs
    ).x

class MultiStageEquilibrium(Unit):
    """
    Create a MultiStageEquilibrium object that models counter-current 
    equilibrium stages.
    
    Parameters
    ----------
    N_stages : int
        Number of stages.
    feed_stages : tuple[int]
        Respective stage where feeds enter. Defaults to (0, -1).
    partition_data : {'IDs': tuple[str], 'K': 1d array}, optional
        IDs of chemicals in equilibrium and partition coefficients (molar 
        composition ratio of the extract over the raffinate or vapor over liquid). If given,
        The mixer-settlers will be modeled with these constants. Otherwise,
        partition coefficients are computed based on temperature and composition.
    top_chemical : str
        Name of main chemical in the solvent.
    stage_specifications : dict[int, tuple[str, float|tuple]], optional
        Specification of each stage by index, given as (name, value). 
        Stages without a specification are adiabatic. The names are:
        
        * 'Q' or 'Duty': Duty [kJ / hr].
        * 'T' or 'Temperature': Temperature [K].
        * 'B' or 'Boilup': Ratio of the top over the bottom phase.
        * 'Reflux': Ratio of the bottom over the top phase.
        * 'F' or 'Flow': Flow rate of the bottom phase over the feed.
        * 'Y' or 'Top purity': Fraction of chemicals in the top phase 
          of the stage. The value is the chemical names (one or many) 
          and the fraction of all of them together; for example, 
          (('Water', 'Ethanol'), 0.95).
        * 'X', 'Bottoms purity', or 'Bottom purity': Fraction of chemicals
          in the bottom phase of the stage; the value is as in 'Y'.
        
        Ratios, flow rates and fractions are by weight if 
        `specifications_by_weight` is True (by mol otherwise). Purities are
        only implemented for vapor-liquid equilibrium with the inside-out 
        and phenomena-based algorithms (with the bubble point decomposition).
        
    Examples
    --------
    Simulate 2-stage extraction of methanol from water using octanol:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
    >>> feed = bst.Stream('feed', Water=500, Methanol=50)
    >>> solvent = bst.Stream('solvent', Octanol=500)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=2, ins=[feed, solvent], phases=('L', 'l'))
    >>> MSE.simulate()
    >>> extract, raffinate = MSE.outs
    >>> extract.imol['Methanol'] / feed.imol['Methanol'] # Recovery
    0.83
    >>> extract.imol['Octanol'] / solvent.imol['Octanol'] # Solvent stays in extract
    0.99
    >>> raffinate.imol['Water'] / feed.imol['Water'] # Carrier remains in raffinate
    0.82
    
    Simulate 10-stage extraction with user defined partition coefficients:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
    >>> import numpy as np
    >>> feed = bst.Stream('feed', Water=5000, Methanol=500)
    >>> solvent = bst.Stream('solvent', Octanol=5000)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=10, ins=[feed, solvent], phases=('L', 'l'),
    ...     partition_data={
    ...         'K': np.array([1.451e-01, 1.380e+00, 2.958e+03]),
    ...         'IDs': ('Water', 'Methanol', 'Octanol'),
    ...         'phi': 0.5899728891780545, # Initial phase fraction guess. This is optional.
    ...     }
    ... )
    >>> extract, raffinate = MSE.outs
    >>> MSE.simulate()
    >>> extract.imol['Methanol'] / feed.imol['Methanol'] # Recovery
    0.99
    >>> extract.imol['Octanol'] / solvent.imol['Octanol'] # Solvent stays in extract
    0.99
    >>> raffinate.imol['Water'] / feed.imol['Water'] # Carrier remains in raffinate
    0.82
    
    Because octanol and water do not mix well, it may be a good idea to assume
    that these solvents do not mix at all:
        
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
    >>> import numpy as np
    >>> feed = bst.Stream('feed', Water=5000, Methanol=500)
    >>> solvent = bst.Stream('solvent', Octanol=5000)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=20, ins=[feed, solvent], phases=('L', 'l'),
    ...     partition_data={
    ...         'K': np.array([1.38]),
    ...         'IDs': ('Methanol',),
    ...         'raffinate_chemicals': ('Water',),
    ...         'extract_chemicals': ('Octanol',),
    ...     }
    ... )
    >>> MSE.simulate()
    >>> extract, raffinate = MSE.outs
    >>> extract.imol['Methanol'] / feed.imol['Methanol'] # Recovery
    0.99
    >>> extract.imol['Octanol'] / solvent.imol['Octanol'] # Solvent stays in extract
    1.0
    >>> raffinate.imol['Water'] / feed.imol['Water'] # Carrier remains in raffinate
    1.0
       
    Simulate with a feed at the 4th stage:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
    >>> import numpy as np
    >>> feed = bst.Stream('feed', Water=5000, Methanol=500)
    >>> solvent = bst.Stream('solvent', Octanol=5000)
    >>> dilute_feed = bst.Stream('dilute_feed', Water=100, Methanol=2)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=5, ins=[feed, dilute_feed, solvent], 
    ...     feed_stages=[0, 3, -1],
    ...     phases=('L', 'l'),
    ...     partition_data={
    ...         'K': np.array([1.38]),
    ...         'IDs': ('Methanol',),
    ...         'raffinate_chemicals': ('Water',),
    ...         'extract_chemicals': ('Octanol',),
    ...     }
    ... )
    >>> MSE.simulate()
    >>> extract, raffinate = MSE.outs
    >>> extract.imol['Methanol'] / (feed.imol['Methanol'] + dilute_feed.imol['Methanol']) # Recovery
    0.93
    
    Simulate with a 60% extract side draw at the 2nd stage:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
    >>> import numpy as np
    >>> feed = bst.Stream('feed', Water=5000, Methanol=500)
    >>> solvent = bst.Stream('solvent', Octanol=5000)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=5, ins=[feed, solvent],                         
    ...     top_side_draws={1: 0.6},
    ...     phases=('L', 'l'),
    ...     partition_data={
    ...         'K': np.array([1.38]),
    ...         'IDs': ('Methanol',),
    ...         'raffinate_chemicals': ('Water',),
    ...         'extract_chemicals': ('Octanol',),
    ...     }
    ... )
    >>> MSE.simulate()
    >>> extract, raffinate, extract_side_draw, *raffinate_side_draws = MSE.outs
    >>> (extract.imol['Methanol'] + extract_side_draw.imol['Methanol']) / feed.imol['Methanol'] # Recovery
    0.92
    
    Simulate stripping column with 2 stages
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['AceticAcid', 'EthylAcetate', 'Water', 'MTBE'], cache=True)
    >>> feed = bst.Stream('feed', Water=75, AceticAcid=5, MTBE=20, T=320)
    >>> steam = bst.Stream('steam', Water=100, phase='g', T=390)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=2, ins=[feed, steam], feed_stages=[0, -1],
    ...     outs=['vapor', 'liquid'],
    ...     phases=('g', 'l'),
    ... )
    >>> MSE.simulate()
    >>> vapor, liquid = MSE.outs
    >>> vapor.imol['MTBE'] / feed.imol['MTBE']
    0.99
    >>> vapor.imol['Water'] / (feed.imol['Water'] + steam.imol['Water'])
    0.42
    >>> vapor.imol['AceticAcid'] / feed.imol['AceticAcid']
    0.74
    
    Simulate distillation column with 5 stages, a 0.673 reflux ratio, 
    2.57 boilup ratio, and feed at stage 2:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    >>> feed = bst.Stream('feed', Ethanol=80, Water=100, T=80.215 + 273.15)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=5, ins=[feed], feed_stages=[2],
    ...     outs=['vapor', 'liquid'],
    ...     stage_specifications={0: ('Reflux', 0.673), -1: ('Boilup', 2.57)},
    ...     phases=('g', 'l'),
    ... )
    >>> MSE.simulate()
    >>> vapor, liquid = MSE.outs
    >>> vapor.imol['Ethanol'] / feed.imol['Ethanol']
    0.96
    >>> vapor.imol['Ethanol'] / vapor.F_mol
    0.69
    
    Simulate the same distillation column with a full condenser, 5 stages, a 0.673 reflux ratio, 
    2.57 boilup ratio, and feed at stage 2:
    
    >>> import biosteam as bst
    >>> bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    >>> feed = bst.Stream('feed', Ethanol=80, Water=100, T=80.215 + 273.15)
    >>> MSE = bst.MultiStageEquilibrium(N_stages=5, ins=[feed], feed_stages=[2],
    ...     outs=['vapor', 'liquid', 'distillate'],
    ...     stage_specifications={0: ('Reflux', float('inf')), -1: ('Boilup', 2.57)},
    ...     bottom_side_draws={0: 0.673 / (1 + 0.673)},
    ... )
    >>> MSE.simulate()
    >>> vapor, liquid, distillate = MSE.outs
    >>> distillate.imol['Ethanol'] / feed.imol['Ethanol']
    0.81
    >>> distillate.imol['Ethanol'] / distillate.F_mol
    0.71
    
    Notes
    -----
    The first guess of vapor-liquid equilibrium stages with reactions follows
    [1]_. All feeds are mixed and reacted to chemical equilibrium. 
    Temperatures are linear from the bubble point of this mixture at the top 
    to its dew point at the bottom, and through specified temperatures. 
    Compositions are those of the vapor and liquid of the mixture at the 
    temperature and pressure of each stage. Flow rates are solved from the 
    total material balances at constant molar overflow. The reaction extent 
    is the equilibrium extent at the reactive stage with a feed that is 
    nearest to the reboiler (without one, at the reactive stage nearest to a 
    feed), and decreases linearly from there to both ends of the reactive 
    stages. Together, the stages do not react more than what is fed. All of 
    these extents are multiplied by the fraction of the reaction rate where 
    homotopy continuation starts, so the first guess is that of no reaction 
    when it starts at 0. Without 
    reactions, the mixed feeds are flashed at the stage specifications and 
    the stages in between are interpolated.
    
    The 'inside out' algorithms have the K-value model of [1]_. With 
    'inside out rxn', the reaction extents are updated in the outer loop and 
    the inner loop is solved by Schubert's method, as in [1]_.
    
    References
    ----------
    .. [1] Wang, L.; Sun, X.; Xia, L.; Wang, J.; Xiang, S. Inside-Out Method 
        for Simulating a Reactive Distillation Process. Processes 2020, 8 (5), 
        604. https://doi.org/10.3390/pr8050604
    
    """
    _N_ins = 2
    _N_outs = 2
    _tracked_points = None # For numerical/convergence analysis.
    minimum_residual_reduction = 0.1 # Minimum fractional reduction in residual for simulation.
    early_termination = False # Whether to exit simulation early if no progress.
    iteration_memory = 10 # Length of recorded iterations.
    preconditioning_tolerance = 1e-3
    preconditioning_relative_tolerance = 1e-3
    homotopy_continuation_steps = 10 # Number of steps in homotopy continuation at the first step length.
    homotopy_schedule = 'geometric' # Schedule of the fraction of the reaction rate in homotopy continuation (see flexsolve.homotopy_schedules).
    homotopy_adaptation = 'rejection' # Adaptation of the step length in homotopy continuation (see flexsolve.homotopy_adaptations).
    homotopy_starting_point_default = 0.01 # Fraction of the reaction rate at the start of homotopy continuation.
    inside_loop_solver = 'hybr'
    #: Decomposition of the inside-out algorithms, which defines their outer 
    #: loop variables (see `_inside_out_parameters`): 'sum rates' or 
    #: 'bubble point' (always 'bubble point' with two liquid phases).
    inside_vle_decomposition = 'sum rates'
    _inside_conversion_homotopy = None # Homotopy parameter of the last inner loop with composition-dependent conversions.
    _bounded_compositions = False # Whether the outer loop variables are liquid compositions without a map
    inside_maxiter = 100
    default_max_attempts = 1
    default_maxiter = 100
    default_optimize_result = False
    default_tolerance = 1e-6
    default_relative_tolerance = 1e-6
    default_algorithms = ('inside out', 'phenomena', 'simultaneous correction', 'sequential modular')
    default_inside_loop_algorithm = 'simultaneous correction'
    #: Inside-out algorithms by inner loop model: relative volatilities 
    #: depend on the liquid composition with 'lle', and so do conversions
    #: with 'lle/rxn'. The inner loop of 'inside out rxn' is solved by 
    #: Schubert's method with the conversions of the outer loop, as in the 
    #: inside-out algorithm for reactive distillation of Wang et al. (2020).
    inside_out_algorithms = {
        'inside out', 'inside out lle', 'inside out lle/rxn', 'inside out rxn',
    }
    decomposition_algorithms = {
        'phenomena', *inside_out_algorithms, 'phenomena modular', 'sequential modular',
    }
    available_algorithms = {
        *decomposition_algorithms, 
        'simultaneous correction',
    }
    default_methods = {
        'phenomena': 'anderson',
        'phenomena modular': 'fixed-point',
        'sequential modular': 'fixed-point',
        'inside out': 'anderson',
        'inside out lle': 'anderson',
        'inside out lle/rxn': 'anderson',
        'simultaneous correction': 'hybr', # Alternatively 'trf'
    }
    iterative_solvers = {
        'fixed-point': flx.fixed_point,
        'wegstein': flx.wegstein,
        'anderson': flx.anderson,
        'least_squares': bounded_least_squares,
    }
    conditional_solvers = {
        'fixed-point': flx.conditional_fixed_point,
        'wegstein': flx.conditional_wegstein,
        'anderson': flx.conditional_anderson,
    }
    method_options = {
        'fixed-point': {},
        'wegstein': {},
        'anderson': {'memory': 5},
        'least_squares': {},
    }
    auxiliary_unit_names = (
        'stages',
    )
    _side_draw_names = ('top_side_draws', 'bottom_side_draws')
    
    sequential_runs_init = 0
    phenomena_runs_init = 1
    N_stages: int = design_input('Number of stages', lb=1)
    
    def __init_subclass__(cls, *args, **kwargs):
        super().__init_subclass__(cls, *args, **kwargs)
        if '_side_draw_names' in cls.__dict__:
            top, bottom = cls._side_draw_names
            setattr(
                cls, top, 
                property(
                    lambda self: self.top_side_draws,
                    lambda self, value: setattr(self, 'top_side_draws', value)
                )
            )
            setattr(
                cls, bottom, 
                property(
                    lambda self: self.bottom_side_draws,
                    lambda self, value: setattr(self, 'bottom_side_draws', value)
                )
            )
    
    def __init__(self,  ID='', ins=None, outs=(), thermo=None, stages=None, **kwargs):
        if stages is None:
            if 'feed_stages' in kwargs: self._N_ins = len(kwargs['feed_stages'])
            top_side_draws, bottom_side_draws = self._side_draw_names
            N_outs = 2
            if top_side_draws in kwargs: N_outs += len(kwargs[top_side_draws]) 
            if bottom_side_draws in kwargs: N_outs += len(kwargs[bottom_side_draws]) 
            self._N_outs = N_outs
            Unit.__init__(self, ID, ins, outs, thermo, **kwargs)
        else:
            ins = []
            outs = []
            top_side_draws_outs = []
            bottom_side_draws_outs = []
            stages_set = set(stages)
            top_side_draws = {}
            bottom_side_draws = {}
            feed_stages = []
            first_stage = stages[0]
            phases = first_stage.phases
            stage_specifications = {}
            stage_reactions = {}
            self._load_thermo(thermo or first_stage.thermo)
            for n, stage in enumerate(stages):
                for s in stage.ins:
                    if s.source not in stages_set: 
                        sp = s.proxy()
                        sp._source = s._source
                        ins.append(sp)
                        feed_stages.append(n)
                top, bottom, *other = stage.outs
                if stage.top_split:
                    s = other[0]
                    sp = s.proxy()
                    sp._sink = s._sink
                    top_side_draws_outs.append(sp)
                    top_side_draws[n] = stage.top_split
                if stage.bottom_split:
                    s = other[-1]
                    sp = s.proxy()
                    sp._sink = s._sink
                    bottom_side_draws_outs.append(sp)
                    bottom_side_draws[n] = stage.bottom_split
                if top.sink not in stages_set: 
                    sp = top.proxy()
                    sp._sink = top._sink
                    outs.append(sp)
                if bottom.sink not in stages_set: 
                    sp = bottom.proxy()
                    sp._sink = bottom._sink
                    outs.append(sp)
                specified_variable = stage.specified_variable
                if specified_variable in 'BW': 
                    stage_specifications[n] = ('Boilup', stage.B)
                elif specified_variable == 'T': 
                    stage_specifications[n] = ('Temperature', stage.T)
                elif specified_variable == 'Q':
                    stage_specifications[n] = ('Duty', stage.Q)
                elif specified_variable == 'F':
                    stage_specifications[n] = ('Flow', stage.F)
                elif specified_variable in 'XY':
                    stage_specifications[n] = (specified_variable, (stage.partition.purity_IDs, getattr(stage, specified_variable)))
                if stage.reaction is not None:
                    stage_reactions[n] = stage.reaction
            outs = [*outs, *top_side_draws_outs, *bottom_side_draws_outs]
            self._N_ins = len(ins)
            self._N_outs = len(outs)
            Unit.__init__(self, ID, ins, outs, thermo, 
                stage_specifications=stage_specifications,
                stage_reactions=stage_reactions,
                feed_stages=feed_stages,
                bottom_side_draws=bottom_side_draws,
                top_side_draws=top_side_draws,
                stages=stages,
                phases=phases,
                specifications_by_weight=self.specifications_by_weight,
                **kwargs
            )
    
    def _init(self,
            N_stages=None, 
            stages=None,
            top_side_draws=None,
            bottom_side_draws=None, 
            feed_stages=None, 
            phases=None, 
            P=101325, 
            T=None,
            stage_specifications=None, 
            stage_reactions=None,
            partition_data=None, 
            top_chemical=None, 
            use_cache=None,
            algorithms=None,
            methods=None,
            maxiter=None,
            max_attempts=None,
            vle_decomposition=None,
            vlle=False,
            specifications_by_weight=False,
            homotopy_starting_point=None,
            outer_loop_parameters=None,
        ):
        if N_stages is None: N_stages = len(stages)
        if phases is None: phases = ('g', 'l')
        if feed_stages is None: feed_stages = (0, -1)
        if stage_specifications is None: stage_specifications = {}
        elif not isinstance(stage_specifications, dict): stage_specifications = dict(stage_specifications)
        if T is not None: 
            for i in range(N_stages):
                if i in stage_specifications: continue
                stage_specifications[i] = ('Temperature', T)
        if stage_reactions is None: stage_reactions = {}
        elif not isinstance(stage_reactions, dict): stage_reactions = dict(stage_reactions)
        if top_side_draws is None: top_side_draws = {}
        elif not isinstance(top_side_draws, dict): top_side_draws = dict(top_side_draws)
        if bottom_side_draws is None: bottom_side_draws = {}
        elif not isinstance(bottom_side_draws, dict): bottom_side_draws = dict(bottom_side_draws)
        if partition_data is None: partition_data = {}
        if 'K' in partition_data:
            K = partition_data['K']
            partition_stage = K.ndim == 2
        else:
            partition_stage = False
        self.specifications_by_weight = specifications_by_weight
        self.N_stages = N_stages
        if not isinstance(P, Iterable): P = [P] * N_stages 
        if len(P) != N_stages: P = np.linspace(P[0], P[-1], N_stages) # Linear from top to bottom
        self.multi_stream = tmo.MultiStream(None, P=P[N_stages // 2], phases=phases, thermo=self.thermo)
        self.P = np.array(P)
        self.T = T
        self.phases = phases = self.multi_stream.phases # Corrected order
        self._has_vle = 'g' in phases
        self._has_lle = 'L' in phases
        self._top_split = top_splits = np.zeros(N_stages)
        self._bottom_split = bottom_splits = np.zeros(N_stages)
        self._convergence_analysis_mode = False
        self._vlle = vlle
        if stages is None:
            N_side_draws = len(top_side_draws) + len(bottom_side_draws)
            outs = self.outs
            N_given = len(outs)
            N_outs = 2 + N_side_draws 
            top_mark = 2 + len(top_side_draws)
            if stage_specifications.get(0) == ('Reflux', inf) and N_given < N_outs:
                # Empty vapor is not given (for full condenser scenario)
                tsd_iter = iter(outs[2:top_mark])
                bsd_iter = iter([outs[0], *outs[top_mark:]])
                top = None
                bottom = self-1 # raffinate or liquid
            elif N_given == N_outs:
                # All streams are given
                tsd_iter = iter(self.outs[2:top_mark])
                bsd_iter = iter(self.outs[top_mark:])
                top = self-0 # extract or vapor
                bottom = self-1 # raffinate or liquid
            else:
                raise ValueError('number of outlets must be equal to 2 + number of side draws')
            last_stage = None
            self.stages = stages = []
            for i in range(N_stages):
                if last_stage is None:
                    feed = ()
                else:
                    feed = last_stage-1
                outs = []
                if i == 0:
                    outs.append(top)
                else:
                    outs.append(None)
                if i == N_stages - 1: 
                    outs.append(bottom)
                else:
                    outs.append(None)
                if i in top_side_draws:
                    outs.append(next(tsd_iter))
                    top_split = top_side_draws[i]
                    top_splits[i] = top_split 
                else: 
                    top_split = 0
                if i in bottom_side_draws:
                    outs.append(next(bsd_iter))
                    bottom_split = bottom_side_draws[i]
                    bottom_splits[i] = bottom_split
                else: 
                    bottom_split = 0
                if partition_stage:
                    pd = partition_data.copy()
                    pd['K'] = K[i]
                else:
                    pd = partition_data
                new_stage = self.auxiliary(
                    'stages', StageEquilibrium, phases=phases,
                    ins=feed,
                    outs=outs,
                    partition_data=pd,
                    top_split=top_split,
                    bottom_split=bottom_split,
                    P=P[i],
                    vlle=vlle,
                )
                if last_stage:
                    last_stage.add_feed(new_stage-0)
                last_stage = new_stage
            if len(self.ins) > len(feed_stages):
                raise ValueError('a feed stage must be given for each inlet')
            for feed, stage in zip(self.ins, feed_stages):
                stages[stage].add_feed(self.auxlet(feed))  
            #: dict[int, tuple(str, float)] Specifications for VLE by stage
            self.stage_specifications = stage_specifications
            for i, (name, value) in stage_specifications.items():
                stages[i].specify_variables(**{name: value}, P=P[i], wt=specifications_by_weight)
            self.stage_reactions = stage_reactions
            for i, reaction in stage_reactions.items():
                if reaction.basis != 'mol': 
                    raise ValueError('basis of all reactions must be given by mol')
                stages[i].reaction = reaction
        else:
            # TODO: Add test to make sure outlet streams correspond with stage outlets and sidedraws
            self.stage_specifications = stage_specifications
            self.stage_reactions = stage_reactions
            self.stages = stages
            top_splits = np.zeros(N_stages)
            bottom_splits = top_splits.copy()
            for i, j in top_side_draws.items(): top_splits[i] = j
            for i, j in bottom_side_draws.items(): bottom_splits[i] = j
        self._asplit = 1 - top_splits
        self._bsplit = 1 - bottom_splits
        self._neg_asplit = top_splits - 1
        self._neg_bsplit = bottom_splits - 1
        self.partitions = [i.partition for i in stages]
        self.top_chemical = top_chemical
        self.partition_data = partition_data
        self.feed_stages = feed_stages
        self.top_side_draws = top_side_draws
        self.bottom_side_draws = bottom_side_draws
            
        #: [int] Maximum number of iterations.
        self.maxiter = self.default_maxiter if maxiter is None else maxiter
        
        #: [int] Maximum number of attempts.
        self.max_attempts = self.default_max_attempts if max_attempts is None else max_attempts
        
        #: [float] Fraction of the reaction rate at the start of homotopy continuation.
        self.homotopy_starting_point = self.homotopy_starting_point_default if homotopy_starting_point is None else homotopy_starting_point
        
        #: [bool] Optimize final result.
        self.optimize_result = self.default_optimize_result

        #: [float] Absolute molar flow and temperature tolerance
        self.tolerance = self.default_tolerance

        #: [float] Relative molar flow and temperature tolerance
        self.relative_tolerance = self.default_relative_tolerance
        
        self.inside_loop_algorithm = self.default_inside_loop_algorithm
        
        self.use_cache = True if use_cache else False
        
        self.algorithms = self.default_algorithms if algorithms is None else algorithms
        
        if outer_loop_parameters is None: 
            for alg in self.algorithms:
                if 'inside' in alg: 
                    outer_loop_parameters = 'model' if 'rxn' in alg else 'state'
                    break
            else:
                outer_loop_parameters = 'state'
        #: Default outer loop parameters which are accellerated for the inside-out algorithms: 
        #: - 'model': the slopes of the inner loop models
        #: - 'state': variables that define the state of the column.
        #: Convergence in slopes does not define the solution; iterations only stop 
        #: when the flow rates, temperatures, and conversions stop changing.
        self.outer_loop_parameters = outer_loop_parameters
        
        if methods is None:
            self.methods = [self.default_methods[i] for i in self.algorithms]
        elif isinstance(methods, str):
            self.methods = len(self.algorithms) * (methods,)
        else:
            self.methods = methods
        self.homotopy_continuation = bool(stage_reactions)
        self.vle_decomposition = vle_decomposition
    
    
    # %% Optimization
    
    def residual(self):
        return self._objective(self._get_point())
    
    def _get_point(self, x=None):
        if x is None: x = np.zeros(self._point_shape)
        for i, stage in enumerate(self.stages): 
            stage._get_point(x[i])
        return x
    
    def _set_point(self, x):
        for i, stage in enumerate(self.stages): 
            stage._set_point(x[i])
    
    def _objective(self, x):
        return self._net_residual(self._residuals(x))
    
    def _net_residual(self, residuals):
        return (residuals * residuals).sum()
    
    def _residuals(self, x):
        x[x < 0] = 0
        N_chemicals = self._N_chemicals
        N_stages, N_variables = x.shape
        stages = self.stages
        residuals = np.zeros(N_variables * N_stages) # H, Mi, Ei
        H_magnitude = self._H_magnitude
        H_model = self._eq_thermo.mixture.H
        self.update_invariable_enthalpies()
        if self.stage_reactions:
            x_old = self._get_point()
            conversion = self._conversion.copy() # Without the homotopy parameter
            rf = bst.PhasePartition.conversion_relaxation_factor
            try:
                bst.PhasePartition.conversion_relaxation_factor = 0
                self._set_point(x)
                self.update_liquid_holdup() # Finds liquid volume at each stage
                partitions = self.partitions
                for n in self.stage_reactions:
                    partitions[n]._run_decoupled_reaction()
                feed_flows = self.feed_flows + self._conversion
            finally:
                bst.PhasePartition.conversion_relaxation_factor = rf
                self._set_point(x_old)
                self._conversion[:] = conversion
        else:
            feed_flows = self.feed_flows
        feed_and_invariable_enthalpies = self._feed_and_invariable_enthalpies
        stage_data = [
            stage._stage_data(xi, H_feed, mol_feed, H_magnitude, H_model)
            for xi, stage, H_feed, mol_feed
            in zip(x, stages, feed_and_invariable_enthalpies, feed_flows)
        ]
        center = stage_data[0]
        lower = stage_data[1]
        stage = stages[0]
        H_index = 0
        M_slice = slice(1, N_chemicals + 1)
        E_slice = slice(N_chemicals + 1, None)
        residuals = np.zeros([N_stages, N_variables]) # H, Mi, Ei
        MW = self._eq_thermo.chemicals.MW
        residuals[0, H_index] = stage._energy_balance_residual(None, center, lower, MW)
        residuals[0, M_slice] = stage._material_balance_residuals(None, center, lower)
        residuals[0, E_slice] = stage._equilibrium_residuals(center)
        i = 1
        stage = stages[i]
        for i in range(2, N_stages): 
            upper = center
            center = lower
            lower = stage_data[i]
            ilast = i-1
            residuals[ilast, H_index] = stage._energy_balance_residual(upper, center, lower, MW)
            residuals[ilast, M_slice] = stage._material_balance_residuals(upper, center, lower)
            residuals[ilast, E_slice] = stage._equilibrium_residuals(center)
            stage = stages[i]
        upper = center
        center = lower
        residuals[i, H_index] = stage._energy_balance_residual(upper, center, None, MW)
        residuals[i, M_slice] = stage._material_balance_residuals(upper, center, None)
        residuals[i, E_slice] = stage._equilibrium_residuals(center)
        # abs_residuals = np.abs(residuals)
        # print(
        #     abs_residuals[:, H_index].max(),
        #     abs_residuals[:, M_slice].max(),
        #     abs_residuals[:, E_slice].max(),
        # )
        return residuals
    
    def _jacobian(self, x): # returns diagonal blocks
        N_chemicals = self._N_chemicals
        N_stages, N_variables = x.shape
        stages = self.stages
        H_magnitude = self._H_magnitude
        mixture = self._eq_thermo.mixture
        tC_model = self._top_thermo.mixture.Cn
        bC_model = self._bottom_thermo.mixture.Cn
        jacobian_data = [
            stage._jacobian_data(xi, H_magnitude, mixture, tC_model, bC_model, iVy, iLx)
            for xi, stage, iVy, iLx
            in zip(x, stages, self._iVy, self._iLx)
        ]
        return jacobian_blocks(jacobian_data, N_stages, N_chemicals, N_variables)
    
    # %% Decoupled phenomena equation oriented simulation
    
    def _update_auxiliaries(self):
        for i in self.stages: i._update_auxiliaries()
    
    def _update_bulk_feed(self):
        # Flow rate specifications are fractions of the feed
        feed_flows = self.feed_flows
        self._total_feed_flows = feed_flows.sum(axis=1)
        self._top_bulk_feed = feed_flows[0].sum()
        self._bulk_feed = bulk_feed = feed_flows.sum()
        for i in self.stages: i._bulk_feed = i.partition._bulk_feed = bulk_feed
        if self.specifications_by_weight:
            MW = self._eq_thermo.chemicals.MW
            self._bulk_feed_wt = bulk_feed_wt = (feed_flows * MW).sum()
            for i in self.stages: i._bulk_feed_wt = i.partition._bulk_feed_wt = bulk_feed_wt
    
    def _update_phenomena_specifications(self):
        super()._update_phenomena_specifications()
        feed_flows = self.feed_flows
        feed_flows[:] = 0.
        index = self._eq_index
        for feed, stage in zip(self.ins, self.feed_stages): feed_flows[stage] += feed.mol[index]
        self._update_bulk_feed()
    
    @property
    def composition_sensitive(self):
        return self._has_lle
    
    def _update_composition_parameters(self):
        for i in self.partitions: 
            if 'K' in i.partition_data: continue
            i._run_decoupled_Kgamma()
    
    def _update_net_flow_parameters(self):
        for i in self.stages: i._update_net_flow_parameters()
    
    def _update_nonlinearities(self):
        if self._has_vle:
            for i in self.stages: i._update_equilibrium_variables()
            # Reaction rates may depend on the liquid holdup
            if self.stage_reactions: self.update_reaction_flows()
        elif self._has_lle:
            pass
            # self.update_pseudo_lle()
    
    # %% Supportive utilities
    
    def correct_overall_mass_balance(self):
        outmol = sum([i.mol for i in self.outs])
        inmol = sum([i.mol for i in self.ins])
        stage_reactions = self.stage_reactions
        if stage_reactions:
            partitions = self.partitions
            inmol += sum([partitions[i].conversion for i in stage_reactions])
        try:
            factor = inmol / outmol
        except:
            pass
        else:
            for i in self.outs: i.mol *= factor
    
    def material_errors(self):
        errors = []
        stages = self.stages
        IDs = self.multi_stream.chemicals.IDs
        for stage in stages:
            error = sum([i.mol.to_array() for i in stage.ins]) - sum([i.mol.to_array() for i in stage.outs])
            conversion = stage.partition.conversion
            if conversion is not None: error += conversion
            errors.append(error)
        return pd.DataFrame(errors, columns=IDs)
    
    @property
    def algorithms(self):
        return self._algorithms
    @algorithms.setter
    def algorithms(self, algorithms):
        if isinstance(algorithms, str): algorithms = (algorithms,)
        self._algorithms = tuple([algorithm_name(i) for i in algorithms])
    
    # %% Homotopy for reactive stages
    
    @property
    def conversion(self):
        if self.homotopy_continuation:
            return self.conversion_homotopy * self._conversion
        else:
            return self._conversion
    
    # %% Simulation    
    
    def default_vle_decomposition(self):
        K = np.mean([i.K for i in self.stages], axis=0)
        mol = self.feed_flows.sum(axis=0)
        z = mol / mol.sum()
        purity_specified = any([i.specified_variable in 'XY' for i in self.stages])
        if equilibrium.stable_phase(K, z) and not self._vlle and not purity_specified:
            self.vle_decomposition = 'sum rates'
        else:
            self.vle_decomposition = 'bubble point'
        
    def _run(self):
        if all([i.isempty() for i in self.ins]): 
            for i in self.outs: i.empty()
            return
        x = self.hot_start()
        algorithms = self.algorithms
        methods = self.methods
        optimize_result = self.optimize_result and 'K' not in self.partition_data
        f = self._iter
        analysis_mode = self._convergence_analysis_mode
        maxiter = self.maxiter
        xtol = self.preconditioning_tolerance if optimize_result else self.tolerance
        rtol = self.preconditioning_relative_tolerance if optimize_result else self.relative_tolerance
        self.iter = 0
        
        def solve(x, algorithm, solver, maxiter):
            x = self._iteration_variables(x, algorithm)
            solver(f, x, maxiter=maxiter, xtol=xtol, rtol=rtol, args=(algorithm,), **options)
            return self._iteration_record[0].x
        
        for n in range(self.max_attempts or 1):
            self.attempt = n
            for algorithm, method in zip(algorithms, methods):
                inside_out = algorithm in self.inside_out_algorithms
                if self._vlle and not (inside_out or algorithm == 'phenomena'): continue
                if algorithm == 'simultaneous correction':
                    if 'K' in self.partition_data: continue
                    x = self._simultaneous_correction(x, method)
                    if self._best_result.r < 1e-2:
                        optimize_result = False
                        break
                    continue
                if method not in self.iterative_solvers:
                    raise ValueError(f'invalid method {method!r}')
                solver = self.iterative_solvers[method]
                options = self.method_options[method]
                # The 'least_squares' method solves for liquid compositions 
                # between 0 and 1, the outer loop variables of inside-out 
                # algorithms with the bubble point decomposition.
                self._bounded_compositions = bounded = method == 'least_squares'
                if bounded and not (inside_out and (self._vlle or self.inside_vle_decomposition == 'bubble point')):
                    raise ValueError(
                        "the 'least_squares' method is only for inside-out "
                        "algorithms with inside_vle_decomposition='bubble point'"
                    )
                if bounded and self.outer_loop_parameters != 'state':
                    raise ValueError("the 'least_squares' method is only for outer_loop_parameters='state'")
                if bounded: options = {**options, 'N_fractions': self.N_stages * self._N_chemicals}
                if inside_out and 'rxn' in algorithm and not self.stage_reactions:
                    raise ValueError(f'algorithm {algorithm!r} requires stage reactions')
                if inside_out and self.outer_loop_parameters == 'model':
                    conditional_solver = self.conditional_solvers[method]
                    def solver(f, x, maxiter, xtol, rtol, args=(), **options):
                        last_iter = self.iter + maxiter
                        def with_conversion(x):
                            return np.append(x, self.conversion) if self.stage_reactions else x
                        def iterate(x):
                            last = with_conversion(self._get_point())
                            x = f(x, *args)
                            new = with_conversion(self._iteration_record[0].x)
                            not_converged = not flx.utils.fixedpoint_converged(last, np.abs(new - last), xtol, rtol)
                            if not_converged and self.iter >= last_iter:
                                raise RuntimeError('maximum number of iterations exceeded')
                            return x, not_converged
                        return conditional_solver(iterate, x, **options)
                if self._has_lle and inside_out: 
                    algorithm = 'phenomena' # Inside out method does not support liquid extraction yet
                if analysis_mode:
                    self._tracked_algorithms.append(
                        (self.iter + 1, algorithm)
                    )
                if self.homotopy_continuation:
                    if self.conversion_homotopy == 1:
                        try:
                            x = solve(x, algorithm, solver, maxiter)
                        except:
                            # Homotopy continuation starts over without the last solution
                            self.use_cache = False
                            try: x = self.hot_start()
                            finally: self.use_cache = True
                        else:
                            break
                    x = self._homotopy_continuation(
                        x, solver, (algorithm,), 
                        maxiter=maxiter, xtol=xtol, rtol=rtol, **options
                    )
                    break # TODO: Do not allow multiple algorithms if homotopy is used
                else:
                    try:
                        x = solve(x, algorithm, solver, maxiter)
                    except:
                        self._mean_residual = inf
                        self._iteration_record[0] = IterationResult(None, inf)
                        if self._best_result.x is not None: x = self._best_result.x # Otherwise, fall back on the last point
                        maxiter = self.maxiter - self.iter
                        if maxiter <= 0: break
                    else: 
                        x = self._best_result.x 
                        break
            else: continue # No need to stop, give it another attempt
            break
        if optimize_result: x = self._simultaneous_correction(x, 'hybr')
        if getattr(self, 'flag', False): breakpoint()
        self._set_point(x)
    
    def _homotopy_continuation(self, x, solver, args, **options):
        """
        Return the solution at the full reaction rate by following the 
        solutions from a fraction of the reaction rate. The arguments 
        to iterate (after the variables) start with the algorithm.
        
        """
        algorithm = args[0]
        empty = IterationResult(None, inf)
        self._inside_conversion_homotopy = None
        last = None # Fraction of the reaction rate and conversions at the last solution
        def corrector(f, x, args, **options):
            nonlocal last
            self.conversion_homotopy = homotopy = args[0]
            self._mean_residual = inf
            self._iteration_record[0] = empty
            self._best_result = IterationResult(x, inf)
            # The last step may have been rejected
            if last: self._inside_conversion_homotopy, self._conversion[:] = last
            if self._convergence_analysis_mode:
                self._tracked_homotopy.append((self.iter + 1, homotopy))
            solver(f, self._iteration_variables(x, algorithm), args=args, **options)
            last = (homotopy, self._conversion.copy())
            return self._iteration_record[0].x
        
        return flx.homotopy_continuation(
            lambda x, homotopy, *args: self._iter(x, *args), 
            x, corrector, args,
            start=self.homotopy_starting_point, 
            steps=self.homotopy_continuation_steps,
            schedule=self.homotopy_schedule,
            adaptation=self.homotopy_adaptation,
            **options
        )
    
    def _new_point(self, x1=None, verbose=False):
        record = self._iteration_record
        if x1 is None: x1 = self._get_point()
        if self.early_termination:
            error = self._objective(x1)
        else:
            error = 1e6
        result = IterationResult(x1, error)
        if verbose: print([self.iter], 'residual', result.r)
        x1 = result.x
        record.rotate()
        record[0] = result
        if self._best_result.r >= result.r: self._best_result = result
        if self._convergence_analysis_mode: 
            self._timer.measure()
            self._tracked_points.append(x1) # Before early termination
        residuals = np.array([i.r for i in record])
        mean = np.mean(residuals)
        if self.early_termination and mean > self._mean_residual * (1 - self.minimum_residual_reduction):
            raise RuntimeError('residual error is not decreasing sufficiently')
        self._mean_residual = mean
        return x1
    
    def _iteration_variables(self, x, algorithm):
        """
        Return the variables that the algorithm iterates on, estimated at 
        the given flow rates and temperatures.
        
        """
        self._set_point(x)
        if algorithm in self.inside_out_algorithms:
            return self._inside_out_parameters(algorithm)
        elif algorithm == 'phenomena':
            return self._phenomena_parameters()
        else:
            return x
    
    def _iter(self, x0, algorithm, verbose=False):
        self.iter += 1
        if algorithm == 'phenomena':
            self._run_phenomena(x0)
            self._new_point(verbose=verbose)
            x1 = self._phenomena_parameters()
        elif algorithm in self.inside_out_algorithms:
            self._run_inside_out(x0, algorithm)
            self._new_point(verbose=verbose)
            x1 = self._inside_out_parameters(algorithm)
        elif algorithm == 'phenomena modular':
            self._set_point(x0)
            self._run_phenomena_modular()
            x1 = self._new_point(verbose=verbose)
        elif algorithm == 'sequential modular':
            self._set_point(x0)
            self._run_sequential()
            x1 = self._new_point(verbose=verbose)
        else:
            raise RuntimeError(f'invalid algorithm {algorithm!r}')
        return x1
    
    # %% Inside-out simulation
    
    def _inside_out_parameters(self, algorithm):
        """
        Return the outer loop variables of the inside-out algorithm as a 1d 
        array, at the current flow rates and temperatures. 
        
        With `outer_loop_parameters` as 'model', they are the slopes of the 
        inner loop models: the slopes of log(alpha) with respect to the liquid 
        composition ('inside out lle' and 'inside out lle/rxn'), the slope of 
        the Kb model (B), and the vapor and liquid heat capacities of all 
        stages, followed by the slopes of the conversions with respect to the 
        liquid composition of reactive stages ('inside out lle/rxn'). The 
        properties at the current point (including the conversions, which are 
        relaxed) are kept to compute the intercepts in `_run_inside_out`.
        
        With `outer_loop_parameters` as 'state', they depend on 
        the decomposition (the `inside_vle_decomposition` attribute; always
        'bubble point' with two liquid phases):
        
        * 'bubble point': The mapped liquid compositions of all stages, 
          xmap = log(x / (1 - x)). All stages are at their bubble point, so 
          that all inner loop models follow from the liquid compositions. 
          The liquid compositions are not mapped for the 'least_squares' 
          method.
        * 'sum rates' with the 'inside out' algorithm: The log relative 
          volatilities, log temperatures, parameters of the Kb model 
          (A and B), and vapor and liquid reference enthalpies and heat 
          capacities of all stages.
        * 'sum rates' with the 'inside out lle' and 'inside out lle/rxn' 
          algorithms: The log relative volatilities, log temperatures,
          parameters of the Kb model (A and B), vapor and liquid enthalpies,
          and mapped liquid compositions of all stages.
        
        These are followed by the conversions of reactive stages (if any). 
        The parameters of the inner loop models that are not outer loop 
        variables are fitted in `_run_inside_out` at the outer loop variables; 
        only the first guess of the inner loop comes from the last iteration.
        
        """
        N_stages = self.N_stages
        N_chemicals = self._N_chemicals
        stages = self.stages
        P = self.P
        x = np.zeros((N_stages, N_chemicals))
        decomp = 'bubble point' if self._vlle else self.inside_vle_decomposition
        composition_dependent = 'lle' in algorithm
        if decomp == 'bubble point':
            for i, stage in enumerate(stages):
                partition = stage.partition
                top, bottom = partition.outs
                IDs = partition.IDs
                mol = bottom.imol[IDs]
                F_mol = mol.sum()
                for stream in (partition.outs + stage.outs): stream.T = partition.T
                if F_mol:
                    x[i] = mol / F_mol
                else:
                    # Without liquid, the composition is that of the liquid 
                    # in equilibrium with the vapor
                    dew_point = top.dew_point_at_P(P[i])
                    x[i, [IDs.index(j) for j in dew_point.IDs]] = dew_point.x
            if self._bounded_compositions: 
                parameters = x
            else:
                x = np.clip(x, 1e-32, 1. - 1e-16)
                parameters = np.log(x / (1. - x))
        elif decomp == 'sum rates':
            T = np.zeros(N_stages)
            y = x.copy()
            K = x.copy()
            hV = T.copy()
            hL = T.copy()
            CV = T.copy()
            CL = T.copy()
            mixture = self._eq_thermo.mixture
            H = mixture.H
            C = mixture.Cn
            for i, stage in enumerate(stages):
                partition = stage.partition
                Pi = P[i]
                t, b = partition.outs
                IDs = partition.IDs
                mol_t = t.imol[IDs]
                F_t = mol_t.sum()
                mol_b = b.imol[IDs]
                F_b = mol_b.sum()
                if F_t:
                    partition.y = mol_t / F_t
                    partition.x = mol_b / F_b if F_b else mol_b
                    partition.K = partition.K_model(partition.y, partition.x, partition.T, Pi)
                else:
                    # No vapor leaves the stage (e.g., a full condenser), so 
                    # the liquid is at its bubble point; this gives T, K, and
                    # the composition of the vapor in equilibrium.
                    partition._run_decoupled_KTvle(P=Pi, T_relaxation_factor=0)
                T[i] = Ti = partition.T
                for stream in (partition.outs + stage.outs): stream.T = Ti
                x[i] = xi = partition.x
                y[i] = yi = partition.y
                K[i] = partition.K
                hV[i] = H('g', yi, Ti, Pi)
                hL[i] = H('l', xi, Ti, Pi)
                if not composition_dependent:
                    CV[i] = C('g', yi, Ti, Pi)
                    CL[i] = C('l', xi, Ti, Pi)
            
            # K values at the temperatures of the adjacent stages, T1 and T2 
            # (Wang et al., 2020); end stages use their only adjacent stage.
            # T1 and T2 are at least 0.1 K apart so that the slope of ln Kb with
            # respect to 1 / T is defined in flat temperature profiles.
            T1 = T.copy()
            T2 = T.copy()
            K_T1 = K.copy()
            K_T2 = K.copy()
            last = N_stages - 1
            for i, stage in enumerate(stages):
                Ta = T[max(i - 1, 0)]
                Tb = T[min(i + 1, last)]
                K_model = stage.partition.K_model
                T1[i] = min(Ta, Tb)
                T2[i] = max(Ta, Tb, T1[i] + 0.1)
                # End stages already have K values at their own temperature
                if T1[i] != T[i]: K_T1[i] = K_model(y[i], x[i], T1[i], P[i])
                if T2[i] != T[i]: K_T2[i] = K_model(y[i], x[i], T2[i], P[i])
            logKb, logalpha = surrogate_reference_values(y, K)
            A, B = fit_Kb_model(T, y, logKb, logalpha, T1, K_T1, T2, K_T2)
            if composition_dependent:
                x = np.clip(x, 1e-32, 1. - 1e-16)
                parameters = np.column_stack([logalpha, np.log(T), A, B, hV, hL, np.log(x / (1. - x))])
            else:
                # h = h_ref + C * T
                parameters = np.column_stack([logalpha, np.log(T), A, B, hV - CV * T, CV, hL - CL * T, CL])
        else:
            raise ValueError(f'invalid inside-out decomposition {decomp!r}')
        reactive = bool(self.stage_reactions)
        if self.outer_loop_parameters == 'model':
            # Conversions are relaxed with respect to the last conversions
            if reactive: self.update_reaction_flows()
            if decomp == 'bubble point' or composition_dependent:
                (T, x, logalpha, alpha_slope, A, B, hV, CV, hL, CL, conversions, 
                 conversion_directions, conversion_slopes) = self._inside_models(parameters, algorithm)
            # The properties at the current point are kept to compute the 
            # intercepts of the models: T, x, log alpha, ln Kb = A + B / T, hV, hL
            self._inside_point = (T, x, logalpha, A + B / T, hV, hL)
            if composition_dependent:
                variables = [np.column_stack([alpha_slope, B, CV, CL]).ravel()]
            else:
                variables = [np.column_stack([B, CV, CL]).ravel()]
            if algorithm == 'inside out lle/rxn':
                variables.append(conversion_slopes[self._reactive_index].ravel())
        elif self.outer_loop_parameters == 'state':
            variables = [parameters.ravel()]
            if reactive:
                # Conversions are not relaxed; they are outer loop variables
                self.update_reaction_flows(0.)
                variables.append(self._conversion[self._reactive_index].ravel())
        else:
            raise ValueError(f"invalid outer_loop_parameters {self.outer_loop_parameters!r}; must be 'state' or 'model'")
        return np.concatenate(variables)
    
    def _invariable_enthalpy_parameters(self, T):
        """
        Return the parameters of the enthalpy models (h = h_ref + C * T) of 
        the chemicals that are not in equilibrium in the vapor and the liquid 
        of each stage (ihV_ref, iCV, ihL_ref, iCL), fitted at temperatures T.
        
        """
        ihV_ref = np.zeros(self.N_stages)
        iCV = ihV_ref.copy()
        ihL_ref = ihV_ref.copy()
        iCL = ihV_ref.copy()
        tmixture = self._top_thermo.mixture
        bmixture = self._bottom_thermo.mixture
        iV = self._iV
        iL = self._iL
        iy = self._iy
        ix = self._ix
        P = self.P
        for i, Ti in enumerate(T):
            if iV[i] != 0:
                iCV[i] = tmixture.Cn('g', iy[i], Ti, P[i])
                ihV_ref[i] = tmixture.H('g', iy[i], Ti, P[i]) - iCV[i] * Ti
            if iL[i] != 0:
                iCL[i] = bmixture.Cn('l', ix[i], Ti, P[i])
                ihL_ref[i] = bmixture.H('l', ix[i], Ti, P[i]) - iCL[i] * Ti
        return ihV_ref, iCV, ihL_ref, iCL
    
    def _inside_models(self, parameters, algorithm):
        """
        Return the inner loop models fitted to rigorous properties at the 
        given state variables of each stage (see `_inside_out_parameters`), 
        for the 'bubble point' decomposition and the composition dependent
        algorithms: T, x_ref, logalpha, alpha_slope, A, B, hV, CV, hL, CL, 
        conversions, conversion_directions, and conversion_slopes.
        
        """
        N_stages = self.N_stages
        n = self._N_chemicals
        stages = self.stages
        composition_dependent = 'lle' in algorithm
        bubble_point = self._vlle or self.inside_vle_decomposition == 'bubble point'
        index = self._reactive_index if self.stage_reactions else ()
        P = self.P
        mixture = self._eq_thermo.mixture
        H = mixture.H
        C = mixture.Cn
        if bubble_point:
            # All stages are at the bubble point of the given liquid compositions
            # x = 1 / (1 + exp(-xmap))
            x_ref = parameters if self._bounded_compositions else np.exp(-np.logaddexp(0., -parameters))
            x_ref = np.maximum(x_ref, 1e-32)
            x_ref /= x_ref.sum(axis=1, keepdims=True)
            T = np.zeros(N_stages)
            hV = T.copy()
            hL = T.copy()
            y = np.zeros((N_stages, n))
            K = y.copy()
            # With two liquids, the vapor is in equilibrium with either one;
            # K values are modeled with the liquid given by the bubble point.
            x_liquid = x_ref.copy()
            liquid_ratio = np.ones((N_stages, n))
        else:
            logalpha = parameters[:, :n].copy()
            logT, A, B, hV, hL = parameters[:, n:n + 5].T.copy()
            T = np.exp(logT)
            # x = 1 / (1 + exp(-xmap))
            x_ref = np.maximum(np.exp(-np.logaddexp(0., -parameters[:, n + 5:])), 1e-32)
            x_ref /= x_ref.sum(axis=1, keepdims=True)
            x_liquid = x_ref
            # Vapor compositions by the K-value model, K = alpha * Kb
            y = np.exp(logalpha + np.expand_dims(A + B / T, -1)) * x_ref
            y /= y.sum(axis=1, keepdims=True)
        fit_conversions = algorithm == 'inside out lle/rxn'
        if fit_conversions: 
            # Conversions change along their own direction (stoichiometry)
            conversions = self._conversion.copy()
            conversion_directions = conversions / (np.sqrt((conversions * conversions).sum(axis=1, keepdims=True)) + 1e-64)
            conversion_slopes = np.zeros((N_stages, n))
        CV = np.zeros(N_stages)
        CL = CV.copy()
        alpha_slope = np.zeros((N_stages, n))
        liquid_split = {} # Differences between liquids relative to the overall liquid
        dz = 1e-4
        for i, stage in enumerate(stages):
            partition = stage.partition
            K_model = partition.K_model
            Pi = P[i]
            xi = x_ref[i]
            reacts = fit_conversions and i in index
            if bubble_point or reacts:
                # The liquid of the stage at the given composition
                liquid = partition.outs[1]
                IDs = partition.IDs
                mol = liquid.imol[IDs]
                liquid.imol[IDs] = xi
            if bubble_point:
                p = liquid.bubble_point_at_P(Pi, lle=self._vlle)
                T[i] = Ti = p.T
                p_index = [IDs.index(j) for j in p.IDs]
                y[i, p_index] = p.y
                K[i, p_index] = p.y / p.x
                if len(p_index) < n:
                    # Chemicals left out of the bubble point are at infinite dilution
                    absent = [j for j in range(n) if j not in p_index]
                    K[i, absent] = K_model(y[i], xi, Ti, Pi)[absent]
                if self._vlle and getattr(p, 'has_lle', False) and len(p_index) == n:
                    x_liquid[i] = p.xα
                    liquid_ratio[i] = x_liquid[i] / xi
                    liquid_split[i] = (p.xβ - x_liquid[i]) / xi
                hV[i] = H('g', y[i], Ti, Pi)
                hL[i] = H('l', xi, Ti, Pi)
            else:
                Ti = T[i]
            yi = y[i]
            # h = h_ref + C * T
            CV[i] = C('g', yi, Ti, Pi)
            CL[i] = C('l', xi, Ti, Pi)
            if composition_dependent:
                # Slope of log(alpha) with respect to the liquid composition 
                # (Boston, 1980), from K values after adding a small fraction, dz, 
                # of each chemical to the liquid; a pure liquid has a slope of 0.
                # The reference K values are evaluated the same way as those 
                # after adding dz, so that only the effect of dz is left 
                # in their ratio.
                xi_liquid = x_liquid[i]
                Ki = K_model(yi, xi_liquid, Ti, Pi)
                split = liquid_split.get(i)
                for j in range(n):
                    if split is None:
                        xj = (1 - dz) * xi_liquid
                        xj[j] += dz
                        dlogratio = 0.
                        dxj = dz * (1 - xi_liquid[j])
                    else:
                        # Add dz to the overall liquid; the liquid split follows 
                        # Rachford-Rice with constant partition coefficients
                        dx = -dz * xi
                        dx[j] += dz
                        dphi = dz * split[j] / (xi * split * split).sum()
                        xj = xi_liquid * np.exp(dx / xi - split * dphi)
                        xj /= xj.sum()
                        dlogratio = -split[j] * dphi
                        dxj = dx[j]
                    Kj = K_model(yi, xj, Ti, Pi)
                    alpha_slope[i, j] = (np.log((Kj[j] + 1e-64) / (Ki[j] + 1e-64)) + dlogratio) / (dxj + 1e-64)
            if reacts:
                # The change in extent of reaction of the stage [kmol/h] is 
                # linear with respect to the liquid composition. The slopes 
                # are the changes in reaction rate along the direction of 
                # the given conversions, after adding a small fraction, dz, 
                # of each chemical to the liquid. 
                liquid.T = Ti
                reaction = partition.reaction
                IDs_index = partition.chemicals.indices(IDs)
                rate = reaction.conversion(liquid)[IDs_index]
                direction = conversion_directions[i]
                for j in range(n):
                    xj = (1 - dz) * xi
                    xj[j] += dz
                    liquid.imol[IDs] = xj
                    drate = reaction.conversion(liquid)[IDs_index] - rate
                    conversion_slopes[i, j] = (drate * direction).sum() / dz
            if bubble_point or reacts: liquid.imol[IDs] = mol
        if bubble_point:
            # K values at the temperatures of the adjacent stages, T1 and T2 
            # (Wang et al., 2020); end stages use their only adjacent stage.
            # T1 and T2 are at least 0.1 K apart so that the slope of ln Kb with
            # respect to 1 / T is defined in flat temperature profiles.
            T1 = T.copy()
            T2 = T.copy()
            # K values of the modeled liquid at the stage temperatures follow 
            # from the bubble points: y / x_liquid = K / liquid_ratio
            K_T1 = K / np.maximum(liquid_ratio, 1e-64)
            K_T2 = K_T1.copy()
            last = N_stages - 1
            for i, stage in enumerate(stages):
                Ta = T[max(i - 1, 0)]
                Tb = T[min(i + 1, last)]
                K_model = stage.partition.K_model
                T1[i] = min(Ta, Tb)
                T2[i] = max(Ta, Tb, T1[i] + 0.1)
                # End stages already have K values at their own temperature 
                if T1[i] != T[i]: K_T1[i] = K_model(y[i], x_liquid[i], T1[i], P[i])
                if T2[i] != T[i]: K_T2[i] = K_model(y[i], x_liquid[i], T2[i], P[i])
            logKb, logalpha = surrogate_reference_values(y, K)
            A, B = fit_Kb_model(T, y, logKb, logalpha, T1, K_T1, T2, K_T2)
        if not fit_conversions: 
            conversions = conversion_directions = conversion_slopes = None
        elif self.outer_loop_parameters == 'model':
            # Relaxed conversions change by a fraction of the change in 
            # reaction rate, (1 - conversion_relaxation_factor)
            conversion_slopes *= 1. - PhasePartition.conversion_relaxation_factor
        return (T, x_ref, logalpha, alpha_slope, A, B, hV, CV, hL, CL, 
                conversions, conversion_directions, conversion_slopes)
    
    def _run_inside_out(self, x, algorithm):
        """
        Solve the inner loop of the inside-out algorithm at the given outer
        loop variables (see `_inside_out_parameters`) and set the flow rates 
        and temperatures. All parameters of the inner loop models that are 
        not outer loop variables are fitted here to rigorous properties at 
        the outer loop variables.
        
        """
        reactive = bool(self.stage_reactions)
        N_stages = self.N_stages
        N_chemicals = n = self._N_chemicals
        composition_dependent = 'lle' in algorithm
        stages = self.stages
        bubble_point = self._vlle or self.inside_vle_decomposition == 'bubble point'
        full_condenser = bool( # Not a numpy bool, which cannot start a range without numba
            self._specified_variables[0] in 'BW'
            and self._specified_values[0] == 0
        )
        N_specifications = N_stages - full_condenser
        model = self.outer_loop_parameters == 'model'
        if reactive:
            index = self._reactive_index
            last_conversion = self._conversion[index]
        if model:
            # The outer loop variables are the slopes of the inner loop models. 
            # Their intercepts are such that the models give the properties 
            # kept at the last iteration (see `_inside_out_parameters`).
            T, x_ref, logalpha, logKb, hV, hL = self._inside_point
            N_slopes = (n if composition_dependent else 0) + 3
            N_parameters = N_stages * N_slopes
            parameters = x[:N_parameters].reshape([N_stages, N_slopes])
            B, CV, CL = parameters[:, N_slopes - 3:].T.copy()
            alpha_slope = parameters[:, :n].copy() if composition_dependent else np.zeros((N_stages, n))
            # ln Kb = A + B / T
            A = logKb - B / T
            if algorithm == 'inside out lle/rxn':
                conversions = self._conversion.copy()
                conversion_directions = conversions / (np.sqrt((conversions * conversions).sum(axis=1, keepdims=True)) + 1e-64)
                conversion_slopes = np.zeros((N_stages, n))
                conversion_slopes[index] = x[N_parameters:].reshape([len(index), n])
            alpha_intercept, hV_ref, hL_ref = fit_surrogate_intercepts(
                T, x_ref, logalpha, alpha_slope, hV, CV, hL, CL
            )
        else:
            if bubble_point: N_parameters = N_stages * n
            elif composition_dependent: N_parameters = N_stages * (2 * n + 5)
            else: N_parameters = N_stages * (n + 7)
            parameters = x[:N_parameters].reshape([N_stages, N_parameters // N_stages])
            if reactive: self._conversion[index] = x[N_parameters:].reshape([len(index), n])
            if bubble_point or composition_dependent:
                # The inner loop models are fitted at the given liquid compositions
                (T, x_ref, logalpha, alpha_slope, A, B, hV, CV, hL, CL, conversions, 
                 conversion_directions, conversion_slopes) = self._inside_models(parameters, algorithm)
                alpha_intercept, hV_ref, hL_ref = fit_surrogate_intercepts(
                    T, x_ref, logalpha, alpha_slope, hV, CV, hL, CL
                )
            else:
                # All parameters of the inner loop models are outer loop variables
                alpha_intercept = parameters[:, :n].copy()
                logT, A, B, hV_ref, CV, hL_ref, CL = parameters[:, n:].T.copy()
                T = np.exp(logT)
        # Enthalpies of chemicals that are not in equilibrium are at the given temperatures
        ihV_ref, iCV, ihL_ref, iCL = self._invariable_enthalpy_parameters(T)
        for stage, Ti in zip(stages, T):
            for stream in (stage.partition.outs + stage.outs): stream.T = Ti
        self.update_invariable_enthalpies()
        if reactive:
            feed_flows = self.feed_flows + self.conversion
            bulk_feed = feed_flows.sum()
        else:
            feed_flows = self.feed_flows
            bulk_feed = self._bulk_feed
        
        # First guess of the stripping factors of the inner loop, Sb = Kb * V / L, 
        # at the temperatures and flow rates of the last iteration
        T_stages = np.array([i.T for i in stages])
        V_over_L = np.array([i.B for i in stages])
        logSb = np.log((np.exp(A + B / T_stages) * V_over_L)[full_condenser:])
        args = (
            feed_flows, self._neg_asplit, self._neg_bsplit,
            A, B, hV_ref, CV, hL_ref, CL,
            self._specified_variables, self._specified_values, 
            self._feed_and_invariable_enthalpies, 
            self._top_split, self._bottom_split,
            bulk_feed, full_condenser, self._H_magnitude,
            self._eq_thermo.chemicals.MW.copy(), self.specifications_by_weight,
            self._purity_weights, ihV_ref, iCV, ihL_ref, iCL, self._iV, self._iL,
        )
        # The unknowns are logarithms, so the residuals grow exponentially 
        # with the size of a step. Start from the smallest trust region 
        # (factor=0.1); with the default (100), the first steps are too large 
        # by orders of magnitude and the solver gives up before the trust 
        # region shrinks enough to make any progress.
        options = dict(
            full_output=True, factor=0.1,
            maxfev=self.maxiter * 10, xtol=self.relative_tolerance / 1000,
        )
        if algorithm == 'inside out lle/rxn':
            # Relative volatilities and conversions depend on the liquid composition
            conversion_homotopy = float(self.conversion_homotopy) if self.homotopy_continuation else 1.
            Hf = self._Hf_eq
            N_conversions = N_specifications + N_stages * n
            # First guess of the changes in extent of reaction: the material 
            # reacted in the last inner loop. After a homotopy step, the given 
            # conversions reacted at the last homotopy parameter:
            # last_homotopy * conversions = conversion_homotopy * (conversions + conversion_directions * extent)
            last_homotopy = self._inside_conversion_homotopy or conversion_homotopy
            self._inside_conversion_homotopy = conversion_homotopy
            extents = (
                (last_homotopy - conversion_homotopy) / (conversion_homotopy + 1e-64)
                * np.sqrt((conversions * conversions).sum(axis=1))
            )
            variables, *self._inside_info = fsolve(
                reactive_composition_dependent_surrogate_residuals, 
                np.concatenate([logSb, logalpha.ravel(), extents]), 
                fprime=reactive_composition_dependent_surrogate_jacobian, 
                args=(
                    N_stages, N_chemicals, alpha_intercept, alpha_slope, 
                    self.feed_flows, conversions, conversion_directions, conversion_slopes, x_ref, 
                    conversion_homotopy, Hf, self._neg_asplit, self._neg_bsplit,
                    A, B, hV_ref, CV, hL_ref, CL,
                    self._specified_variables, self._specified_values, 
                    # The heat of reaction is left out of the enthalpy coming in
                    self._feed_and_invariable_enthalpies + (self.conversion * Hf).sum(axis=1), 
                    self._top_split, self._bottom_split,
                    bulk_feed, full_condenser, self._H_magnitude,
                    self._eq_thermo.chemicals.MW.copy(), self.specifications_by_weight,
                    self._purity_weights, ihV_ref, iCV, ihL_ref, iCL, self._iV, self._iL,
                ),
                **options
            )
            logSb = variables[:N_specifications]
            alpha = np.exp(variables[N_specifications:N_conversions].reshape([N_stages, n]))
            self._conversion += conversion_directions * variables[N_conversions:, None]
            feed_flows = self.feed_flows + self.conversion
        elif composition_dependent:
            # Relative volatilities depend on the liquid composition
            variables, *self._inside_info = fsolve(
                composition_dependent_surrogate_residuals, 
                np.concatenate([logSb, logalpha.ravel()]), 
                fprime=composition_dependent_surrogate_jacobian, 
                args=(N_stages, N_chemicals, alpha_intercept, alpha_slope, *args),
                **options
            )
            logSb = variables[:N_specifications]
            alpha = np.exp(variables[N_specifications:].reshape([N_stages, n]))
        else:
            alpha = np.exp(alpha_intercept)
            solver = self.inside_loop_solver
            if solver == 'schubert':
                # The Jacobian is only evaluated at the first guess and updated
                # by Schubert's method (Wang et al., 2020). The unknowns are 
                # logarithms, so the residuals grow exponentially with the size 
                # of a step; stripping factors change by a factor of e at most.
                
                logSb = flx.schubert(
                    surrogate_residuals, logSb, surrogate_jacobian,
                    args=(N_stages, alpha, *args), maxiter=self.inside_maxiter,
                    ytol=self.relative_tolerance / 1000, maxstep=1.,
                    checkiter=False, checkconvergence=False, 
                )
            elif solver == 'hybr':
                alpha = np.exp(alpha_intercept)
                logSb, *self._inside_info = fsolve(
                    surrogate_residuals, logSb, fprime=surrogate_jacobian, 
                    args=(N_stages, alpha, *args), **options
                )
            elif solver == 'trf':
                x0 = logSb
                self._inside_info = least_squares(
                    surrogate_residuals,
                    x0=x0,
                    jac=surrogate_jacobian,
                    bounds=(0, inf),
                    method='trf',
                    maxfev=self.maxiter * 10, 
                    xtol=self.relative_tolerance / 1000,
                    loss='linear',
                    x_scale='jac',
                    tr_solver='lsmr',
                    jac_sparsity=surrogate_jacobian(x0),
                )
                x = self._inside_info.x
            else:
                raise RuntimeError(f'invalid solver {solver!r}')
        Sb = np.zeros(N_stages)
        Sb[full_condenser:] = np.exp(logSb)
        point = Sb_to_point(
            Sb, N_stages, alpha, feed_flows, 
            self._neg_asplit, self._neg_bsplit,
            A, B, N_chemicals
        )
        # The inner loop may fail without finite results; stop before they 
        # reach the stages so that the column keeps the last iteration.
        if not np.isfinite(point).all(): 
            if reactive: self._conversion[index] = last_conversion
            raise RuntimeError('inside-out solver failed to find a solution')
        # Flow rates cannot be negative; the inner loop may not have converged
        point[point < 0] = 0
        self._set_point(point)
    
    # %% Normal simulation
    
    def _phenomena_parameters(self):
        """
        Return the iteration variables of the phenomena-based algorithm as a 
        1d array, estimated at the current flow rates: log separation factors 
        of stages with both phases (except for full condensers), temperatures 
        of all stages (unless phase equilibrium is solved by the bubble point 
        decomposition, stages are always at the bubble point temperature), and the 
        conversions of reactive stages (if any).
        
        """
        reactive = bool(self.stage_reactions)
        stages = self.stages
        if self._has_vle:
            if self.vle_decomposition is None: self.default_vle_decomposition()
            decomp = self.vle_decomposition
            if decomp == 'bubble point':
                self.update_bubble_point()
                # Conversions are relaxed with respect to the given conversions
                if reactive: self.update_reaction_flows()
                self.update_energy_balance_phase_ratios()
                for i in stages: i._update_separation_factors()
                Ts = None
            elif decomp == 'sum rates':
                if 'X' in self._specified_variables or 'Y' in self._specified_variables:
                    raise NotImplementedError(
                        "purity specifications ('X' and 'Y') are not implemented for the "
                        "'sum rates' decomposition; use vle_decomposition='bubble point'"
                    )
                self.update_energy_balance_temperatures()
                self.update_pseudo_vle()
                if reactive: self.update_reaction_flows()
                Ts = np.array([i.T for i in stages])
            else:
                raise NotImplementedError(f'{decomp!r} decomposition not implemented')
        elif self._has_lle:
            self.update_pseudo_lle()
            self.update_energy_balance_temperatures()
            Ts = np.array([i.T for i in stages])
        else:
            raise RuntimeError('unknown equilibrium phenomena')
        
        # Separation factors are bounded: they are 0 for chemicals that stay 
        # in the bottom phase and infinite without a bottom phase
        S = np.array([i.S for i in self._S_stages])
        parameters = [np.log(np.minimum(np.maximum(S, 1e-32), 1e32)).ravel()]
        if Ts is not None: parameters.append(Ts)
        if reactive: parameters.append(self._conversion[self._reactive_index].ravel())
        return np.concatenate(parameters)
    
    def _run_phenomena(self, x):
        """
        Solve the material balances at the given iteration variables of the 
        phenomena-based algorithm and set the flow rates.
        
        """
        n = self._N_chemicals
        stages = self.stages
        NS_stages = self._NS_stages
        end = NS_stages * n
        separation_factors = np.exp(x[:end].reshape([NS_stages, n]))
        if not (self._has_vle and self.vle_decomposition == 'bubble point'):
            start = end
            end += self.N_stages
            for stage, T in zip(stages, x[start:end]):
                if stage.specified_variable == 'T': continue
                partition = stage.partition
                partition.T = T
                for i in (partition.outs + stage.outs): i.T = T
        reactive = bool(self.stage_reactions)
        if reactive:
            index = self._reactive_index
            last_conversion = self._conversion[index]
            self._conversion[index] = x[end:].reshape([len(index), n])
        for stage, S in zip(self._S_stages, separation_factors): stage.S = S
        flows = self.run_mass_balance()
        # The material balances may not have finite results; stop before 
        # they reach the stages so that the column keeps the last iteration.
        if not np.isfinite(flows).all():
            if reactive: self._conversion[index] = last_conversion
            raise RuntimeError('infeasible values in flow rates')
        self.set_flow_rates(flows, self._has_vle)
        if getattr(self, 'tracking', False):
            self._collect_variables('material')
    
    def _run_phenomena_modular(self):
        self._run_sequential()
        stages = self.stages
        xs = np.array([i.x for i in stages])
        ys = np.array([i.y for i in stages])
        Ts = np.array([i.T for i in stages])
        
        # Energy balance
        Vs, Ls = self.estimate_bulk_vapor_and_liquid_flow_rates(xs, ys, Ts)
        Vs = Vs[:, None]
        Ls = Ls[:, None]
        Bs = Vs / Ls
        for i, stage in enumerate(self.stages):
            if stage.specified_variable != 'B': stage.B = Bs[i]
            vap, liq = stage.partition.outs
            if stage.specified_variable != 'T': stage.T = vap.T = liq.T = Ts[i]
        if getattr(self, 'tracking', False):
            self._collect_variables('energy')
        
        for i in self.stages: i._update_separation_factors()
        separation_factors = np.array([i.S for i in self._S_stages])
        self.update_flow_rates(separation_factors, update_B=True)
    
    def _run_sequential(self):
        *stages, last = self.stages
        for i in stages: i._run()
        last._run()
        for i in reversed(stages[1:]): i._run()
    
    def _simultaneous_correction(self, x, method):
        if 'X' in self._specified_variables or 'Y' in self._specified_variables:
            raise RuntimeError(
                "purity specifications ('X' and 'Y') are not implemented for the "
                "'simultaneous correction' algorithm; use the 'inside out' or "
                "'phenomena' algorithms"
            )
        shape = x.shape
        if self._convergence_analysis_mode:
            self._tracked_algorithms.append(
                (self.iter + 1, 'simultaneous correction')
            )
            def f(x):
                x = x.reshape(shape)
                self.iter += 1
                self._tracked_points.append(x.copy())
                return self._residuals(x).flatten()
        else:
            f = lambda x: self._residuals(x.reshape(shape)).flatten()
        jac = lambda x: MESH.create_block_tridiagonal_matrix(*self._jacobian(x.reshape(shape)))
        if method == 'trf':
            self._result = result = least_squares(f,
                x0=x.flatten(),
                jac=lambda x: MESH.create_block_tridiagonal_matrix(*self._jacobian(x.reshape(shape))),
                bounds=(0, inf),
                method='trf',
                max_nfev=self.maxiter,
                xtol=self.tolerance,
                loss='linear',
                x_scale='jac',
                tr_solver='lsmr',
                jac_sparsity=MESH.create_block_tridiagonal_matrix(*self._jacobian(x)),
            )
            x = result.x
        elif method == 'hybr':
            x, *self._simultaneous_correction_info = fsolve(
                f, x.flatten(), fprime=jac, full_output=True, 
                maxfev=self.maxiter, xtol=self.tolerance
            )
        else:
            raise ValueError(f'invalid simultaneous correction method {method!r}')
        x[x < 0] = 0
        x = x.reshape(shape)
        try: result = self._best_result
        except: self._best_result = result
        else:
            r = self._objective(x)
            if result.r < r: x = result.x
            else: self._best_result = IterationResult(x, r)
        return x
    
    
    # %% Initial guess
    
    def hot_start(self):
        ms = self.multi_stream
        feeds = self.ins
        feed_stages = self.feed_stages
        stages = self.stages
        partitions = self.partitions
        N_stages = self.N_stages
        chemicals = self.chemicals
        match ms.phases:
            case ('g', 'l'):
                eq = 'vle'
            case ('L', 'l'):
                eq = 'lle'
            case ('L', 'g', 'l'):
                eq = 'vle' # Detailed vlle not yet implemented
                self._vlle = True
        ms.mix_from(feeds)
        if 'lle' in eq:
            self.top_chemical = top_chemical = self.top_chemical or feeds[1].main_chemical
            for i in partitions: i.top_chemical = top_chemical
        data = self.partition_data
        if data:
            top_chemicals = data.get('extract_chemicals') or data.get('vapor_chemicals', [])
            bottom_chemicals = data.get('raffinate_chemicals') or data.get('liquid_chemicals', [])
            for i in chemicals.light_chemicals:
                i = i.ID
                if i in top_chemicals or i in bottom_chemicals: continue
                top_chemicals.append(i)
            for i in chemicals.heavy_chemicals:
                i = i.ID
                if i in top_chemicals or i in bottom_chemicals: continue
                bottom_chemicals.append(i)
        else:
            top_chemicals = [i.ID for i in chemicals.light_chemicals]
            bottom_chemicals = [i.ID for i in chemicals.heavy_chemicals]
        if eq == 'lle':
            IDs = data['IDs'] if 'IDs' in data else [i.ID for i in ms.lle_chemicals]
        else:
            IDs = data['IDs'] if 'IDs' in data else [i.ID for i in ms.vle_chemicals]
        if self.stage_reactions:
            nonzero = set()
            for rxn in self.stage_reactions.values():
                nonzero.update(rxn.reaction_indices())
            all_IDs = set(IDs)
            all_IDs.update([chemicals.IDs[i] for i in nonzero])
            # Chemicals must stay in the same order as in the property package; 
            # phase equilibrium results (e.g., bubble points) are in that order.
            if len(all_IDs) > len(IDs): IDs = [i for i in chemicals.IDs if i in all_IDs]
        self._IDs = IDs = tuple(IDs)
        self._N_chemicals = N_chemicals = len(IDs)
        self._S_stages = [i for i in stages if not (i.specified_variable in 'BW' and getattr(i, i.specified_variable) == 0)]
        self._NS_stages = len(self._S_stages)
        self._reactive_index = sorted(self.stage_reactions)
        self._eq_index = index = ms.chemicals.get_index(IDs)
        for i in stages: 
            i._eq_index = index
            i._N_chemicals = N_chemicals
        self.feed_flows = feed_flows = np.zeros([N_stages, N_chemicals])
        if self.stage_reactions:
            last_conversion = getattr(self, '_conversion', None)
            self._conversion = conversion = np.zeros_like(feed_flows)
            self._Hf_eq = self.chemicals.Hf[index]
            for i, j in zip(partitions, conversion): i.conversion = j
        self.feed_enthalpies = feed_enthalpies = np.zeros(N_stages)
        for feed, stage in zip(feeds, feed_stages):
            feed_flows[stage, :] += feed.mol[index]
            feed_enthalpies[stage] += feed.H
        self._iter_args = (feed_flows, self._neg_asplit, self._neg_bsplit, self.N_stages)
        self._eq_thermo = self.thermo.subset(IDs)
        self._update_bulk_feed()
        
        # Reformulate flow rate specifications
        self._RF_spec = (
            eq == 'vle'
            and stages[-1].specified_variable == 'F'
            and stages[0].specified_variable in 'BW'
        )
        N_chemicals = len(index)
        if top_chemicals:
            n = len(top_chemicals)
            b = np.ones([N_stages, n])
            c = self._neg_asplit[1:]
            d = np.zeros([N_stages, n])
            for feed, stage in zip(feeds, feed_stages):
                d[stage] += feed.imol[top_chemicals]
            top_flow_rates = MESH.solve_right_bidiagonal_matrix(b, c, d)
            for partition, flows in zip(partitions, top_flow_rates):
                partition.outs[0].imol[top_chemicals] = flows
            self._iVy = top_flow_rates
            self._iV = iV = top_flow_rates.sum(axis=1)
            self._iy = iy = top_flow_rates.copy()
            nonzero = iV != 0
            iy[nonzero] /= iV[nonzero, np.newaxis]
        else:
            self._iy = self._iVy = np.zeros([N_stages, 0])
            self._iV = np.zeros(N_stages)
        if bottom_chemicals:
            a = self._neg_bsplit[:-1]
            n = len(bottom_chemicals)
            b = np.ones([N_stages, n])
            d = np.zeros([N_stages, n])
            for feed, stage in zip(feeds, feed_stages):
                d[stage] += feed.imol[bottom_chemicals]
            bottom_flow_rates = MESH.solve_left_bidiagonal_matrix(a, b, d)
            for partition, b in zip(partitions, bottom_flow_rates):
                partition.outs[1].imol[bottom_chemicals] = b
            self._iLx = bottom_flow_rates
            self._iL = iL = bottom_flow_rates.sum(axis=1)
            self._ix = ix = bottom_flow_rates.copy()
            nonzero = iL != 0
            ix[nonzero] /= iL[nonzero, np.newaxis]
        else:
            self._ix = self._iLx = np.zeros([N_stages, 0])
            self._iL = np.zeros(N_stages)
        if top_chemicals or bottom_chemicals:
            for i in stages:
                for s in i.splitters: s._run()
        other_chemicals = top_chemicals + bottom_chemicals
        self._noneq_index = self.thermo.chemicals.indices(other_chemicals)
        self._noneq_thermo = self.thermo.subset(other_chemicals)
        self._top_thermo = self._noneq_thermo.subset(top_chemicals)
        self._bottom_thermo = self._noneq_thermo.subset(bottom_chemicals)
        N_stages = self.N_stages
        variables = ''
        self._specified_values = values = np.zeros(N_stages)
        invariable_enthalpies = np.zeros(N_stages)
        # Residual of purity specifications (X and Y) given the flow rates of a phase:
        # ((keys - purity) * basis * flow_rates).sum() / (basis * flow_rates).sum()
        # where the keys are 1 for the specified chemicals (0 otherwise) and 
        # the basis is the molecular weights if by weight (1 otherwise). 
        # The purity weights are (keys - purity) * basis.
        self._purity_weights = purity_weights = np.zeros((N_stages, self._N_chemicals))
        IDs = self._IDs
        for n, stage in enumerate(self.stages):
            variable = stage.specified_variable
            variables += variable
            values[n] = value = getattr(stage, variable)
            if variable in 'XY':
                purity_weights[n] = -value
                purity_weights[n, [IDs.index(i) for i in stage.partition.purity_IDs if i in IDs]] += 1.
                if self.specifications_by_weight: purity_weights[n] *= self._eq_thermo.chemicals.MW
        self._feed_and_invariable_enthalpies = invariable_enthalpies + feed_enthalpies
        self._specified_variables = variables
        use_cache = self.use_cache
        if use_cache: 
            try:
                point = self._get_point()
            except:
                use_cache = False
            else:
                use_cache = True
        self._H_magnitude = 100 * sum([i.mixture.Cn('l', i.mol, i.T, i.P) for i in self.ins])
        self.attempt = 0
        self._mean_residual = inf
        self._best_result = empty = IterationResult(None, inf)
        self._point_shape = (N_stages, 2 * N_chemicals + 1)
        if not (use_cache
            and all([i.IDs == IDs for i in partitions])
            and np.isfinite(point).all()):
            for i in partitions: i.IDs = IDs
            if data and 'K' in data: 
                top, bottom = ms
                K = data['K']
                phi = data.get('phi', 0.5)
                if K.ndim == 2:
                    data['phi'] = phi = sep.partition(
                        ms, top, bottom, IDs, K.mean(axis=0), phi,
                        top_chemicals, bottom_chemicals
                    )
                    B = inf if phi == 1 else phi / (1 - phi)
                    T = ms.T
                    for i, Ki in zip(partitions, K): 
                        if i.specified_variable != 'B': i.B = B
                        if i.specified_variable != 'T': i.T = T
                        i.K = Ki
                else:
                    data['phi'] = phi = sep.partition(ms, top, bottom, IDs, K, phi,
                                                      top_chemicals, bottom_chemicals)
                    B = inf if phi == 1 else phi / (1 - phi)
                    T = ms.T
                    for i in partitions: 
                        if i.specified_variable != 'B': i.B = B
                        if i.specified_variable != 'T': i.T = T
                        i.K = K
                for i in self.stages: i._update_separation_factors()
                self.update_flow_rates(np.array([i.S for i in self._S_stages]), update_B=False)
            elif eq == 'lle':
                lle = ms.lle
                T = ms.T
                lle(T, top_chemical=top_chemical)
                K = lle._K
                phi = lle._phi
                B = inf if phi == 1 else phi / (1 - phi)
                y_mol = ms.imol['L', IDs]
                x_mol = ms.imol['l', IDs]
                y = y_mol / y_mol.sum()
                f_gamma = self.thermo.Gamma([chemicals[i] for i in IDs])
                gamma_y = f_gamma(y, T)
                for i in partitions: 
                    i.B = B
                    i.T = T
                    i.K = K
                    i.gamma_y = gamma_y
                    for j in i.outs: j.T = T
                top_flows = np.ones((N_stages, N_chemicals)) * y_mol
                bottom_flows = np.ones((N_stages, N_chemicals)) * x_mol
                self.set_all_flow_rates(top_flows, bottom_flows)
            else:
                if self.stage_reactions:
                    top_flows, bottom_flows = self._reactive_vle_hot_start()
                else:
                    top_flows, bottom_flows = self._vle_hot_start()
                self.set_all_flow_rates(top_flows, bottom_flows)
                # From a first guess, only bubble points are sure to give valid 
                # temperatures; the decomposition is only needed for these runs.
                if self.phenomena_runs_init and not self.stage_reactions:
                    if self.vle_decomposition is None: self.default_vle_decomposition()
                if self.phenomena_runs_init and self.vle_decomposition == 'bubble point' and not self.stage_reactions:
                    parameters = self._phenomena_parameters()
                    for i in range(self.phenomena_runs_init): 
                        self._run_phenomena(parameters)
                        parameters = self._phenomena_parameters()
                for i in range(self.sequential_runs_init): self._run_sequential()
        elif self.stage_reactions:
            # The last solution includes its conversions
            conversion[:] = last_conversion
        record = self.iteration_memory * [empty]
        x = self._get_point()
        if self.early_termination:
            try: error = self._objective(x)
            except: error = 1e6
        else:
            error = 1e6
        record[0] = IterationResult(x, error)
        self._iteration_record = record = deque(record)
        return x
    
    def _flash(self, ms, **kwargs):
        if self._vlle: # Detailed vlle not yet implemented
            ms.vlle(**kwargs)
            ms.imol['l'] += ms.imol['L']
            ms.imol['L'] = 0
        else:
            ms.vle(**kwargs)
    
    def _vle_hot_start(self):
        """
        Set the first guess of vapor-liquid equilibrium stages without 
        reactions and return the top and bottom flow rates of each stage. 
        The mixed feeds are flashed at the stage specifications and the 
        stages in between are interpolated.
        
        """
        ms = self.multi_stream
        stages = self.stages
        N_stages = self.N_stages
        IDs = self._IDs
        N_chemicals = self._N_chemicals
        variables = self._specified_variables
        values = self._specified_values
        flash = self._flash
        stage_specs = self.stage_specifications
        N_specs = len(stage_specs)
        spec_index = list(stage_specs)
        Ps = self.P
        if N_specs <= 1:
            P = Ps[N_stages // 2]
            if N_specs == 0:
                flash(ms, H=ms.H, P=P)
            else:
                ind, = spec_index
                var = variables[ind]
                val = values[ind]
                if var == 'F':
                    var = 'B'
                    val = (1 - val) / val
                elif var in 'XY':
                    var = 'f'
                    val = stages[ind].partition._purity_residual
                flash(ms, **{var: val}, P=P)
                if var == 'f':
                    # The mixture may not meet the purity on its own
                    V = ms.imol['g'].sum() / ms.F_mol
                    if V < 0.05: flash(ms, P=P, V=0.05)
                    elif V > 0.95: flash(ms, P=P, V=0.95)
            L_mol = ms.imol['l', IDs]
            x = L_mol / L_mol.sum()
            V_mol = ms.imol['g', IDs]
            y = V_mol / V_mol.sum()
            K = y / x
            B = V_mol.sum() / L_mol.sum()
            T = ms.T
            for P, stage in zip(Ps, stages):
                partition = stage.partition
                partition.T = T
                if partition.specified_variable != 'B': partition.B = B
                for i in partition.outs: 
                    i.T = T
                    i.P = P
                for j in stage.outs: 
                    j.T = T
                    j.P = P
                partition.K = K
                partition.fgas = np.full(y.size, P)
                partition.P = P
                partition.y = y
                partition.x = x
                for s in partition.outs: s.empty()
            top_flows = np.ones((N_stages, N_chemicals)) * V_mol
            bottom_flows = np.ones((N_stages, N_chemicals)) * L_mol
        else:
            Ts = []
            Fxs = []
            Fys = []
            for i in spec_index:
                var = variables[i]
                val = values[i]
                if var == 'W': var = 'B' # The ratio by weight is a guess of the molar ratio
                if var == 'F':
                    var = 'B'
                    val = (1 - val) / val
                elif var == 'B' and val == 0:
                    val = 1e-3 # Full condenser
                elif var == 'Q' and val < 0:
                    var = 'B'
                    val = 0.05 # Condenser
                elif var == 'Q' and val > 0:
                    var = 'B'
                    val = 0.95 # Reboiler
                elif var in 'XY':
                    var = 'f'
                    val = stages[i].partition._purity_residual
                flash(ms, P=Ps[i], **{var: val})
                # A phase may be missing (or nearly so when the mixture 
                # does not meet a purity on its own)
                V = ms.imol['g'].sum() / ms.F_mol
                if V == 0 or (var == 'f' and V < 0.05):
                    flash(ms, P=Ps[i], V=0.05)
                elif V == 1 or (var == 'f' and V > 0.95):
                    flash(ms, P=Ps[i], V=0.95)
                T = ms.T
                Fxs.append(ms['l'].imol[IDs])
                Fys.append(ms['g'].imol[IDs])
                Ts.append(T)
                if i == 0: ms = ms['l'].copy()
            Ts, Fys, Fxs = MESH.interpolate_missing_variables(
                spec_index, N_stages, Ts, Fys, Fxs
            )
            Fg = Fys.sum(axis=1)
            Fl = Fxs.sum(axis=1)
            Fl[Fl == 0] = 1e-3
            Fg[Fg == 0] = 1e-3
            xs = Fxs / Fl[:, np.newaxis]
            ys = Fys / Fg[:, np.newaxis]
            Bs = Fg / Fl
            # The phase ratio of a stage without vapor (e.g., a full 
            # condenser) is not representative of the stages below it;
            # leave it out of the interpolation.
            B_index = [i for i in spec_index if values[i] != 0 or variables[i] != 'B']
            if B_index: Bs, = MESH.interpolate_missing_variables(B_index, N_stages, Bs[B_index])
            # Specified phase ratios are exact (a full condenser is 0, 
            # not the value used above to flash it).
            for i in spec_index:
                if variables[i] == 'B': Bs[i] = values[i]
            mask = xs == 0
            xs_div = xs.copy()
            xs_div[mask] = 1e-32
            Ks = ys / xs_div
            Ks[mask] = 1e9
            fgas = Ps[:, np.newaxis] * np.ones(ys.shape)
            for i, stage in enumerate(stages): 
                partition = stage.partition
                partition.T = T = Ts[i]
                partition.P = P = Ps[i]
                for j in partition.outs: 
                    j.T = T
                    j.P = P
                for j in stage.outs: 
                    j.T = T
                    j.P = P
                partition.B = Bs[i]
                partition.x = xs[i]
                partition.y = ys[i]
                partition.K = Ks[i]
                partition.fgas = fgas[i]
                # Flows from a previous run may include chemicals 
                # that are no longer fed
                for s in partition.outs: s.empty()
            Vs, Ls = MESH.bulk_vapor_and_liquid_flow_rates_by_phase_ratios(
                Bs, self._neg_asplit, self._neg_bsplit, 
                self._top_split, self._bottom_split, 
                N_stages, self._total_feed_flows, self._bulk_feed,
            )
            top_flows = ys * Vs[:, None]
            bottom_flows = xs * Ls[:, None]
        return top_flows, bottom_flows
    
    def _reactive_vle_hot_start(self):
        """
        Set the first guess of vapor-liquid equilibrium stages with reactions
        as in Wang et al. (2020), at the fraction of the reaction rate where 
        homotopy continuation starts, and return the top and bottom flow 
        rates of each stage.
        
        """
        ms = self.multi_stream
        feeds = self.ins
        feed_stages = self.feed_stages
        stages = self.stages
        partitions = self.partitions
        N_stages = self.N_stages
        IDs = self._IDs
        N_chemicals = self._N_chemicals
        index = self._eq_index
        feed_flows = self.feed_flows
        bulk_feed = self._bulk_feed
        variables = self._specified_variables
        values = self._specified_values
        flash = self._flash
        spec_index = list(self.stage_specifications)
        Ps = self.P
        # Initial values follow Wang et al. (2020). All feeds are
        # mixed and reacted towards chemical equilibrium.
        reactions = self.stage_reactions
        mol = feed_flows.sum(axis=0)
        # Without the last solution, the liquid holdup is that of a new column
        for partition in partitions:
            for s in partition.outs: s.empty()
        self.update_liquid_holdup() # Reaction rates may depend on it
        reactive_stages = self._reactive_index
        fed_stages = [i % N_stages for i in feed_stages]
        reactive_fed_stages = [i for i in fed_stages if i in reactions]
        # The reaction extent is the largest at the reactive
        # stage with a feed that is nearest to the reboiler; 
        # without one, at the reactive stage nearest to a feed.
        if reactive_fed_stages:
            peak = max(reactive_fed_stages)
        else:
            peak = min(reactive_stages, key=lambda n: min([abs(n - i) for i in fed_stages]))
        # Reaction rates may depend on the stage, so they are 
        # evaluated on a liquid that leaves it.
        liquid = tmo.Stream(None, thermo=self.thermo, T=ms.T, P=Ps[peak])
        liquid._source = partitions[peak]
        liquid.imol[IDs] = mol
        equilibrium_conversion = reactions[peak].equilibrium_conversion(liquid)[index]
        # Extents of the other reactive stages decrease away 
        # from the largest, Eqs. (33) and (34)
        first = reactive_stages[0]
        last = reactive_stages[-1]
        n = np.array(reactive_stages)
        attenuation = np.where(
            n < peak, 
            (n - first + 1) / (peak - first + 1)**2, 
            (last - n + 1) / (last - peak + 1)**2,
        )
        attenuation[n == peak] = 0
        # All stages cannot react more than what is fed; the 
        # excess (a multiple of the equilibrium extent) is 
        # taken from the other reactive stages.
        reacted = equilibrium_conversion < 0
        excess = (mol[reacted] / -equilibrium_conversion[reacted]).min() - 1 if reacted.any() else inf
        total = attenuation.sum()
        if total > excess: attenuation *= excess / total
        attenuation[n == peak] = 1
        self._conversion[n] = attenuation[:, None] * equilibrium_conversion
        # The first guess is at the fraction of the reaction rate where 
        # homotopy continuation starts (no reaction at 0)
        self.conversion_homotopy = homotopy = self.homotopy_starting_point if self.homotopy_continuation else 1.
        mol = mol + homotopy * equilibrium_conversion
        mol_reacted = homotopy * self._conversion.sum(axis=1)
        F_mol = mol.sum()
        z = mol / F_mol
        for phase in ms.phases: ms.imol[phase, IDs] = 0
        ms.imol['l', IDs] = mol
        mixture = ms['l'].copy()
        bubble_point = mixture.bubble_point_at_P(Ps[0], IDs)
        dew_point = mixture.dew_point_at_P(Ps[-1], IDs)

        # Temperatures are linear from the bubble point at the 
        # top to the dew point at the bottom (and through any
        # specified temperature or the temperature at which 
        # the mixture meets a specified purity).
        stage_index = np.arange(N_stages)
        variable = np.array(list(variables))
        T_known = variable == 'T'
        Ts = np.where(T_known, values, 0.)
        for i in spec_index:
            i %= N_stages
            if variable[i] not in 'XY': continue
            flash(ms, P=Ps[i], f=stages[i].partition._purity_residual)
            Ts[i] = ms.T
            T_known[i] = True
        if not T_known[0]: Ts[0] = bubble_point.T
        if not T_known[-1]: Ts[-1] = dew_point.T
        T_known[[0, -1]] = True
        Ts = np.interp(stage_index, stage_index[T_known], Ts[T_known])

        # Compositions are those of the vapor and liquid of the
        # mixture at the temperature and pressure of each stage.
        xs = np.zeros((N_stages, N_chemicals))
        ys = xs.copy()
        liquid_fraction = np.zeros(N_stages)
        for i in range(N_stages):
            flash(ms, T=Ts[i], P=Ps[i])
            Fx = ms.imol['l', IDs]
            Fy = ms.imol['g', IDs]
            Fl = Fx.sum()
            Fg = Fy.sum()
            if Fg == 0: # The vapor is that of the bubble point
                xs[i] = z
                ys[i] = mixture.bubble_point_at_P(Ps[i], IDs).y
            elif Fl == 0: # The liquid is that of the dew point
                xs[i] = mixture.dew_point_at_P(Ps[i], IDs).x
                ys[i] = z
            else:
                xs[i] = Fx / Fl
                ys[i] = Fy / Fg
            liquid_fraction[i] = Fl / (Fl + Fg)

        # Bulk flow rates are solved from the total material
        # balances at constant molar overflow. The unknowns are 
        # the vapor and liquid flow rates of each stage (in turns).
        V = 2 * stage_index
        L = V + 1
        A = np.zeros((2 * N_stages, 2 * N_stages))
        b = np.zeros(2 * N_stages)
        neg_asplit = self._neg_asplit
        neg_bsplit = self._neg_bsplit
        # Total material balance:
        # V[i] + L[i] - (1 - bsplit[i-1]) * L[i-1] - (1 - asplit[i+1]) * V[i+1] = feed[i] + reacted[i]
        A[L, V] = 1
        A[L, L] = 1
        A[L[1:], L[:-1]] = neg_bsplit[:-1]
        A[L[:-1], V[1:]] = neg_asplit[1:]
        b[L] = self._total_feed_flows + mol_reacted
        # Constant molar overflow; the liquid from above joins the 
        # liquid fed (and reacted), and a duty vaporizes liquid 
        # at the heat of vaporization of the mixture:
        # L[i] - (1 - bsplit[i-1]) * L[i-1] = liquid_feed[i] + reacted[i] - Q[i] / Hvap
        liquid_feeds = np.zeros(N_stages)
        for feed, stage in zip(feeds, feed_stages):
            if isinstance(feed, tmo.MultiStream):
                liquid_feeds[stage] += feed.imol['l', IDs].sum()
            elif feed.phase == 'l':
                liquid_feeds[stage] += feed.imol[IDs].sum()
        H = self._eq_thermo.mixture.H
        P = Ps[N_stages // 2]
        Hvap = H('g', z, dew_point.T, P) - H('l', z, bubble_point.T, P)
        A[V, L] = 1
        A[V[1:], L[:-1]] = neg_bsplit[:-1]
        b[V] = liquid_feeds + mol_reacted - np.where(variable == 'Q', values, 0.) / Hvap
        # Other specifications replace constant molar overflow
        for i in spec_index:
            i %= N_stages
            var = variable[i]
            val = values[i]
            Vi = V[i]
            Li = L[i]
            if var in 'BW': 
                # Phase ratio (the ratio by weight is a guess of the molar ratio): V[i] = B[i] * L[i]
                A[Vi] = 0
                if val == inf:
                    A[Vi, Li] = 1
                else:
                    A[Vi, Vi] = 1
                    A[Vi, Li] = -val
                b[Vi] = 0
            elif var == 'F':
                # Bottom flow rate relative to the feed
                A[Vi] = 0
                A[Vi, Li] = 1
                if self.specifications_by_weight:
                    b[Vi] = val * self._bulk_feed_wt / (xs[i] * self._eq_thermo.chemicals.MW).sum()
                else:
                    b[Vi] = val * bulk_feed
            elif var in 'TXY' and (i == 0 or i == N_stages - 1):
                # The bottom product is the liquid of the mixture
                # at the specified temperature or purity and the top 
                # product is the vapor (5% to 95% of the mixture)
                A[Vi] = 0
                if i == 0:
                    A[Vi, Vi] = 1
                    b[Vi] = min(max(1 - liquid_fraction[i], 0.05), 0.95) * F_mol
                else:
                    A[Vi, Li] = 1
                    b[Vi] = min(max(liquid_fraction[i], 0.05), 0.95) * F_mol
        flows = np.linalg.solve(A, b)
        # All stages have vapor and liquid, unless specified otherwise
        flows = np.maximum(flows, 1e-3 * bulk_feed)
        Vs = flows[V]
        Ls = flows[L]
        Bs = Vs / Ls
        for i in spec_index:
            var = variable[i]
            val = values[i]
            # A phase ratio of 0 or infinity by weight is the same by mol
            if var == 'B' or (var == 'W' and (val == 0 or val == inf)):
                Bs[i] = val
                if val == inf: Ls[i] = 0
                else: Vs[i] = val * Ls[i]

        mask = xs == 0
        xs_div = xs.copy()
        xs_div[mask] = 1e-32
        Ks = ys / xs_div
        Ks[mask] = 1e9
        fgas = Ps[:, np.newaxis] * np.ones(ys.shape)
        for i, stage in enumerate(stages): 
            partition = stage.partition
            partition.T = T = Ts[i]
            partition.P = P = Ps[i]
            for j in partition.outs: 
                j.T = T
                j.P = P
            for j in stage.outs: 
                j.T = T
                j.P = P
            partition.B = Bs[i]
            partition.x = xs[i]
            partition.y = ys[i]
            partition.K = Ks[i]
            partition.fgas = fgas[i]
            # Flows from a previous run may include chemicals 
            # that are no longer fed
            for s in partition.outs: s.empty()
        top_flows = ys * Vs[:, None]
        bottom_flows = xs * Ls[:, None]
        return top_flows, bottom_flows
    
    # %% Energy balance convergence
    
    def get_energy_balance_temperature_departures(self):
        partitions = self.partitions
        T_specified = [i.specified_variable == 'T' for i in partitions]
        N_stages = self.N_stages
        if any(T_specified):
            Cl = np.zeros(N_stages)
            Cv = Cl.copy()
            Hv = Cl.copy()
            Hl = Cl.copy()
            dT = Cl.copy()
            if bool(self.stage_reactions):
                feed_enthalpies = self.feed_enthalpies - (self.conversion * self._Hf_eq).sum(axis=1)
            else:
                feed_enthalpies = self.feed_enthalpies.copy()
            for i, j in enumerate(partitions):
                top, bottom = j.outs
                Hl[i] = bottom.H
                Hv[i] = top.H
                Cl[i] = bottom.C
                Cv[i] = top.C 
                if not T_specified[i]: continue
                if i != N_stages - 1:
                    feed_enthalpies[i+1] += bottom.H * (1 - self._bottom_split[i])
                if i != 0:
                    feed_enthalpies[i-1] += top.H * (1 - self._top_split[i])
            start = 0
            for i, p in enumerate(partitions):
                if T_specified[i]:
                    end = i
                    if start == end: 
                        start = i + 1
                        continue
                    index = slice(start, end)
                    dT[index] = MESH.temperature_departures(
                        Cv[index], Cl[index], Hv[index], Hl[index], 
                        self._asplit[index], 
                        self._bsplit[index],
                        end - start, feed_enthalpies[index],
                    )
                    start = end + 1
                    end = i + 1
        else:
            Cl = np.zeros(N_stages)
            Cv = Cl.copy()
            Hv = Cl.copy()
            Hl = Cl.copy()
            if bool(self.stage_reactions):
                feed_enthalpies = self.feed_enthalpies - (self.conversion * self._Hf_eq).sum(axis=1)
            else:
                feed_enthalpies = self.feed_enthalpies
            for i, j in enumerate(partitions):
                top, bottom = j.outs
                Hl[i] = bottom.H
                Hv[i] = top.H
                Cl[i] = bottom.C
                Cv[i] = top.C
            dT = MESH.temperature_departures(
                Cv, Cl, Hv, Hl, self._asplit, self._bsplit,
                N_stages, feed_enthalpies
            )
            if not np.isfinite(dT).all():
                dT = MESH.temperature_departures(
                    Cv, Cl, Hv, Hl, self._asplit, self._bsplit,
                    N_stages, feed_enthalpies
                )
        return dT
    
    def update_energy_balance_temperatures(self):
        dTs = self.get_energy_balance_temperature_departures()
        partitions = self.partitions
        for p, dT in zip(partitions, dTs):
            if p.specified_variable != 'T': 
                dT = (1 - p.T_relaxation_factor) * dT
                p.T += dT
                for i in p.outs: i.T += dT
        if getattr(self, 'tracking', False):
            self._collect_variables('energy')
        return dTs
    
    def update_energy_balance_phase_ratios(self):
        stages = self.stages
        xs = np.array([i.x for i in stages])
        ys = np.array([i.y for i in stages])
        Ts = np.array([i.T for i in stages])
        
        # Energy balance
        Vs, Ls = self.estimate_bulk_vapor_and_liquid_flow_rates(xs, ys, Ts)
        Bs = Vs / Ls
        for stage, B in zip(stages, Bs):
            if stage.specified_variable == 'W' and stage.W == 0:
                stage.B = 0
            elif stage.specified_variable != 'B': 
                stage.partition._update_B(B)
        if getattr(self, 'tracking', False):
            self._collect_variables('energy')
    
    def update_invariable_enthalpies(self):
        Hother = self._noneq_thermo.mixture.H
        invariable_enthalpies = np.zeros(self.N_stages)
        other_index = self._noneq_index
        P = self.P
        for n, stage in enumerate(self.stages):
            Pi = P[n]
            partition = stage.partition
            vap, liq = partition.outs
            H_in = sum([
                Hother(i.phase, i.mol[other_index], i.T, Pi)
                + Hother(i.phase, i.mol[other_index], i.T, Pi)
                for i in stage.flat_ins
            ])
            H_out = sum([
                Hother(i.phase, i.mol[other_index], i.T, Pi)
                + Hother(i.phase, i.mol[other_index], i.T, Pi)
                for i in partition.outs
            ])
            invariable_enthalpies[n] += H_out - H_in
        if bool(self.stage_reactions):
            self._feed_and_invariable_enthalpies = invariable_enthalpies + self.feed_enthalpies - (self.conversion * self._Hf_eq).sum(axis=1)
        else:
            self._feed_and_invariable_enthalpies = invariable_enthalpies + self.feed_enthalpies
    
    def estimate_bulk_vapor_and_liquid_flow_rates(self, xs, ys, Ts):
        Hvle = self._eq_thermo.mixture.H
        N_stages = self.N_stages
        stages = self.stages
        self.update_invariable_enthalpies()
        if self.specifications_by_weight:
            MW = self._eq_thermo.chemicals.MW
            feed_flows = self.feed_flows
            if self.stage_reactions:
                feed_flows = feed_flows + self.conversion
            # Already includes the heat of reaction
            feed_and_invariable_enthalpies = self._feed_and_invariable_enthalpies
            total_feed_flows = (feed_flows * MW).sum(axis=1)
            bulk_feed = self._bulk_feed_wt
            L_MWs = (np.array([i.x for i in stages]) * MW).sum(axis=1)
            V_MWs = (np.array([i.y for i in stages]) * MW).sum(axis=1)
            variables = ''
            values = self._specified_values.copy()
            for i, var in enumerate(self._specified_variables):
                if var in 'TXY':
                    # The phase ratio is that of the stage at its specification
                    values[i] = min(stages[i].B, 1e32) # Infinite without a liquid
                    variables += 'B'
                else:
                    variables += var
            V, L = MESH.bulk_vapor_and_liquid_flow_rates(
                np.array([Hvle('l', i.x, i.T, i.P) for i in stages]) / L_MWs, 
                np.array([Hvle('g', i.y, i.T, i.P) for i in stages]) / V_MWs, 
                self._neg_asplit, self._neg_bsplit, 
                self._top_split, self._bottom_split, 
                N_stages, feed_and_invariable_enthalpies, 
                total_feed_flows,
                variables,
                values,
                bulk_feed,
            )
            return V / V_MWs, L / L_MWs
        else:
            if self.stage_reactions:
                feed_flows = self.feed_flows + self.conversion
                total_feed_flows = feed_flows.sum(axis=1)
                bulk_feed = total_feed_flows.sum()
            else:
                total_feed_flows = self._total_feed_flows
                bulk_feed = self._bulk_feed
            # Already includes the heat of reaction
            feed_and_invariable_enthalpies = self._feed_and_invariable_enthalpies
            variables = ''
            values = self._specified_values.copy()
            for i, var in enumerate(self._specified_variables):
                if var in 'TXY':
                    # The phase ratio is that of the stage at its specification
                    values[i] = min(stages[i].B, 1e32) # Infinite without a liquid
                    variables += 'B'
                else:
                    variables += var
            return MESH.bulk_vapor_and_liquid_flow_rates(
                np.array([Hvle('l', i.x, i.T, i.P) for i in stages]), 
                np.array([Hvle('g', i.y, i.T, i.P) for i in stages]), 
                self._neg_asplit, self._neg_bsplit, 
                self._top_split, self._bottom_split, 
                N_stages, feed_and_invariable_enthalpies, 
                total_feed_flows,
                variables,
                values,
                bulk_feed,
            )
    
    # %% Material balance convergence
    
    def set_all_flow_rates(self, top_flows, bottom_flows, feed_flows=None, reactive=None, update_B=False):
        stages = self.stages
        N_stages = self.N_stages
        range_stages = range(N_stages)
        index = self._eq_index
        RF_spec = self._RF_spec
        wt = self.specifications_by_weight
        MW = self._eq_thermo.chemicals.MW
        if reactive is None:
            reactive = bool(self.stage_reactions)
            if reactive: 
                feed_flows = self.feed_flows + self.conversion
            else:
                feed_flows = self.feed_flows
        for i in range_stages:
            stage = stages[i]
            partition = stage.partition
            s_top, s_bot = partition.outs
            t = top_flows[i]
            mask = t < 0
            bulk_t = t.sum()
            if mask.any():
                t[mask] = 0
                tsum = t.sum()
                if tsum: t *= bulk_t / tsum
            b = bottom_flows[i]
            mask = b < 0
            bulk_b = b.sum()
            if bulk_b < 0:
                bottom_flows[i] = bottom_flows[i-1]
                bulk_b = b.sum()
            elif mask.any():
                b[mask] = 0
                bsum = b.sum()
                if bsum != 0: b *= bulk_b / bsum
            for i in stage.splitters: i._run()
            if stage.specified_variable == 'B':
                if stage.B == 0:
                    t[:] = 0
                else:
                    t *= stage.B * bulk_b / bulk_t
            elif stage.specified_variable == 'W':
                if stage.W == 0:
                    t[:] = 0
                else:
                    t *= stage.W * (b * MW).sum() / (t * MW).sum()
            elif RF_spec and i == 1:
                first = stages[0]
                second = stage
                last = stages[-1]
                if wt:
                    total_feed_flows = (feed_flows * MW).sum(axis=1)
                    F_feed = self._bulk_feed_wt
                    top_bulk_feed = total_feed_flows[0]
                    F_bot = last.F * F_feed
                    F_dist = F_feed - F_bot
                    if first.W == 0:
                        F_reflux = F_dist * (1 - first.bottom_split) / first.bottom_split
                    else:
                        F_reflux = F_dist / first.W
                    F_second_vap = (F_reflux + F_dist - top_bulk_feed) / (1 - second.top_split) / (second.y * MW).sum()
                    F_second_liq = bulk_b
                    second.B = F_second_vap / F_second_liq # By mol
                    bottom_flows[-1] *= F_bot / (bottom_flows[-1] * MW).sum()
                    t *= F_second_vap / bulk_t
                else:
                    if reactive:
                        total_feed_flows = feed_flows.sum(axis=1)
                        F_feed = total_feed_flows.sum()
                        top_bulk_feed = total_feed_flows[0]
                    else:
                        F_feed = self._bulk_feed
                        top_bulk_feed = self._top_bulk_feed
                    F_bot = last.F * F_feed
                    F_dist = F_feed - F_bot
                    if first.B == 0:
                        F_reflux = F_dist * (1 - first.bottom_split) / first.bottom_split
                    else:
                        F_reflux = F_dist / first.B
                    F_second_vap = (F_reflux + F_dist - top_bulk_feed) / (1 - second.top_split)
                    F_second_liq = bulk_b
                    second.B = F_second_vap / F_second_liq
                    bottom_flows[-1] *= F_bot / bottom_flows[-1].sum()
                    t *= F_second_vap / bulk_t
            elif update_B and not stage.wt:
                stage.B = bulk_t / bulk_b # By mol
            s_top.mol[index] = t
            s_bot.mol[index] = b
    
    def set_flow_rates(self, bottom_flows, update_B=True):
        feed_flows = self.feed_flows
        reactive = bool(self.stage_reactions)
        if reactive: feed_flows = feed_flows + self.conversion
        top_flows = MESH.top_flows_mass_balance(
            bottom_flows, feed_flows, self._asplit, self._bsplit, 
            self.N_stages
        )
        f = PhasePartition.F_relaxation_factor
        if f != 0: raise NotImplementedError('F relaxation factor')
        self.set_all_flow_rates(top_flows, bottom_flows, feed_flows, reactive, update_B=update_B)
    
    def run_mass_balance(self):
        S = np.array([i.S for i in self.stages])
        feed_flows, *args = self._iter_args
        if self.stage_reactions:
            feed_flows = self.feed_flows + self.conversion
        return MESH.bottom_flow_rates(S, feed_flows, *args)
       
    def update_mass_balance(self):
        self.set_flow_rates(self.run_mass_balance())
    
    def update_flow_rates(self, separation_factors, update_B=True):
        if separation_factors.min() < 0:
            S = separation_factors
            S_old = np.array([i.S for i in self._S_stages])
            # S * x + (1 - x) * S_old = 0
            # S * x + S_old - x * S_old = 0
            # S_old + x * (S - S_old) = 0
            # x = S_old / (S_old - S)
            denominator = S_old - S
            denominator[denominator == 0] = 1
            x = S_old / denominator
            x = 0.1 * (x[(x < 1) & (x > 0)]).min()
            separation_factors = S * x + (1 - x) * S_old
        for stage, S in zip(self._S_stages, separation_factors): stage.S = S
        flows = self.run_mass_balance()
        if not np.isfinite(flows).all():
            raise RuntimeError('infeasible values in flow rates')
        self.set_flow_rates(flows, update_B)
        if getattr(self, 'tracking', False):
            self._collect_variables('material')
    
    # %% Phenomena convergence
    
    def update_bubble_point(self):
        stages = self.stages
        P = self.P
        for n, stage in enumerate(stages):
            partition = stage.partition
            partition._run_decoupled_KTvle(P=P[n])
            T = partition.T
            for i in (partition.outs + stage.outs): i.T = T
        if getattr(self, 'tracking', False):
            self._collect_variables('vle_phenomena')
    
    def update_reaction_flows(self, relaxation_factor=None):
        self.update_liquid_holdup() # Finds liquid volume at each stage
        partitions = self.partitions
        for n in self.stage_reactions:
            partitions[n]._run_decoupled_reaction(relaxation_factor=relaxation_factor)
        if getattr(self, 'tracking', False):
            self._collect_variables('reaction_phenomena')
    
    def update_pseudo_lle(self):
        stages = self.stages
        if 'K' in self.partition_data:
            for i in self.stages:
                i.K = i.partition.partition_data['K']
            self.update_mass_balance()
        else:
            stages = self._S_stages
            def psuedo_equilibrium(flow_rates):
                self.set_flow_rates(flow_rates, update_B=False)
                for n, i in enumerate(stages): 
                    i.partition._run_decoupled_Kgamma()
                    i._update_separation_factors()
                return self.run_mass_balance()
            
            separation_factors = flx.fixed_point(
                psuedo_equilibrium, self.run_mass_balance(), 
                xtol=self.tolerance,
                rtol=self.relative_tolerance,
                checkiter=False,
                checkconvergence=False,
            )
        for i in stages: 
            mixer = i.mixer
            partition = i.partition
            mixer.outs[0].mix_from(mixer.ins, energy_balance=False)
            partition._run_decoupled_B()
            i._update_separation_factors()
        separation_factors = np.array([i.S for i in stages])
        self.update_flow_rates(separation_factors, update_B=False)
        if getattr(self, 'tracking', False):
            self._collect_variables('lle_phenomena')
    
    def update_pseudo_vle(self):
        P = self.P
        if 'K' not in self.partition_data:
            for n, i in enumerate(self.stages):
                mixer = i.mixer
                mixer.outs[0].mix_from(mixer.ins, energy_balance=False)
                i.partition._run_decoupled_Kfgas(P=P[n])
                i._update_separation_factors()
        if getattr(self, 'tracking', False):
            raise NotImplementedError('tracking sum rates decomposition not implemented')
        
# %% Convergence analysis

    def stream_table(self):
        data = []
        IDs = self.stages[0].partition.IDs
        for i in self.stages:
            top, bottom = i.outs
            data.append([i.T, i.P, *top.imol[IDs], *bottom.imol[IDs]])
        columns = pd.MultiIndex.from_tuples([
            ('T', ''),
            ('P', ''),
            *[('g', i) for i in IDs],
            *[('l', i) for i in IDs],
        ])
        index = list(range(self.N_stages))
        return pd.DataFrame(data, index, columns)

    def convergence_analysis(
            self, 
            iterations=None, 
            timelimit=None,
            algorithm=None, 
            x0=None, 
            fillsteps=1,
            yticks=None,
            xticks=None,
            method=None,
            plot=True,
            verbose=True,
            solver_kwargs=None,
            legend=True,
        ):
        if solver_kwargs is None: solver_kwargs = {}
        unit_algorithms = self.algorithms
        unit_methods = self.methods
        if algorithm is None:
            pass
        elif not isinstance(algorithm, str):
            # The unit is run with these algorithms (as with its own)
            self.algorithms = tuple(algorithm)
            if method is None:
                self.methods = [self.default_methods[i] for i in self.algorithms]
            elif isinstance(method, str):
                self.methods = len(algorithm) * (method,)
            else:
                self.methods = method
            algorithm = None
        else:
            algorithm = algorithm_name(algorithm)
            if algorithm not in self.available_algorithms:
                raise ValueError(f'invalid algorithm {algorithm!r}')
        x0 = self.hot_start() if x0 is None else x0
        self._set_point(x0)
        if iterations is None: 
            # The unit stops by itself when it is run with its algorithms
            iterations = inf if algorithm is None else self.maxiter
        self._convergence_analysis_mode = True
        self._timer = timer = bst.Timer(limit=timelimit)
        timer.start()
        try:
            self._tracked_points = points = [self._get_point()]
            self._tracked_algorithms = algorithms = []
            self._tracked_homotopy = homotopy = []
            if algorithm is None:
                self._run()
            elif algorithm == 'simultaneous correction':
                shape = x0.shape
                self.iter = 0
                def f(x):
                    x = x.reshape(shape)
                    self.iter += 1
                    points.append(x.copy())
                    rs = self._residuals(x).flatten()
                    self._timer.measure()
                    return rs
                
                if method is None: method = 'hybr'
                if method == 'trf':
                    least_squares(f,
                        x0=x0.flatten(),
                        jac=lambda x: MESH.create_block_tridiagonal_matrix(*self._jacobian(x.reshape(shape))),
                        bounds=(0, inf),
                        method='trf',
                        max_nfev=iterations,
                        x_scale='jac',
                        tr_solver='lsmr',
                        jac_sparsity=MESH.create_block_tridiagonal_matrix(*self._jacobian(x0)),
                    )
                elif method == 'hybr':
                    jac = lambda x: MESH.create_block_tridiagonal_matrix(*self._jacobian(x.reshape(shape)))
                    try: fsolve(f, x0.flatten(), fprime=jac, maxfev=iterations, xtol=1e-64)
                    except: pass
                else:
                    raise ValueError('invalid method')
            else:
                self.iter = 0
                f = self._iter
                if method is None: method = self.default_methods[algorithm]
                if method not in self.iterative_solvers:
                    raise ValueError('unknown method')
                solver = self.iterative_solvers[method]
                solver_kwargs = {**self.method_options[method], **solver_kwargs}
                args = (algorithm, verbose)
                maxiter = iterations - 1
                if self.homotopy_continuation:
                    xtol = self.tolerance
                    rtol = self.relative_tolerance
                    try: 
                        self._homotopy_continuation(
                            x0, solver, args,
                            maxiter=int(maxiter / self.homotopy_continuation_steps), 
                            xtol=xtol, rtol=rtol, 
                            checkconvergence=False, 
                            checkiter=False,
                            **solver_kwargs
                        )
                    except RuntimeError: 
                        pass # Points are tracked up to the last step
                else:
                    try:
                        x = solver(
                            f, self._iteration_variables(x0, algorithm), xtol=0, 
                            maxiter=maxiter, 
                            checkconvergence=False, 
                            checkiter=False,
                            args=args,
                            **solver_kwargs
                        )
                    except:
                        pass
        except timer.TimesUpError:
            pass
        finally:
            self.algorithms = unit_algorithms
            self.methods = unit_methods
            self._convergence_analysis_mode = False
            self._best_result = empty = IterationResult(None, inf)
            self._iteration_record = deque(self.iteration_memory * [empty])
            self._mean_residual = inf
            
        iterations = min(len(points) - 1, iterations)
        points = np.array(points)
        corrections = np.diff(points, axis=0)
        stepsize = 1 / fillsteps
        shape = (iterations, fillsteps)
        residuals = np.zeros(shape)
        iteration = np.zeros(shape)
        f = self._objective
        for i in range(iterations):
            x0 = points[i]
            dx = corrections[i]
            for j in range(fillsteps):
                t = j * stepsize
                x = x0 + t * dx
                iteration[i, j] = i + t
                residuals[i, j] = f(x)
        iteration = iteration.flatten()
        log_residual = np.log(residuals.flatten())
        if plot:
            fig = plt.figure()
            GG_colors = bst.utils.GG_colors.wheel()
            if homotopy: 
                # Only one algorithm is run with homotopy continuation
                start_marks, homotopy = zip(*homotopy)
                end_marks = [*start_marks[1:], iterations]
                for start, end, h, c in zip(start_marks, end_marks, homotopy, GG_colors):
                    plt.axvline(start, color=c.RGBn, zorder=-1)
                    plt.scatter(
                        iteration[start:end],
                        log_residual[start:end],
                        color=c.RGBn,
                        label=f'{h:.3g} of reaction rate',
                    )
            elif algorithms:
                start_marks, algorithms = zip(*algorithms)
                end_marks = [*start_marks[1:], iterations]
                for start, end, alg, c in zip(start_marks, end_marks, algorithms, GG_colors):
                    plt.axvline(start, color=c.RGBn, zorder=-1)
                    plt.scatter(
                        iteration[start:end],
                        log_residual[start:end],
                        color=c.RGBn,
                        label=alg,
                    )
            else:
                plt.scatter(
                    iteration,
                    log_residual,
                    color=GG_colors[0].RGBn,
                )
            if yticks is not None: 
                plt.yticks(yticks)
                lb, ub = yticks[0], yticks[-1]
                plt.ylim([lb, ub])
            else:
                lb, ub = plt.ylim()
            if xticks is not None:
                plt.xticks(xticks)
                plt.xlim([xticks[0], xticks[-1]])
            plt.xlabel('Iteration')
            plt.ylabel('log residual')
            if legend: plt.legend()
        time = np.array(timer.record)
        N = min(time.size, iteration.size, log_residual.size)
        return ResidualProfile(time[:N], iteration[:N], log_residual[:N])
            
            
        
        
        
    
