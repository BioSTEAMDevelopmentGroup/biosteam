# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Maximum allowable stress and modulus of elasticity of pressure vessel 
materials at the design temperature.

References
----------
.. [1] Seider, W. D., Lewin,  D. R., Seader, J. D., Widagdo, S., Gani, R.,
    & Ng, M. K. (2017). Product and Process Design Principles. Wiley.
    Cost Accounting and Capital Cost Estimation (Chapter 16)
.. [2] Sinnott, R., & Towler, G. (2020). Chemical Engineering Design (6th ed.).
    Butterworth-Heinemann. Mechanical Design of Process Equipment (Chapter 13)
.. [3] Special Metals Corporation. Nickel 200 & 201 (technical bulletin).
.. [4] Special Metals Corporation. Nickel alloy handbook.
.. [5] Carpenter Technology Corporation. CP Titanium Grade 2 (datasheet).

"""
import numpy as np
from warnings import warn
from ...exceptions import DesignWarning

__all__ = ('maximum_allowable_stresses',
           'moduli_of_elasticity',
           'vessel_material_properties')

#: Temperatures [°F] and maximum allowable stresses [psi] of each grade of 
#: vessel material. The first grade of each material is the default.
maximum_allowable_stresses = {
    'Carbon steel': {
        'SA-285 grade C': ( # [1]_
            np.array([-20., 650.]),
            np.array([13750., 13750.]),
        ),
        'A285 grade A': ( # [2]_
            np.array([100., 300., 500., 700., 900.]),
            np.array([12900., 12900., 12900., 11500., 5900.]),
        ),
        'A515 grade 60': ( # Killed carbon steel [2]_
            np.array([100., 300., 500., 700., 900.]),
            np.array([17100., 17100., 17100., 14300., 5900.]),
        ),
    },
    'Low-alloy steel': {
        'SA-387B': ( # 1% Cr and 0.5% Mo [1]_
            np.array([-20., 650., 700., 750., 800., 850., 900.]),
            np.array([15000., 15000., 15000., 15000., 14750., 14200., 13100.]),
        ),
        'A387 grade 22': ( # [2]_
            np.array([100., 300., 500., 700., 900.]),
            np.array([17100., 16600., 16600., 16600., 13600.]),
        ),
    },
    'Stainless steel 304': {
        '304': ( # [2]_
            np.array([100., 300., 500., 700., 900.]),
            np.array([20000., 15000., 12900., 11700., 10800.]),
        ),
    },
    'Stainless steel 316': {
        '316': ( # [2]_
            np.array([100., 300., 500., 700., 900.]),
            np.array([20000., 15600., 13300., 12100., 11500.]),
        ),
    },
}

#: Temperatures [°F] and moduli of elasticity [10^6 psi] of vessel materials.
moduli_of_elasticity = {
    'Carbon steel': ( # [1]_
        np.array([-20., 200., 400., 650.]),
        np.array([30.2, 29.5, 28.3, 26.0]),
    ),
    'Low-alloy steel': ( # [1]_
        np.array([-20., 200., 400., 650., 700., 800., 900.]),
        np.array([30.2, 29.5, 28.6, 27.0, 26.6, 25.7, 24.5]),
    ),
    'Nickel-200': ( # [3]_
        np.array([78., 200., 400., 600., 800., 1000.]),
        np.array([29.7, 29.1, 28.3, 27.4, 26.4, 25.2]),
    ),
    'Incoloy-825': ( # At room temperature [4]_
        np.array([70.]),
        np.array([28.3]),
    ),
    'Titanium': ( # Grade 2 at room temperature [5]_
        np.array([70.]),
        np.array([15.0]),
    ),
}

def vessel_material_properties(unit, material, grade, T):
    """
    Return the maximum allowable stress [S; in psi] and the modulus of 
    elasticity [M; in 10^6 psi] of a vessel material at the design 
    temperature, which is taken as 50 °F above the operating temperature [1]_.
    
    Parameters
    ----------
    unit : Unit
        Unit operation with the vessel (source of warnings).
    material : str
        Vessel material.
    grade : str or None
        Grade of the vessel material. If None, the first grade available
        for the material is used.
    T : float
        Highest operating temperature [K].
    
    Notes
    -----
    Values are interpolated between tabulated temperatures. Materials without 
    data assume a maximum allowable stress of 15,000 psi (as in the examples 
    of [1]_) and the modulus of elasticity of carbon steel.
    
    Examples
    --------
    >>> S, M = vessel_material_properties(None, 'Carbon steel', None, 350.)
    >>> S, round(M, 2)
    (13750.0, 29.38)
    >>> S, M = vessel_material_properties(None, 'Stainless steel 316', '316', 450.)
    >>> round(S), round(M, 2)
    (14446, 28.3)
    
    """
    Td = T * 1.8 - 459.67 + 50. # Design temperature [°F]
    if material in maximum_allowable_stresses:
        grades = maximum_allowable_stresses[material]
        if grade is None: 
            grade = next(iter(grades))
        elif grade not in grades:
            raise ValueError(
                f"grade {grade!r} is not available for {material.lower()}; "
                f"valid grades are {list(grades)}"
            )
        Ts, Ss = grades[grade]
        if Td > Ts[-1]:
            warn(
                DesignWarning.from_source(
                    unit, 
                    f"design temperature ({Td:.0f} °F) is above the highest "
                    f"temperature ({Ts[-1]:.0f} °F) with a maximum allowable "
                    f"stress for {material.lower()} ({grade}); the stress at "
                    "the highest temperature is assumed"
                ),
                stacklevel=3,
            )
        S = np.interp(Td, Ts, Ss)
    elif grade is None:
        S = 15000.
    else:
        raise ValueError(f"no grades are available for {material.lower()}")
    Ts, Ms = moduli_of_elasticity.get(material) or moduli_of_elasticity['Carbon steel']
    M = np.interp(Td, Ts, Ms)
    return float(S), float(M)
