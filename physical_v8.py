"""Operationally admissible reductions for unresolved quantum corrections.

No function receives a held-out target. Bounds are model-family scenario
bounds, not statistical confidence intervals. Q/C labels indicate the
underlying radiative/nonradiative hypotheses, not quantum speedup.
"""
import math
import numpy as np
from scipy.optimize import brentq
from physical_v6 import R
from physical_v7 import isotope_occupancy, mixed_population

def dna_partial_identification(p_mixed, x, shifts, T):
    """Profile over all independently unresolved H tautomer fractions.

    A single H-rich total population does not fix the latent branch
    composition. Return the range supported by the conditional odds
    model and a sign-gated neutral point if the D/H direction is not
    determined. The fallback is a prediction policy, NOT a fit to D.
    """
    if not 0<p_mixed<1 or not 0<=x<1 or T<=0:
        raise ValueError('invalid population, fraction or temperature')
    shifts=np.asarray(shifts,dtype=float)
    if shifts.shape!=(2,) or not np.all(np.isfinite(shifts)):
        raise ValueError('exactly two finite branch shifts required')
    def target(w):
        ph=brentq(lambda h:mixed_population(h,x,shifts,w,T)-p_mixed,1e-14,1-1e-14,xtol=1e-15)
        return isotope_occupancy(ph,shifts,w,T)
    # Shift multiplier is affine in w; p_D is monotone in it at fixed
    # mixture p. Endpoints therefore give exact profile extremes.
    lo,hi=sorted([target(0.),target(1.)])
    sign_unresolved=lo<=p_mixed<=hi
    # Do not select a direction unsupported across admissible states.
    # If one sign is resolved, return geometric log-odds midpoint.
    if sign_unresolved:
        central=p_mixed
    else:
        odds=math.sqrt(lo/(1-lo)*hi/(1-hi))
        central=odds/(1+odds)
    return central,lo,hi,sign_unresolved

def normalized_yield_radiative(y0,r,K,a):
    """Radiative suppression with saturable modification fraction."""
    if not 0<y0<1 or r<0 or K<0 or not 0<=a<1:
        raise ValueError('invalid radiative model parameters')
    if r==0:return 1.
    af=a*r/(K+r)
    return (1-af)/(1-y0*af)

def normalized_yield_nonradiative(y0,r,Kc,b):
    """Matched saturable nonradiative enhancement."""
    if not 0<y0<1 or r<0 or Kc<0 or b<0:
        raise ValueError('invalid nonradiative model parameters')
    if r==0:return 1.
    return 1/(1+(1-y0)*b*r/(Kc+r))

def radiative_parameters(Kc,b):
    """Exact inverse reparametrization of the two saturable laws."""
    return Kc/(1+b),b/(1+b)

def optical_partial_identification(anchor_yield, anchor_ratio, anchor_r, target_yield, target_r):
    """Profile unknown saturation scale Kc≥0 after one measured dose.

    The anchor determines B=b*r0/(Kc+r0); for r≥r0 the target
    B lies between B and B*r/r0, and conversely for r<r0.
    No simulation modification fraction is equated to a molar ratio.
    Geometric midpoint minimizes worst-case absolute log prediction error.
    Both mechanisms have the same admissible family via reparametrization.
    """
    if not 0<anchor_yield<1 or not 0<target_yield<1 or not 0<anchor_ratio<=1 or anchor_r<=0 or target_r<0:
        raise ValueError('invalid optical anchor or target condition')
    if target_r==0:return 1.,1.,1.,0.
    B=(1/anchor_ratio-1)/(1-anchor_yield)
    lo,hi=sorted([1/(1+(1-target_yield)*B),1/(1+(1-target_yield)*B*target_r/anchor_r)])
    center=math.sqrt(lo*hi)
    return center,lo,hi,B
