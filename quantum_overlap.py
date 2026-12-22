"""Reduced nonadiabatic proton vibrational overlap; not full ab initio PCET.
Rate = common environmental factor * squared harmonic overlap.
For fixed force constant, inverse oscillator length squared scales as sqrt(m).
Gaussian distance sampling is analytical; no target temperatures fitted.
"""
import numpy as np
from scipy.constants import physical_constants, proton_mass, h,c,k, R
from scipy.special import roots_hermitenorm
MD=physical_constants['deuteron mass'][0]
SQRT_MASS=float(np.sqrt(MD/proton_mass))
R_KCAL=R/4184.

def variance_ratio(T,T0,omega_cm):
    """Harmonic donor-acceptor mode, quantum thermal variance normalized at T0."""
    T=np.asarray(T,dtype=float)
    if omega_cm<=0: raise ValueError('positive wavenumber required')
    theta=h*c*100*omega_cm/(2*k)
    return np.tanh(theta/T0)/np.tanh(theta/T)

def log_overlap(q,g,sampling):
    return -.5*np.log1p(q*sampling)-g*q/(1+q*sampling)

def fit_action(K0,sampling0=0.,mass_ratio=SQRT_MASS):
    q=mass_ratio
    denom=q/(1+q*sampling0)-1/(1+sampling0)
    g=(np.log(K0)-.5*np.log((1+q*sampling0)/(1+sampling0)))/denom
    if g<0: raise ValueError('nonpositive overlap action')
    return float(g)

def quantum_kie(T,T0,K0,sampling0=0.,omega_cm=300.):
    g=fit_action(K0,sampling0)
    s=sampling0*variance_ratio(T,T0,omega_cm)
    return np.exp(log_overlap(1.,g,s)-log_overlap(SQRT_MASS,g,s))

def classical_kie(T,T0,K0):
    """Same KIE calibration, fixed classical harmonic prefactor, empirical barrier shift."""
    T=np.asarray(T,dtype=float)
    return SQRT_MASS*np.exp(np.log(K0/SQRT_MASS)*T0/T)

def classical_activation_shift(T0,K0):return R_KCAL*T0*np.log(K0/SQRT_MASS)

def arrhenius_H(T,T0,k0,Ea):
    return k0*np.exp(-Ea/R_KCAL*(1/np.asarray(T,dtype=float)-1/T0))

def overlap_quadrature(q,g,sampling,order=128):
    """Independent Gaussian integration of E[exp(-q*(sqrt(g)+sqrt(s/2)*Z)^2)]."""
    z,w=roots_hermitenorm(order)
    return np.dot(w,np.exp(-q*(np.sqrt(g)+np.sqrt(sampling/2)*z)**2))/np.sqrt(2*np.pi)
