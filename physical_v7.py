"""V7 reduced mechanisms. No target values, fitting criteria or IO in kernels."""
import math
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import eigvalsh
from itertools import product
from physical_v6 import R, MASS, softplus_log_correction

def parallel_isotope_ratio(ratios, weights):
    """Parallel H-reactive channels: KIE = (sum w / KIE_j)^-1.
    Weights are fractions of total H-rate, not equilibrium populations."""
    ratios,weights=np.asarray(ratios),np.asarray(weights)
    if np.any(ratios<=0) or np.any(weights<0) or not np.isclose(weights.sum(),1):
        raise ValueError('positive ratios; normalized nonnegative H flux weights required')
    return 1/np.sum(weights/ratios,axis=-1)

def fractionation_inventory(T,x,reactant,ts,cr,ct,gate,quantum,penalty=1.,solvent=3400.):
    """Exact mixed-isotope sum. Shared reactant isotope equilibrium; Q uses
    harmonic stable-mode TS correction, C uses effective per-site penalty.
    Frequency vectors are a scenario, not a computed PTC Hessian."""
    reactant=np.asarray(reactant,float);ts=np.asarray(ts,float); n=len(reactant)
    if not 0<=x<=1 or not 0<=gate<1:raise ValueError('invalid mole or gate fraction')
    def logpart(freq,coupling,m):
        K=np.outer(freq,freq)*((1-coupling)*np.eye(n)+coupling*np.ones((n,n)))
        nu=np.sqrt(eigvalsh(K/np.sqrt(m[:,None]*m[None,:])))
        return float(np.sum(softplus_log_correction(nu,T)))
    base_r=logpart(reactant,cr,np.ones(n));base_t=logpart(ts,ct,np.ones(n))
    solvent_d=float(softplus_log_correction(solvent/math.sqrt(MASS),T)-softplus_log_correction(solvent,T))
    weights=[];values=[]
    for state in product((0,1),repeat=n):
        j=sum(state); prob=x**j*(1-x)**(n-j)
        if prob==0:continue
        m=1+(MASS-1)*np.asarray(state)
        lr=logpart(reactant,cr,m)-base_r
        lt=logpart(ts,ct,m)-base_t
        weights.append(math.log(prob)+lr-j*solvent_d)
        local=math.exp(lt-lr) if quantum else penalty**j
        local/=math.sqrt(np.mean(m))
        eta=1+x*(1.107/.8903-1)
        values.append(1/(gate*eta+(1-gate)/local))
    w=np.exp(np.asarray(weights)-logsumexp(weights))
    return float(w@values)

def optical_ratio(concentration,k,network_ratio=1.):
    """Fixed literature-informed network response multiplied by a shared
    collisional-loss term; C sets network_ratio=1. Not original MD."""
    return network_ratio/(1+k*concentration)

def isotope_occupancy(pop_h, delta_free, weight_g, T):
    """Pure H to pure D odds, conditional on H-tautomer branch weights.
    delta_free = (D-H) corrections for G.T* and G*.T. A common offset
    may change both odds; neither branch weight nor offset is learned
    from the held-out D measurement."""
    odds=pop_h/(1-pop_h)
    shift=(1-weight_g)*math.exp(-delta_free[0]/(R*T))+weight_g*math.exp(-delta_free[1]/(R*T))
    return odds*shift/(1+odds*shift)

def mixed_population(p_h,x,delta_free,weight_g,T):
    return (1-x)*p_h+x*isotope_occupancy(p_h,delta_free,weight_g,T)

def apparent_forward_wait(ks,ps,kt,pt,kds,pds,pdt,x,eta):
    """Exact condition-level shared serial waiting-time transfer.
    All target D quantities except the *predicted* pdt are withheld."""
    tau=1/(kds*pds)+eta/(1+x*(eta-1))*(1/(kt*pt)-1/(ks*ps))
    if tau<=0:raise ValueError('nonpositive wait')
    return 1/(tau*pdt)
