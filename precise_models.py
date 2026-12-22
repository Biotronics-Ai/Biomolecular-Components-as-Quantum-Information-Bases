"""Stable energy-resolved scattering and detailed-balance rate models.
All rate parameters are effective: they are not molecular PES measurements.
"""
import math
import numpy as np
from functools import lru_cache
from scipy.constants import elementary_charge as EC, Boltzmann as KB, h, hbar, proton_mass as MH, physical_constants
from scipy.integrate import quad
from scipy.special import expit
from scipy.optimize import brentq
MD = physical_constants["deuteron mass"][0]
A = 1e-10
def logsinh(x):
    if x == 0: return -math.inf
    if x < 1e-4: return math.log(x)+math.log1p(x*x/6)
    return x+math.log(-math.expm1(-2*x))-math.log(2)

def logcosh(x):
    return abs(x)+math.log1p(math.exp(-2*abs(x)))-math.log(2)

def square_probability(E,V,L,m):
    """Exact equal-asymptote finite rectangular barrier; all energies eV."""
    if E <= 0: return 0.
    q = L*A*math.sqrt(2*m*EC*abs(E-V))/hbar
    if abs(E-V) < 1e-12:
        return 1/(1+m*EC*V*(L*A)**2/(2*hbar*hbar))
    # q^2 cancels |E-V| near threshold; sin resonances retained.
    if E < V:
        logshape=2*logsinh(q)-2*math.log(q) if q>0 else 0.
    else:
        z=math.sin(q)/q if q>0 else 1.
        if z==0: return 1.
        logshape=2*math.log(abs(z))
    return float(expit(-(math.log(m*EC*V*V*(L*A)**2/(2*hbar*hbar*E))+logshape)))

def eckart_probability(E,V,L,m,delta=0.):
    """Exact asymmetric Eckart potential; length L is logistic scale, not full width.
    V is forward height, delta is product-reactant plateau energy.
    """
    if E <= max(delta,0): return 0.
    if V <= max(delta,0) or L<=0: raise ValueError("invalid barrier")
    b=(math.sqrt(V)+math.sqrt(V-delta))**2
    c=2*math.pi*L*A*math.sqrt(2*m*EC)/hbar
    u=c*math.sqrt(E); v=c*math.sqrt(E-delta)
    z=2*m*EC*b*(L*A)**2/hbar**2-.25
    if z>=0:
        logden=np.logaddexp(logcosh(u+v),logcosh(2*math.pi*math.sqrt(z)))
        lognum=math.log(2)+logsinh(u)+logsinh(v)
        return min(1.,math.exp(min(0.,lognum-logden)))
    # Analytic continuation (small barriers), with denominator evaluated without cancellation.
    den=2*(math.sinh((u+v)/2)**2+math.cos(math.pi*math.sqrt(-z))**2) if u+v<300 else math.inf
    if math.isinf(den): return 1.
    return min(1.,2*math.sinh(u)*math.sinh(v)/den)

def eckart_k_force(V,delta,L):
    # Curvature |V''(x_max)| in eV / A^2.
    B=(math.sqrt(V)+math.sqrt(V-delta))**2
    y=(B+delta)/(2*B)
    return 2*B*(y*(1-y))**2/(L*L)

@lru_cache(maxsize=100000)
def thermal_rate(shape,V,L,m,T,delta=0.,epsrel=1e-9,tail=90.):
    """Eckart forward rate; integrates shifted dimensionless energy.
    For delta>0 integrate above endothermic threshold; no underflow of exp(-beta delta)
    inside quadrature. Tail bound <= prefactor*exp(-tail)*exp(-beta threshold).
    """
    beta=EC/(KB*T); threshold=max(delta,0.)
    if shape=="square" and delta!=0: raise ValueError("square assumes equal asymptotes")
    if shape not in ("square","eckart"): raise ValueError(shape)
    def f(x):
        E=threshold+x/beta
        p=square_probability(E,V,L,m) if shape=="square" else eckart_probability(E,V,L,m,delta)
        return math.exp(-x)*p
    # Adaptive quadrature on pieces, including barrier top. Small absolute tolerance
    # avoids losing exponentially small but biologically relevant rates.
    b=max(0.,(V-threshold)*beta)
    nodes=sorted({0.,tail,*[min(tail,z) for z in (1,5,15,30,60,b) if 0<z<tail]})
    value=0.; error=0.
    for lo,hi in zip(nodes,nodes[1:]):
        v,e=quad(f,lo,hi,epsabs=1e-27,epsrel=epsrel,limit=200)
        value+=v; error+=e
    assert 0 <= value <= 1+1e-10
    assert error<=max(1e-25,1e-6*value)
    rate=KB*T/h*math.exp(-beta*threshold)*value
    return rate

def delta_from_population(p,T):
    return KB*T/EC*math.log((1-p)/p)

def exchange_rate(shape,V,L,m,T,delta=0.):
    kf=thermal_rate(shape,V,L,m,T,delta)
    if delta: return kf*(1+math.exp(EC*delta/(KB*T)))
    # equal-asymptote models explicitly approximate k_ex, not two symmetric elementary rates.
    return kf

def mix_rate(shape,V,L,T,x,delta=0.):
    return (1-x)*exchange_rate(shape,V,L,MH,T,delta)+x*exchange_rate(shape,V,L,MD,T,delta)

def fit_v(shape,L,T,x,target,delta=0.,force=None):
    def length(V):
        return L if force is None else math.sqrt(eckart_k_force(V,delta,1.)/force)
    def resid(V):return math.log(max(mix_rate(shape,V,length(V),T,x,delta),1e-290)/target)
    lower=max(delta,0.)+1e-5
    # Increase upper bracket adaptively; no target from the prediction condition used.
    hi=max(1.,lower+.5)
    while resid(hi)>0 and hi<64:hi*=2
    if resid(lower)<0 or resid(hi)>0:raise ValueError("unable to bracket height")
    V=brentq(resid,lower,hi,xtol=1e-11)
    return V,length(V)

def fit_shared(shape,T,x,h_rate,d_rate,delta=0.):
    def resid(L):
        V,_=fit_v(shape,L,T,x,h_rate,delta)
        return math.log(max(exchange_rate(shape,V,L,MD,T,delta),1e-290)/d_rate)
    # The root is bracketed in the physically broad, fixed scale interval.
    lo,hi=(.20,1.5) if shape=="square" else (.08,1.2)
    L=brentq(resid,lo,hi,xtol=1e-10)
    V,_=fit_v(shape,L,T,x,h_rate,delta)
    assert abs(mix_rate(shape,V,L,T,x,delta)/h_rate-1)<1e-6
    assert abs(exchange_rate(shape,V,L,MD,T,delta)/d_rate-1)<1e-6
    return V,L

def isotope_split_fit(T,x,h_rate,d_rate,dh,dd):
    """Fit common forward height and scale to two isotope-specific plateau splittings."""
    def mixture(V,L,dh,dd):
        return (1-x)*exchange_rate('eckart',V,L,MH,T,dh)+x*exchange_rate('eckart',V,L,MD,T,dd)
    def height(L,dh,dd,target,force=None):
        def ell(V): return L if force is None else math.sqrt(eckart_k_force(V,dh,1)/force)
        V=brentq(lambda V:math.log(mixture(V,ell(V),dh,dd)/target),max(dh,dd)+1e-5,2.,xtol=1e-11)
        return V,ell(V)
    def residual(L):
        V,_=height(L,dh,dd,h_rate)
        return math.log(exchange_rate('eckart',V,L,MD,T,dd)/d_rate)
    L=brentq(residual,.08,1.2,xtol=1e-10)
    V,_=height(L,dh,dd,h_rate)
    return V,L,height

def isotope_split_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,shared_curvature=True):
    dh=delta_from_population(p1h,T); dd=delta_from_population(p1d,T)
    dh2=delta_from_population(p2h,T); dd2=dh2+dd-dh
    V,L,height=isotope_split_fit(T,x,h1,d1,dh,dd)
    force=eckart_k_force(V,dh,L) if shared_curvature else None
    V2,L2=height(L,dh2,dd2,h2,force)
    k2=exchange_rate('eckart',V2,L2,MD,T,dd2)
    p2=1/(1+math.exp(dd2*EC/(KB*T)))
    return k2,p2,dict(cal_height_eV=V,cal_scale_A=L,test_height_eV=V2,test_scale_A=L2,
                      cal_delta_H_eV=dh,cal_delta_D_eV=dd,test_delta_H_eV=dh2,pred_delta_D_eV=dd2,
                      curvature_eV_A2=force)

def eckart_ode_probability(E,V,L,m,delta=0.,rtol=1e-10,span=32.):
    """Independent numerical Schrödinger integration, on x in Angstroms.
    Outgoing plane wave at +span*L; propagate to -span*L and extract incoming flux.
    Use moderate energies to avoid overflow for extremely opaque barriers.
    """
    from scipy.integrate import solve_ivp
    if E<=max(delta,0): return 0.
    B=(math.sqrt(V)+math.sqrt(V-delta))**2
    c=2*m*EC*A*A/hbar**2
    kl=math.sqrt(c*E);kr=math.sqrt(c*(E-delta))
    def ode(q,z):
        y=float(expit(q/L)); U=delta*y+B*y*(1-y)
        return [z[1],c*(U-E)*z[0]]
    sol=solve_ivp(ode,(span*L,-span*L),[1.+0j,1j*kr],method='DOP853',rtol=rtol,atol=rtol/100)
    if not sol.success:raise RuntimeError(sol.message)
    psi,der=sol.y[:,-1];incoming=(psi+der/(1j*kl))/2
    return kr/kl/abs(incoming)**2

def classical_rate(V,T,delta=0.,exchange=False):
    """Matched step-transmission classical Eyring proxy, same fixed potential/prefactor."""
    beta=EC/(KB*T)
    f=KB*T/h*math.exp(-beta*V)
    return f*(1+math.exp(beta*delta)) if exchange else f
