"""V3 sensitivity to isotope occupancy and harmonic attempt-frequency scaling.
A static site-occupancy mixture is a reduced proxy for a fitted NMR exchange.
All fitted inputs exclude the target context's pure-D rate/population.
"""
import math
from scipy.optimize import brentq
from scipy.special import expit
from precise_models import MH,MD,EC,KB,h,eckart_k_force,exchange_rate,delta_from_population

def isotope_states(n,x):
    return [(j/n, math.comb(n,j)*x**j*(1-x)**(n-j)) for j in range(n+1)]

def mixed_population(T,n,x,dh,dd):
    beta=EC/(KB*T)
    return sum(w*expit(-beta*(dh+f*(dd-dh))) for f,w in isotope_states(n,x))

def pure_splitting(T,n,x,p_mix,shift):
    beta=EC/(KB*T)
    return brentq(lambda dh:mixed_population(T,n,x,dh,dh+shift)-p_mix,-1,1,xtol=1e-13)

def split_constraints(T,n,x,p1h,p1d,p2h):
    dd=delta_from_population(p1d,T)
    dh=brentq(lambda a:mixed_population(T,n,x,a,dd)-p1h,-1,1,xtol=1e-13)
    shift=dd-dh
    dh2=pure_splitting(T,n,x,p2h,shift)
    return dh,dd,dh2,dh2+shift

def q_rate(V,L,T,n,x,dh,dd,exponent):
    return sum(w*(MH/(MH+f*(MD-MH)))**exponent*
               exchange_rate('eckart',V,L,MH+f*(MD-MH),T,dh+f*(dd-dh))
               for f,w in isotope_states(n,x) if w>0)

def q_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,n=1,exponent=0.,curv=True):
    dh,dd,dh2,dd2=split_constraints(T,n,x,p1h,p1d,p2h)
    def fit_height(L,dh,dd,target,force=None):
        def l(V):return L if force is None else math.sqrt(eckart_k_force(V,dh,1)/force)
        def residual(V):return math.log(q_rate(V,l(V),T,n,x,dh,dd,exponent)/target)
        V=brentq(residual,max(dh,dd)+1e-5,2.,xtol=1e-11)
        return V,l(V)
    def resid(L):
        V,_=fit_height(L,dh,dd,h1)
        return math.log(q_rate(V,L,T,n,1.,dh,dd,exponent)/d1)
    L=brentq(resid,.08,1.2,xtol=1e-10)
    V,_=fit_height(L,dh,dd,h1)
    force=eckart_k_force(V,dh,L) if curv else None
    V2,L2=fit_height(L,dh2,dd2,h2,force)
    p2=expit(-EC*dd2/(KB*T))
    prediction=q_rate(V2,L2,T,n,1.,dh2,dd2,exponent)
    params=dict(V_CGC_eV=V,L_CGC_A=L,V_GGC_eV=V2,L_GGC_A=L2,delta_CGC_H_eV=dh,delta_CGC_D_eV=dd,delta_GGC_H_eV=dh2,delta_GGC_D_eV=dd2,
                k_CGC_H_rich=q_rate(V,L,T,n,x,dh,dd,exponent),k_CGC_D=q_rate(V,L,T,n,1.,dh,dd,exponent),k_GGC_H_rich=q_rate(V2,L2,T,n,x,dh2,dd2,exponent))
    return prediction,float(p2),params

def c_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,n=1,exponent=.5):
    """Equally calibrated classical step kernel with transferable empirical isotope barrier shift.
    Two rate parameters: base height and isotope barrier offset, vs Q height and scale.
    Population inputs identical. The classical isotope offset is phenomenological (no quantum transmission).
    """
    dh,dd,dh2,dd2=split_constraints(T,n,x,p1h,p1d,p2h)
    beta=EC/(KB*T)
    def factor(x,dh,dd,b):
        return sum(w*(MH/(MH+f*(MD-MH)))**exponent*math.exp(-beta*f*b)*(1+math.exp(beta*(dh+f*(dd-dh)))) for f,w in isotope_states(n,x))
    b=brentq(lambda b:math.log(factor(1,dh,dd,b)/factor(x,dh,dd,b))-math.log(d1/h1),-.2,.2,xtol=1e-13)
    def height(target,x,dh,dd):return math.log(KB*T/h*factor(x,dh,dd,b)/target)/beta
    V1=height(h1,x,dh,dd);V2=height(h2,x,dh2,dd2)
    pred=h2*factor(1,dh2,dd2,b)/factor(x,dh2,dd2,b)
    return pred,float(expit(-beta*dd2)),dict(V_CGC_eV=V1,V_GGC_eV=V2,isotope_barrier_shift_eV=b,k_CGC_D=h1*factor(1,dh,dd,b)/factor(x,dh,dd,b),k_CGC_H_rich=h1,k_GGC_H_rich=h2)
