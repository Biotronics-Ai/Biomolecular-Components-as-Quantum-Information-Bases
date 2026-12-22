"""V6 reduced physics kernels; no target observations or structural data hidden here.

Units: kcal mol^-1, kelvin, angstrom, cm^-1, ns^-1 as documented.
Harmonic modes and Gaussian gating are surrogates; not atomistic QM/MM.
"""
import math
import numpy as np
from scipy.constants import h, hbar, c, Boltzmann, physical_constants, Avogadro
from scipy.special import eval_genlaguerre, gammaln, logsumexp
from scipy.optimize import brentq
from scipy.linalg import solve, eigvalsh, eigh, expm
from numpy.polynomial.hermite import hermgauss
from functools import lru_cache
hermgauss=lru_cache(maxsize=12)(hermgauss)

R=Boltzmann*Avogadro/4184
HC=h*c*100*Avogadro/4184
AMU=physical_constants['atomic mass constant'][0]
MASS=physical_constants['deuteron mass'][0]/physical_constants['proton mass'][0]
T0=303.15

def gaussian_gate(T, r0, freq, order=40, mass=12*16/(12+16)):
    """Classical donor-acceptor harmonic configurational distribution."""
    omega=2*math.pi*c*100*freq
    sd=math.sqrt(Boltzmann*T/(mass*AMU*omega**2))*1e10
    z,w=hermgauss(order)
    return r0+math.sqrt(2)*sd*z,w/math.sqrt(math.pi)

def harmonic_overlap(s, n):
    """Squared Franck-Condon matrix of equal-curvature displaced oscillators."""
    i,j=np.indices((n,n)); lo=np.minimum(i,j); hi=np.maximum(i,j); d=hi-lo
    s=np.asarray(s)[...,None,None]
    # 0**0=1 gives correct diagonal overlap at zero displacement.
    return np.exp(-s+gammaln(lo+1)-gammaln(hi+1))*s**d*eval_genlaguerre(lo,d,s)**2

def pcet_kernel(T,r0,gate_cm,mass=MASS,lam=19.5,dg=-6.,stretch=3000.,n=12,order=48,quantum=True):
    """Nonadiabatic harmonic vibronic Marcus sum, up to common electronic factor.
    C is the classical Gaussian energy-gap integral of the same harmonic
    proton potentials (lambda_p=m omega^2 R^2/2), not an imposed KIE.
    """
    distance,w=gaussian_gate(T,r0,gate_cm,order)
    mh=physical_constants['proton mass'][0]
    omega=2*math.pi*c*100*stretch
    if not quantum:
        lp=.5*mh*omega**2*(distance*1e-10)**2*Avogadro/4184
        total=lam+lp
        return float(np.dot(w,np.exp(-(total+dg)**2/(4*total*R*T))/np.sqrt(total*T)))
    mi=mh*mass; om=omega/math.sqrt(mass); step=HC*stretch/math.sqrt(mass)
    s=mi*om*(distance*1e-10)**2/(2*hbar)
    overlaps=harmonic_overlap(s,n)
    idx=np.arange(n)
    pop=np.exp(-idx*step/(R*T)); pop/=pop.sum()
    gap=dg+(idx[None,:]-idx[:,None])*step
    weights=pop[:,None]*np.exp(-(lam+gap)**2/(4*lam*R*T))/math.sqrt(lam*T)
    return float(np.dot(w,np.sum(overlaps*weights,axis=(1,2))))

def pcet_ratio(T,r0,gate_cm,**kw):
    return pcet_kernel(T,r0,gate_cm,1.,**kw)/pcet_kernel(T,r0,gate_cm,MASS,**kw)

def calibrate_pcet(T,kie,gate_cm,**kw):
    """Fit a single displacement to a training isotope ratio; return None if infeasible."""
    grid=np.linspace(0,3.,121)
    vals=[math.log(pcet_ratio(T,r,gate_cm,**kw)/kie) for r in grid]
    for a,b,fa,fb in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
        if fa*fb<=0:
            return brentq(lambda r:math.log(pcet_ratio(T,r,gate_cm,**kw)/kie),a,b,xtol=1e-10)
    return None

def activated_kie(T,Tcal,Kcal):
    # Effective classical comparator: fitted isotope activation offset, mass prefactor.
    return math.sqrt(MASS)*(Kcal/math.sqrt(MASS))**(Tcal/T)

def softplus_log_correction(wavenumber,T):
    """log(Z_Q/Z_C)=log[x/sinh(x)], x=hc nu/(2 kT); includes ZPE."""
    x=HC*np.asarray(wavenumber)/(2*R*T)
    return np.log(x/np.sinh(x))

def stable_mode_rate_correction(freq_r,freq_ts,T,m=1):
    """Harmonic quantum/classical partition ratio for stable modes only."""
    return float(np.exp(np.sum(softplus_log_correction(np.asarray(freq_ts)/math.sqrt(m),T)
                        -softplus_log_correction(np.asarray(freq_r)/math.sqrt(m),T))))

def inventory(T,x,n,fr,ft,gate_fraction,quantum):
    """Independent site harmonic correction; serial solvent gate;
    one collective reaction-coordinate classical mass prefactor.
    H-normalized; no target endpoint supplied. fr,ft illustrative wavenumbers.
    """
    ans=0.
    base=stable_mode_rate_correction([fr],[ft],T,1.) if quantum else 1.
    deut=stable_mode_rate_correction([fr],[ft],T,MASS) if quantum else 1.
    for j in range(n+1):
        w=math.comb(n,j)*x**j*(1-x)**(n-j)
        mass=1+(MASS-1)*j/n
        local=(deut/base)**j/math.sqrt(mass)
        eta=1+x*(1.107/0.8903-1)
        ans+=w/(gate_fraction*eta+(1-gate_fraction)/local)
    return ans

def dna_network(T,free,barriers,scale=1.,friction=1.):
    """Reversible 3-state generator from one set of thermodynamic energies.
    Edges 0→1,0→2,1→2. Forward barriers relative to source.
    """
    free=np.asarray(free); barriers=np.asarray(barriers)
    pi=np.exp(-free/(R*T)); pi/=pi.sum()
    K=np.zeros((3,3))
    for (i,j),b in zip(((0,1),(0,2),(1,2)),barriers):
        k=scale*math.exp(-b/(R*T))/friction
        K[i,j]=k; K[j,i]=k*pi[i]/pi[j]
    K-=np.diag(K.sum(1))
    return pi,K

def projected_exchange(pi,K):
    """Inverse integrated equilibrium autocorrelation of tautomer indicator.
    Not full NMR Bloch-McConnell; exact for a two-state process."""
    f=np.array([0.,1.,1.]); f-=pi@f
    var=pi@(f*f)
    # Rescale generator to avoid cancellation with very disparate rates.
    vmax=np.max(np.abs(K))
    A=-K/vmax+np.ones((3,1))*pi[None,:]
    integral=pi@(f*solve(A,f))/vmax
    return float(var/integral)

def dna_isotope_inputs(Fc,Bc,Fh,Bh,m,quantum,exponent=1.):
    """Leading 1/m PMF isotope interpolation. A scenario, NOT D PIMD."""
    w=m**(-exponent) if quantum else 0.
    return Fc+w*(Fh-Fc),Bc+w*(Bh-Bc)

def dna_transfer(T,kh,ph,frac,Fc,Bc,Fh,Bh,quantum,exponent=1.):
    """Fit H-rich pool population offset and exchange scale only. Predict pure D.
    Weighted two-isotope subensemble rates; frictions identical between Q/C.
    """
    def eval_state(m,off,scale,eta):
        f,b=dna_isotope_inputs(Fc,Bc,Fh,Bh,m,quantum,exponent)
        f=f.copy(); f[1:]+=off
        # Raise each wGT-to-tautomer saddle by half the product offset;
        # preserve local interconversion and detailed balance.
        b=b.copy(); b[:2]+=off/2
        p,K=dna_network(T,f,b,scale,eta)
        return p[1:].sum(),projected_exchange(p,K)
    eta_h=1+frac*(1.107/.8903-1)
    def mixed(off):
        return (1-frac)*eval_state(1.,off,1.,eta_h)[0]+frac*eval_state(MASS,off,1.,eta_h)[0]
    off=brentq(lambda x:mixed(x)-ph,-20,20)
    unit=(1-frac)*eval_state(1.,off,1.,eta_h)[1]+frac*eval_state(MASS,off,1.,eta_h)[1]
    scale=kh/unit
    pp,kk=eval_state(MASS,off,scale,1.107/.8903)
    return kk,pp,off,scale

def optical_integrals(H,G,loss,deph,rho):
    """Exact integrated Markov single-excitation density matrix.
    H in angular ns^-1; G and loss in ns^-1. Loss is diagonal.
    """
    H=np.asarray(H,complex); G=np.asarray(G,complex); rho=np.asarray(rho,complex)
    n=len(H); I=np.eye(n); D=G+np.diag(np.broadcast_to(loss,n))
    L=-1j*(np.kron(I,H)-np.kron(H.T,I))-.5*(np.kron(I,D)+np.kron(D.T,I))
    L-=np.diag([deph if i!=j else 0. for j in range(n) for i in range(n)])
    X=solve(-L,rho.reshape(-1,order='F')).reshape((n,n),order='F')
    return float(np.trace(G@X).real), float(np.trace(X).real),X,L

def optical_hopping(H,G,loss,deph,rho):
    """Incoherent Lorentzian hopping limit; same local radiative and loss rates."""
    H=np.asarray(H); G=np.asarray(G); n=len(H); e=np.diag(H).real
    K=2*np.abs(H)**2*deph/(deph**2+(e[:,None]-e[None,:])**2)
    np.fill_diagonal(K,0.)
    K-=np.diag(K.sum(0)+np.diag(G).real+np.broadcast_to(loss,n))
    p=solve(-K,np.diag(rho).real)
    return float(np.diag(G).real@p),float(p.sum()),p

def optical_geometry(coords_A,dipoles_D,nref=1.4):
    """Dipole-coupling matrix in cm^-1, input real geometry and vectors.
    No PDB is bundled; ideal-dipole approximation.
    """
    from scipy.constants import epsilon_0
    coords=np.asarray(coords_A)*1e-10; d=np.asarray(dipoles_D)*3.33564e-30
    n=len(d); J=np.zeros((n,n))
    for i in range(n):
        for j in range(i):
            r=coords[i]-coords[j]; dist=np.linalg.norm(r); u=r/dist
            J[i,j]=J[j,i]=(d[i]@d[j]-3*(d[i]@u)*(d[j]@u))/(4*np.pi*epsilon_0*nref**2*dist**3)/(h*c*100)
    return J

def coupled_dipole_amplitude(H,G,loss,psi):
    """Classical linear coupled amplitudes, same generator at zero dephasing."""
    n=len(H); A=-1j*H-.5*(G+np.diag(np.broadcast_to(loss,n)))
    # Vectorized steady Lyapunov integral for deterministic amplitudes.
    from scipy.linalg import solve_continuous_lyapunov
    X=solve_continuous_lyapunov(A,-np.outer(psi,psi.conj()))
    return float(np.trace(G@X).real),float(np.trace(X).real)


def coupled_mode_frequencies(freq, coupling, masses):
    """Mass-weighted positive Hessian of coupled equal-frequency modes.
    Couplings are dimensionless illustrative off-diagonals, not molecular Hessian data.
    """
    masses=np.asarray(masses,float); n=len(masses)
    K=freq**2*((1-coupling)*np.eye(n)+coupling*np.ones((n,n)))
    return np.sqrt(eigvalsh(K/np.sqrt(masses[:,None]*masses[None,:])))

def coupled_inventory(T,x,n,fr,ft,g,quantum,penalty=1.,cr=.15,ct=.30):
    """Exact enumeration over mixed isotopologues for the specified harmonic Hessians."""
    from itertools import product
    def ratio(masses):
        if not quantum: return 1.
        vr=coupled_mode_frequencies(fr,cr,masses)
        vt=coupled_mode_frequencies(ft,ct,masses)
        return float(np.exp(np.sum(softplus_log_correction(vt,T))-np.sum(softplus_log_correction(vr,T))))
    h=ratio(np.ones(n))
    total=0.
    for state in product((0,1),repeat=n):
        j=sum(state); w=x**j*(1-x)**(n-j)
        masses=1+(MASS-1)*np.asarray(state)
        local=ratio(masses)/h*penalty**j/math.sqrt(np.mean(masses))
        eta=1+x*(1.107/.8903-1)
        total+=w/(g*eta+(1-g)/local)
    return total

def uniform_exciton_msd(t,J,gamma,a=1.,dims=2):
    """Exact uniform infinite nearest-neighbor lattice Haken–Strobl MSD;
    local pure dephasing gamma, fixed localized initial state. Hopping
    comparison uses k=2J^2/gamma per neighbor. Distances in units of a.
    """
    t=np.asarray(t,float); z=gamma*t
    return 4*dims*J**2*a**2/gamma**2*(z+np.expm1(-z)), 4*dims*J**2*a**2/gamma*t
