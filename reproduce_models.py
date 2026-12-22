"""Deterministic reduced-model calculations for the revised manuscript.
Illustrative parameters are not fitted to biomolecular measurements.
Python 3.11+, NumPy, SciPy, Matplotlib. Run from any directory.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.constants import Boltzmann, elementary_charge, hbar, h, proton_mass, physical_constants
from scipy.integrate import quad
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
F = ROOT / "figures"
F.mkdir(exist_ok=True)
T = 310.0
KB_EV = Boltzmann / elementary_charge
beta = 1.0 / (KB_EV*T)
M_H = proton_mass
M_D = physical_constants["deuteron mass"][0]
rows = []

def add(scenario, case, variable, value, unit):
    rows.append([scenario, case, variable, float(value), unit])

def optical(g, pplus=1.0, gamma=1.0, nr=2.0):
    # Rates are in ns^{-1}. g is decay rate of site-basis coherence.
    A = np.array([[-(2*gamma+nr+g/2), g/2], [g/2,-(nr+g/2)]])
    p0 = np.array([pplus, 1-pplus])
    residence = np.linalg.solve(-A,p0)
    y = 2*gamma*residence[0]
    assert 0 <= y <= 1 and abs(y+nr*residence.sum()-1)<1e-12
    return y, residence.sum()

def therm_trans(V, width_A, mass):
    """Boltzmann energy average of simplified WKB transmission.
    V in eV and width in angstrom; E>=V passes with probability one.
    Integrating in x=beta*E avoids SI-scale integration tolerance issues.
    """
    a = width_A*1e-10
    vmax = beta*V
    integrand = lambda x: np.exp(-x-2*a*np.sqrt(2*mass*max(V-x/beta,0)*elementary_charge)/hbar)
    q, err = quad(integrand,0,vmax,epsabs=1e-13,epsrel=1e-10)
    c = np.exp(-vmax)
    assert err < 1e-10 and 0 < c <= q+c <= 1
    return c, q+c

def dna(width, model, time_s):
    V, dg, nu = .35,.18,1e12
    c,q = therm_trans(V,width,M_H)
    kf = nu*(q if model=="Q" else c)
    kr = kf*np.exp(beta*dg)  # matched equilibrium free-energy splitting
    p_eq = kf/(kf+kr)
    p = -p_eq*np.expm1(-(kf+kr)*np.asarray(time_s))
    return p,kf,kr,p_eq

def rna(width, mass):
    c,q=therm_trans(.25,width,mass)
    nu=Boltzmann*T/h
    return nu*c,nu*q

for case,g in [('A',.2),('B',5.)]:
    for init,p0 in [('bright',1.),('site',.5)]:
        y,life=optical(g,p0)
        add('proteome',case+'_'+init,'yield_Q',y,'1')
        add('proteome',case+'_'+init,'yield_C',1/3,'1')
        add('proteome',case+'_'+init,'excited_population_residence_Q',life,'ns')
for case,w in [('A',.7),('B',1.1)]:
    for model in ('Q','C'):
        p,kf,kr,peq=dna(w,model,1e-10)
        for var,val,unit in [('p_taut_100ps',p,'1'),('k_forward',kf,'s^-1'),('k_reverse',kr,'s^-1'),('p_equilibrium',peq,'1')]:
            add('genome',case+'_'+model,var,val,unit)
for case,w in [('A',.5),('B',.8)]:
    cH,qH=rna(w,M_H);cD,qD=rna(w,M_D)
    for var,val,unit in [('k_C',cH,'s^-1'),('k_Q_H',qH,'s^-1'),('k_Q_D',qD,'s^-1'),('KIE_Q',qH/qD,'1'),('enhancement_H',qH/cH,'1')]:
        add('ribosome',case,var,val,unit)
# Independent hypothetical information-reset example (not a ribosomal heat estimate).
for case,p in [('A',.1),('B',.01)]:
    S=-p*np.log(p)-(1-p)*np.log1p(-p)
    add('hypothetical_reset',case,'landauer_lower_bound',KB_EV*T*(np.log(2)-S),'eV')
with (ROOT/'model_results.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['scenario','case','quantity','value','unit']);w.writerows(rows)

# Plot all three calculations; curves are directly calculated, not generated data.
plt.rcParams.update({'font.size': 10, 'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':8,
                     'pdf.fonttype':42, 'font.family':'DejaVu Sans'})
fig,axs=plt.subplots(1,3,figsize=(11.2,3.45),layout='constrained')
g=np.logspace(-2,2,200)
axs[0].semilogx(g,[optical(i)[0] for i in g],label='Bright preparation',color='#25628a')
axs[0].semilogx(g,[optical(i,.5)[0] for i in g],label='Localized preparation',color='#b85e3c',ls='--')
axs[0].axhline(1/3,color='#333333',ls=':',label='Population-only reference')
for v,marker in [(0.2,'o'),(5,'s')]: axs[0].scatter(v,optical(v)[0],marker=marker,color='#25628a',zorder=4)
axs[0].set(xlabel='Site-coherence decay $g$ (ns$^{-1}$)',ylabel='Radiative yield',title='(a) Proteome analogue',ylim=(0,0.55))
axs[0].legend(loc='best')
t=np.geomspace(1e-15,1e-8,250)
for label,w,col in [('A',.7,'#25628a'),('B',1.1,'#b85e3c')]:
    axs[1].semilogx(t*1e12,dna(w,'Q',t)[0],color=col,ls='-' if label=='A' else '--',label=f'{label}: WKB')
axs[1].semilogx(t*1e12,dna(.7,'C',t)[0],color='#333333',ls=':',label='A/B: classical')
axs[1].axvline(100,color='0.65',lw=.8)
axs[1].set(xlabel='Time (ps)',ylabel='Tautomer-state population',title='(b) Genome analogue')
axs[1].ticklabel_format(axis='y',style='sci',scilimits=(0,0))
axs[1].legend(loc='lower right')
ws=np.linspace(.4,1.,100)
axs[2].semilogy(ws,[rna(w,M_H)[1] for w in ws],color='#25628a',label='H: WKB')
axs[2].semilogy(ws,[rna(w,M_D)[1] for w in ws],color='#b85e3c',ls='--',label='D: WKB')
axs[2].axhline(rna(.5,M_H)[0],color='#333333',ls=':',label='Classical (same prefactor)')
for w,marker in [(.5,'o'),(.8,'s')]: axs[2].scatter(w,rna(w,M_H)[1],marker=marker,color='#25628a',zorder=4)
axs[2].set(xlabel='Assumed barrier width (Å)',ylabel='Model rate (s$^{-1}$)',title='(c) Ribosome analogue')
axs[2].legend(loc='best')
for ax in axs:
    ax.spines[['right','top']].set_visible(False)
    ax.grid(alpha=.18)
fig.savefig(F/'model_calculations.pdf',bbox_inches='tight')
fig.savefig(F/'model_calculations.png',dpi=200,bbox_inches='tight')
plt.close(fig)
print((ROOT/'model_results.csv').read_text())
