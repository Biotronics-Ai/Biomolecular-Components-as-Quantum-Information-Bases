"""V4 gated-forward DNA transfer. No target D rate or D population in fit.
Reduced first-passage model (not a fit to NMR dispersion curves).
R=10.15 is an externally motivated *scenario*, not measured in these hairpins.
One-site activated and quantum overlap limits are exactly indistinguishable
with fixed R at one temperature. See data/sources.md.
"""
import argparse, itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from validate import read, write_csv
from multisite import split_constraints, isotope_states, c_transfer, q_transfer
from precise_models import MH, MD, EC, KB

ROOT=Path(__file__).resolve().parent
T=298.15
X=.1
R_SCENARIO=10.15
R_VALUES=(4.,6.,8.,10.15,12.,16.)
MASS=MD/MH

def mass_factor(f,R,model):
    m=1+f*(MASS-1)
    if model=='quantum_overlap':
        return math.exp(math.log(R)*(math.sqrt(m)-1)/(math.sqrt(MASS)-1))
    if model=='classical_activated':
        return math.sqrt(m)*math.exp(f*math.log(R/math.sqrt(MASS)))
    if model=='classical_mass_only':
        return math.sqrt(m)
    raise ValueError(model)

def gated_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,R,n=1,viscosity_ratio=1.,model='quantum_overlap'):
    """Fit a common intrinsic H waiting time and context-specific gate times.
    H-rich measurements are mixtures. Aggregate forward rate is conditional
    on the ground-state subensemble. Pure D target rate/population withheld.
    """
    dh,dd,dh2,dd2=split_constraints(T,n,x,p1h,p1d,p2h)
    beta=EC/(KB*T)
    p2d=float(expit(-beta*dd2))
    def eta(x):return 1+x*(viscosity_ratio-1)
    def kf(gate,local,x,dh,dd):
        states=[(w,float(expit(-beta*(dh+f*(dd-dh)))),mass_factor(f,R,model))
                for f,w in isotope_states(n,x) if w>0]
        ground=sum(w*(1-p) for w,p,_ in states)
        return sum(w*(1-p)/(eta(x)*gate+local*m) for w,p,m in states)/ground
    mD=mass_factor(1,R,model)
    tau_D=1/(p1d*d1)
    def gate1(local):return (tau_D-mD*local)/eta(1.)
    upper=tau_D/mD
    target1=p1h*h1
    def resid(local):return kf(max(0.,gate1(local)),local,x,dh,dd)-target1
    if resid(0)*resid(upper)>0:
        raise ValueError('CGC/GGC calibration incompatible with nonnegative serial times')
    local=brentq(resid,0,upper,xtol=1e-14)
    gate=gate1(local)
    target2=p2h*h2
    if kf(0,local,x,dh2,dd2)<target2:
        raise ValueError('target H-rich input incompatible with shared local rate')
    gate2=brentq(lambda g:kf(g,local,x,dh2,dd2)-target2,0,1/(eta(x)*target2),xtol=1e-14)
    pred=kf(gate2,local,1.,dh2,dd2)/p2d
    return pred,p2d,dict(local_H_wait_s=local,local_D_wait_s=mD*local,calibration_gate_H_wait_s=gate,
                         target_gate_H_wait_s=gate2,calibration_H_rich_rate=kf(gate,local,x,dh,dd)/p1h,
                         calibration_D_rate=kf(gate,local,1.,dh,dd)/p1d,target_H_rich_rate=kf(gate2,local,x,dh2,dd2)/p2h)

def apparent_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,n=1,viscosity_ratio=1.):
    """Model-independent effective waiting-time contrast, treating each solvent
    composition as a condition; no intrinsic-site isotope interpretation."""
    *_,dd2=split_constraints(T,n,x,p1h,p1d,p2h)
    p2d=float(expit(-EC*dd2/(KB*T)))
    r=viscosity_ratio/(1+x*(viscosity_ratio-1))
    tau=1/(p1d*d1)+r*(1/(p2h*h2)-1/(p1h*h1))
    if tau<=0:raise ValueError('nonpositive transferred wait')
    return 1/(tau*p2d),p2d,{}

def activated_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,n=1,viscosity_ratio=1.):
    gh=1/(1+x*(viscosity_ratio-1));gd=1/viscosity_ratio
    k,p,par=c_transfer(T,x,h1/gh,d1/gd,h2/gh,p1h,p1d,p2h,n,.5)
    return k*gd,p,par

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    data={(r['context'],float(r['d2o_fraction'])):r for r in read('dna.csv')}
    k=lambda c,x:float(data[c,x]['k_ex_s_inv'])
    p=lambda c,x:float(data[c,x]['p_excited_fraction'])
    vis={r['solvent']:float(r['dynamic_viscosity_mPa_s']) for r in read('solvent_viscosity.csv')}
    ratio=vis['D2O']/vis['H2O']
    rows=[]
    def add(source,target,args,model,n,r,R=None):
        obs=k(target,1.); pop=p(target,1.)
        try:
            if model=='apparent_wait':pred,pp,param=apparent_transfer(*args,n,r)
            elif model=='single_barrier_activated':pred,pp,param=activated_transfer(*args,n,r)
            elif model=='single_barrier_eckart':
                gh=1/(1+args[1]*(r-1));gd=1/r
                pred,pp,param=q_transfer(*args[:2],args[2]/gh,args[3]/gd,args[4]/gh,*args[5:],n,.5,True)
                pred*=gd
            else:pred,pp,param=gated_transfer(*args,R,n,r,model)
            status='ok';err=100*abs(pred/obs-1)
        except ValueError as e:
            status=str(e);pred=pp=err=None;param={}
        rows.append(dict(calibration_context=source,withheld_context=target,model=model,sites=n,viscosity_ratio=r,
           intrinsic_KIE_scenario=R,status=status,prediction_s_inv=pred,reported_s_inv=obs,error_pct=err,
           predicted_population=pp,reported_population=pop,parameters=json.dumps(param)))
    for source,target in [('CGC','GGC'),('GGC','CGC')]:
        args=(T,X,k(source,X),k(source,1.),k(target,X),p(source,X),p(source,1.),p(target,X))
        for n,r in itertools.product([1,2],[1.,ratio]):
            for m in ['apparent_wait','single_barrier_activated','single_barrier_eckart']:add(source,target,args,m,n,r)
            for R in R_VALUES:
                for m in ['quantum_overlap','classical_activated']:add(source,target,args,m,n,r,R)
            add(source,target,args,'classical_mass_only',n,r,math.sqrt(MASS))
    write_csv(out/'dna_gated_predictions.csv',rows)
    corners=[]
    for source,target in [('CGC','GGC'),('GGC','CGC')]:
        args=(T,X,k(source,X),k(source,1.),k(target,X),p(source,X),p(source,1.),p(target,X))
        for signs in itertools.product([-1,1],repeat=7):
            vals=[v+s*t for v,s,t in zip(args[2:],signs,[200,float(data[source,1.]['k_ex_reported_plusminus']),200,.0001,.0001,.0001])]
            observed=k(target,1.)+signs[-1]*float(data[target,1.]['k_ex_reported_plusminus'])
            ar=(T,X,*vals)
            c,_,_=activated_transfer(*ar,1,ratio)
            try:q,_,_=gated_transfer(*ar,R_SCENARIO,1,ratio,'quantum_overlap')
            except ValueError:q=None
            corners.append(dict(calibration_context=source,withheld_context=target,signs=' '.join(map(str,signs)),
                    target_rate=observed,gated_Q=q,single_barrier_C=c,Q_error=None if q is None else 100*abs(q/observed-1),
                    C_error=100*abs(c/observed-1),Q_better=None if q is None else abs(q-observed)<abs(c-observed)))
    write_csv(out/'dna_gated_corners.csv',corners)
    def selected(target,model,R=None,n=1):
        return next(r for r in rows if r['withheld_context']==target and r['model']==model and r['sites']==n
            and r['viscosity_ratio']==ratio and r['intrinsic_KIE_scenario']==R)
    summary={}
    for target in ['GGC','CGC']:
        cs=[r for r in corners if r['withheld_context']==target]
        valid=[r for r in cs if r['gated_Q'] is not None]
        summary[target]={'primary':[selected(target,'quantum_overlap',R_SCENARIO),selected(target,'classical_activated',R_SCENARIO),
                            selected(target,'single_barrier_activated'),selected(target,'single_barrier_eckart'),selected(target,'apparent_wait')],
                         'corners':len(cs),'feasible_corners':len(valid),'Q_better_than_single_C':sum(r['Q_better'] for r in valid)}
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(2,1,figsize=(7.2,7.1),layout='constrained')
    ax=axs[0]; names=['Single\nbarrier Q','Single\nbarrier C','Gated\nQ','Gated\nC','Apparent\nwait']
    colors=['#7199a2','#b27845','#216a78','#a88e70','#8a8d94']
    for i,target in enumerate(['GGC','CGC']):
        rr=[selected(target,'single_barrier_eckart'),selected(target,'single_barrier_activated'),selected(target,'quantum_overlap',R_SCENARIO),selected(target,'classical_activated',R_SCENARIO),selected(target,'apparent_wait')]
        bars=ax.bar(np.arange(5)+(i-.5)*.36,[a['error_pct'] for a in rr],.34,color=colors,
            alpha=1 if i==0 else .5,hatch='' if i==0 else '//',label=target+' held out')
        ax.bar_label(bars,fmt='%.1f',fontsize=8,padding=2)
    from matplotlib.patches import Patch
    ax.set_xticks(np.arange(5),names,fontsize=9);ax.set_ylabel('Absolute relative error (%)')
    ax.legend(handles=[Patch(facecolor='#858585',label='GGC held out'),Patch(facecolor='#c8c8c8',hatch='//',label='CGC held out')],fontsize=8)
    ax.set_ylim(0,30)
    ax.set_title('(a) Two retrospective context transfers')
    ax=axs[1]
    for target,color in [('GGC','#216a78'),('CGC','#845f94')]:
        rr=[selected(target,'quantum_overlap',R) for R in R_VALUES]
        ax.plot([r['intrinsic_KIE_scenario'] for r in rr],[r['error_pct'] if r['error_pct'] is not None else np.nan for r in rr],
              'o-',color=color,label=target+' held out')
        ax.axhline(selected(target,'single_barrier_activated')['error_pct'],color=color,ls='--',alpha=.75)
    ax.axvline(R_SCENARIO,color='gray',ls=':',label='Literature scenario')
    ax.set_xlim(3.6,16.5);ax.annotate('4: infeasible',xy=(4,10.3),xytext=(4.15,12.3),fontsize=8,arrowprops={'arrowstyle':'-','color':'gray'},color='gray')
    ax.set(xlabel='Intrinsic local isotope-ratio scenario',ylabel='Absolute relative error (%)',title='(b) Sensitivity (no target-based selection)')
    ax.legend(fontsize=8)
    fig.savefig(out/'dna_gated_validation.pdf');fig.savefig(out/'dna_gated_validation.png',dpi=240);plt.close(fig)

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--output',type=Path,default=ROOT/'gated_results');main(cli.parse_args().output)
