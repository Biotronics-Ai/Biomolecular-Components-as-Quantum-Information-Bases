"""V6 mechanistic refinement and retrospective tests. All comparisons retained.
Run after prior versions; does not modify V1–V5 results.
"""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.constants import c, hbar, Boltzmann
from physical_v6 import *
from validate import read,write_csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
CFG={'pcet_variant_primary_gate_cm':400.,'pcet_dm_primary_gate_cm':1600.,
     'pcet_gate_grid_cm':[89.,165.,400.,800.,1600.],'pcet_stretch_cm':3000.,
     'pcet_lam_kcal':19.5,'pcet_dg_kcal':-6.,'pcet_states':16,'pcet_quadrature':96,
     'dna_primary_mass_exponent':1.,'dna_mass_exponents':[.5,1.,1.5],
     'ptc_primary_sites':3,'ptc_primary_reactant_cm':3000.,'ptc_primary_ts_cm':1500.,
     'ptc_primary_gate_fraction':.25,'opt_primary_dephasing_cm':100.,
     'opt_dephasing_grid_cm':[10.,100.,500.],'opt_linewidth_cm':1000.,
     'rna_effective_mass_Da':100.}
def ape(a,b):return abs(a/b-1)*100
def row(group,item,obs,q,cl,emp=None,primary=True,**extra):
    return dict(group=group,item=item,observed=obs,quantum=q,classical=cl,effective=emp,
        quantum_APE=ape(q,obs) if q is not None else None,classical_APE=ape(cl,obs) if cl is not None else None,
        effective_APE=ape(emp,obs) if emp is not None else None,primary=primary,
        status='paired' if q is not None and cl is not None else 'Q infeasible',**extra)

def slo_dm():
    cal=read('slo_calibration.csv')[0]; t0=float(cal['temperature_C'])+273.15
    kie0=float(cal['KIE']); kh0=float(cal['k_H_s_inv']); ea=float(cal['Ea_H_kcal_mol'])
    result=[]
    kw=dict(lam=CFG['pcet_lam_kcal'],dg=CFG['pcet_dg_kcal'],stretch=CFG['pcet_stretch_cm'],
        n=CFG['pcet_states'],order=CFG['pcet_quadrature'])
    for gate in CFG['pcet_gate_grid_cm']:
        r=calibrate_pcet(t0,kie0,gate,**kw)
        for d in read('slo_temperature.csv'):
            T=float(d['temperature_C'])+273.15
            hobs=float(d['k_H_s_inv']); dobs=float(d['k_D_s_inv'])
            # Identical H kinetics; 2014 H rate and activation energy only.
            hpred=kh0*math.exp(ea/R*(1/t0-1/T))
            kq=pcet_ratio(T,r,gate,**kw) if r is not None else None
            kc=activated_kie(T,t0,kie0)
            for protocol,h in [('conditional',hobs),('absolute',hpred)]:
                result.append(row('DM '+protocol,d['temperature_C']+' C',dobs,
                    h/kq if kq else None,h/kc,h/kie0,gate==CFG['pcet_dm_primary_gate_cm'],
                    gate_cm=gate,r0_A=r,unit='s^-1',source='Hu2017 Table 1',
                    observation_pm=float(d['k_D_SE_s_inv']),calibration='Hu2014 H, KIE, Ea'))
    return result

def slo_variants():
    ds=read('slo_variants_2019.csv'); data={(d['variant'],int(d['temp_C'])):d for d in ds}
    variants=list(dict.fromkeys(d['variant'] for d in ds))
    t0=283.15; t=313.15
    kw=dict(lam=CFG['pcet_lam_kcal'],dg=CFG['pcet_dg_kcal'],stretch=CFG['pcet_stretch_cm'],
        n=CFG['pcet_states'],order=CFG['pcet_quadrature'])
    result=[]
    priors={d['variant']:float(d['gate_cm_inv']) for d in read('slo_prior.csv')}
    for v in variants:
        a,b=data[v,10],data[v,40]; ka=float(a['KIE']); kb=float(b['KIE'])
        ha=float(a['kH_s_inv']); hb=float(b['kH_s_inv'])
        # Other variants supply a simple shared absolute-H temperature trend;
        # no 40 C H or D data for this variant are used in its absolute prediction.
        other=np.median([math.log(float(data[z,40]['kH_s_inv'])/float(data[z,10]['kH_s_inv'])) for z in variants if z!=v])
        hpred=ha*math.exp(other)
        for gate in CFG['pcet_gate_grid_cm']:
            r=calibrate_pcet(t0,ka,gate,**kw)
            kq=pcet_ratio(t,r,gate,**kw) if r is not None else None
            kc=activated_kie(t,t0,ka)
            common=dict(gate_cm=gate,r0_A=r,source='Hu2019 Table 1',source_status=b['source_status'],
                        gate_prior_match=priors.get(v)==gate,calibration='same variant 10 C; other variants H trend for absolute only')
            pred_primary=gate==CFG['pcet_variant_primary_gate_cm']
            result.append(row('SLO variants KIE',v,kb,kq,kc,ka,pred_primary,unit='ratio',
                       observation_pm=float(b['KIE_reported_pm']),**common))
            # D rate not directly printed; derived from H/KIE, no independent observation.
            dobs=hb/kb
            for protocol,h in [('conditional D',hb),('absolute D',hpred)]:
                result.append(row('SLO variants '+protocol,v,dobs,h/kq if kq else None,h/kc,h/ka,
                    pred_primary,unit='s^-1',observation_pm=None,**common))
    # Nested condition transfer: select gate using ONLY other variants'
    # 40 C log-KIE error, then evaluate this variant. Equal data budget:
    # empirical shared response estimated on the other variants.
    fixed={(r['item'],r['gate_cm'],r['group']):r for r in result}
    for v in variants:
        training=[z for z in variants if z!=v]
        scores=[]
        for g in CFG['pcet_gate_grid_cm']:
            rr=[fixed[z,g,'SLO variants KIE'] for z in training]
            if all(x['status']=='paired' for x in rr):
                scores.append((np.mean([math.log(x['quantum']/x['observed'])**2 for x in rr]),g))
        if not scores: continue
        selected=min(scores)[1]
        # One shared log-temperature response, estimated exclusively from
        # the other variants; competitive empirical benchmark.
        empirical_ratio=math.exp(np.mean([math.log(float(data[z,40]['KIE'])/float(data[z,10]['KIE'])) for z in training]))
        for name in ['KIE','conditional D','absolute D']:
            x=fixed[v,selected,'SLO variants '+name].copy()
            x['group']='SLO nested '+name; x['primary']=True
            base=float(data[v,10]['KIE'])
            x['effective']=base*empirical_ratio if name=='KIE' else x['effective']/empirical_ratio
            x['effective_APE']=ape(x['effective'],x['observed'])
            x['calibration']='10 C anchor; gate and empirical trend selected on all OTHER variants, log KIE objective'
            result.append(x)
    return result

def dna():
    d=read('dna_tao_pmf.csv')
    Fc=np.array([0.]+[float(r['classical_delta_F_kcal']) for r in d[:2]])
    Fh=np.array([0.]+[float(r['pimd_H_delta_F_kcal']) for r in d[:2]])
    Bc=np.array([float(r['classical_forward_barrier_kcal']) for r in d])
    Bh=np.array([float(r['pimd_H_forward_barrier_kcal']) for r in d])
    # PMF closure: the reported PIMD local reaction delta differs by .01 from global F differences.
    result=[]
    for context in ['CGC','GGC']:
        a,b=sorted([r for r in read('dna.csv') if r['context']==context],key=lambda r:float(r['d2o_fraction']))
        T=float(a['temperature_K']); kh=float(a['k_ex_s_inv']); ph=float(a['p_excited_fraction'])
        for power in CFG['dna_mass_exponents']:
            q=dna_transfer(T,kh,ph,.1,Fc,Bc,Fh,Bh,True,power)
            cl=dna_transfer(T,kh,ph,.1,Fc,Bc,Fh,Bh,False,power)
            shared=dict(exponent=power,source='Rangadurai2020 Fig6; Tao2024 Table 1 PMF inputs',
                        calibration='same context H-rich population and exchange only',q_offset=q[2],c_offset=cl[2],q_scale=q[3],c_scale=cl[3])
            result.append(row('DNA exchange',context,float(b['k_ex_s_inv']),q[0],cl[0],None,power==1.,unit='s^-1',
                observation_pm=float(b['k_ex_reported_plusminus']),**shared))
            result.append(row('DNA population',context,float(b['p_excited_fraction']),q[1],cl[1],ph,power==1.,unit='fraction',
                observation_pm=None,**shared))
    # Physically motivated serial-gate transfer. Q local KIE from the published
    # inter-tautomer PMF correction, with mass interpolation. C uses the older
    # externally motivated effective 10.15 control; same source/target data.
    # The isotope models do NOT share an imposed local KIE.
    from dna_gated import gated_transfer
    data={(r['context'],float(r['d2o_fraction'])):r for r in read('dna.csv')}
    k=lambda a,x:float(data[a,x]['k_ex_s_inv'])
    p=lambda a,x:float(data[a,x]['p_excited_fraction'])
    for power in CFG['dna_mass_exponents']:
        intrinsic=math.sqrt(MASS)*math.exp((Bc[2]-Bh[2])*(1-MASS**(-power))/(R*298.15))
        for n in [1,2]:
            for source,target in [('CGC','GGC'),('GGC','CGC')]:
                args=(298.15,.1,k(source,.1),k(source,1.),k(target,.1),p(source,.1),p(source,1.),p(target,.1))
                def evaluate(ratio,model):
                    try:return gated_transfer(*args,ratio,n,1.107/.8903,model)[:2]
                    except ValueError:return (None,None)
                q,qp=evaluate(intrinsic,'quantum_overlap'); cl,cp=evaluate(10.15,'classical_activated')
                common=dict(exponent=power,sites=n,q_intrinsic_KIE=intrinsic,c_intrinsic_KIE=10.15,
                            source='Rangadurai2020 Fig6; Tao2024 Table 1; Slocombe2023 theoretical control',
                            calibration='source H/D and target H-rich only, as V5, separate local KIE scenarios')
                result.append(row('DNA gated exchange',target,k(target,1.),q,cl,None,power==1. and n==1,unit='s^-1',
                                  observation_pm=float(data[target,1.]['k_ex_reported_plusminus']),**common))
                result.append(row('DNA gated population',target,p(target,1.),qp,cp,None,power==1. and n==1,unit='fraction',observation_pm=None,**common))
    return result

def ribosome():
    result=[]
    for n in [1,2,3]:
        for fr in [2500.,3000.,3500.]:
            for ft in [1000.,1500.,2000.]:
                for g in [0.,.25,.5]:
                    for r in read('ribosome.csv')[1:]:
                        x=float(r['d2o_fraction']); obs=float(r['normalized_rate'])
                        q=inventory(310.15,x,n,fr,ft,g,True); cl=inventory(310.15,x,n,fr,ft,g,False)
                        primary=(n,fr,ft,g)==(3,3000.,1500.,.25)
                        result.append(row('PTC endpoint' if x==1 else 'PTC interior inventory',str(x),obs,q,cl,None,primary,
                            sites=n,reactant_cm=fr,ts_cm=ft,gate_fraction=g,unit='normalized rate',source='Kuhlenkoetter2011 Fig3 graphical/rounded',
                            observation_pm=None,calibration='H2O normalization; mode frequencies and gate are hypothetical'))
    # Separate H+D-calibrated curve exercise: endpoints are training only.
    # Model Q has one adjustable TS frequency scale, C one per-site penalty.
    # Same three-site coupling scenario and fixed gate; no interior point in fit.
    for g in [0.,.25,.5]:
        h,d=.8,.1; T=310.15; n=3; fr=3000.
        ft=brentq(lambda f:coupled_inventory(T,1.,n,fr,f,g,True)-d/h,200.,4000.)
        penalty=brentq(lambda p:coupled_inventory(T,1.,n,fr,fr,g,False,p)-d/h,.001,1.)
        for raw in read('ribosome.csv')[1:-1]:
            x=float(raw['d2o_fraction']);obs=float(raw['normalized_rate'])
            q=coupled_inventory(T,x,n,fr,ft,g,True);cl=coupled_inventory(T,x,n,fr,fr,g,False,penalty)
            empirical=(1-x+x*(d/h)**(1/n))**n
            result.append(row('PTC coupled inventory',str(x),obs,q,cl,empirical,g==.25,unit='normalized rate',
                gate_fraction=g,sites=n,reactant_cm=fr,ts_cm=ft,c_site_penalty=penalty,
                observation_pm=None,source='Kuhlenkoetter2011 Fig3 graphical; rounded H/D endpoints',
                calibration='both endpoints; interior only scored; illustrative coupled Hessians'))
    return result

def optical():
    # Eight idealized sites, not PDB coordinates. J scale source Babcock 2024 (~60 cm^-1).
    n=8; factor=2*np.pi*c*100*1e-9
    site=np.linspace(-100,100,n); H=np.diag(site)
    for i in range(n):H[i,(i+1)%n]=H[(i+1)%n,i]=60.
    eigen,vec=eigh(H); bright=np.ones(n)/np.sqrt(n)
    # Hypothetical Gaussian excitation spectrum around observed absorption max 277 nm.
    def pump(wave):
        det=1e7/wave-1e7/277-eigen
        w=np.exp(-.5*(det/CFG['opt_linewidth_cm'])**2)*abs(vec.T@bright)**2
        w/=w.sum()
        return (vec*w)@vec.T
    H=H*factor; kr=.05; G=kr*np.ones((n,n)); loss=lambda y:kr*(1-y)/y
    obs={(r['sample'],int(r['wavelength_nm'])):float(r['yield_fraction']) for r in read('optical.csv')}
    out=[]
    for dc in CFG['opt_dephasing_grid_cm']:
        for qmode in ['collective']:
            def eval_model(kind,lam,wl):
                f=np.full(n,lam*loss(obs['TuD',wl]))
                rho=pump(wl)
                if kind=='Q': return optical_integrals(H,G,f,dc*factor,rho)[:2]
                return optical_hopping(H,G,f,dc*factor,rho)[:2]
            scales={kind:math.exp(brentq(lambda z:eval_model(kind,math.exp(z),280)[0]-obs['MT',280],-15,15)) for kind in ['Q','C']}
            q,tq=eval_model('Q',scales['Q'],295); cl,tc=eval_model('C',scales['C'],295)
            out.append(row('Optical yield','295 nm',obs['MT',295],q,cl,None,dc==CFG['opt_primary_dephasing_cm'],
                dephasing_cm=dc,q_loss_scale=scales['Q'],c_loss_scale=scales['C'],q_lifetime_ns=tq,c_lifetime_ns=tc,
                unit='fraction',source='Babcock2024 Table 1',observation_pm=.016,calibration='280 nm MT & TuD, 295 nm TuD; illustrative network not native'))
    # Real empirical diffusion-length benchmark: independent published FRET prediction is a contextual reference only.
    return out

def rna():
    d=read('rna_p5ab.csv'); a={r['handle_kbp']:r for r in d if float(r['trap_pN_nm'])==.1}; b={r['handle_kbp']:r for r in d if float(r['trap_pN_nm'])==.035}
    def qpart(stiff):
        # harmonic trap quantum partition diagnostic, not RNA intramolecular mode.
        omega=math.sqrt(stiff*1e-3/(CFG['rna_effective_mass_Da']*AMU))
        x=hbar*omega/(2*Boltzmann*296.15)
        return x/math.sinh(x)
    result=[]
    for h in a:
        for rate_col,pm_col in [('rate_s_inv','rate_pm'),('rate_cutoff_s_inv','rate_cutoff_pm')]:
            others=[math.log(float(b[z][rate_col])/float(a[z][rate_col])) for z in a if z!=h]
            cl=float(a[h][rate_col])*math.exp(np.mean(others))
            # Finite-mass oscillator contribution at a common, fixed trap stiffness;
            # fit empirical ratio on other handles after removing identical correction.
            corr=qpart(.035)/qpart(.1)
            q=float(a[h][rate_col])*math.exp(np.mean(np.array(others)-math.log(corr)))*corr
            result.append(row('RNA P5ab rate cutoff 0.1 s' if 'cutoff' in rate_col else 'RNA P5ab rate',h+' kbp',
                float(b[h][rate_col]),q,cl,cl,True,unit='s^-1',observation_pm=float(b[h][pm_col]),
                source='Wen2007 Table 1',calibration='three other handle pairs + this handle stiff-trap rate',
                q_partition_ratio=corr,meaning='instrument-response control; not molecular Q folding'))
    return result

def summarize(rows):
    groups=list(dict.fromkeys(r['group'] for r in rows))
    ret=[]
    for g in groups:
        allr=[r for r in rows if r['group']==g and r['primary']]
        rr=[r for r in allr if r['status']=='paired']
        if not rr:continue
        qa=np.array([r['quantum_APE'] for r in rr]); ca=np.array([r['classical_APE'] for r in rr])
        ea=[r['effective_APE'] for r in rr if r['effective_APE'] is not None]
        ret.append(dict(group=g,n=len(rr),primary_infeasible=len(allr)-len(rr),q_MAPE=qa.mean(),c_MAPE=ca.mean(),
            effective_MAPE=np.mean(ea) if ea else None,Q_wins=int(np.sum(ca-qa>1e-8)),ties=int(np.sum(abs(ca-qa)<=1e-8)),
            C_wins=int(np.sum(qa-ca>1e-8)),Q_log_RMSE=float(np.sqrt(np.mean([math.log(r['quantum']/r['observed'])**2 for r in rr]))),
            C_log_RMSE=float(np.sqrt(np.mean([math.log(r['classical']/r['observed'])**2 for r in rr])))))
    return ret

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    rows=slo_dm()+slo_variants()+dna()+ribosome()+optical()+rna()
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(out/'predictions_v6.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    summary=summarize(rows); write_csv(out/'summary_v6.csv',summary)
    (out/'config.json').write_text(json.dumps(CFG,indent=2))
    (out/'summary_v6.json').write_text(json.dumps(summary,indent=2))
    # Numerical checks, same kernels at higher basis and quadrature. No selected test target tuning.
    conv=[]
    for r0,g,T in [(.6,400.,283.15),(1.,400.,313.15),(.65,1600.,303.15),(2.4,165.,283.15)]:
        base=pcet_ratio(T,r0,g,n=16,order=96)
        refined=pcet_ratio(T,r0,g,n=24,order=144)
        conv.append(dict(r0_A=r0,gate_cm=g,T_K=T,base_KIE=base,refined_KIE=refined,relative_difference=abs(base/refined-1)))
    write_csv(out/'pcet_convergence.csv',conv)
    # Optical migration control: no molecular distance or lifetime input claimed.
    t=np.linspace(0,10,101); q,c=uniform_exciton_msd(t,1.,1.)
    write_csv(out/'optical_msd_dimensionless.csv',[dict(time_gamma_units=a,q_msd_lattice_units=b,c_msd_lattice_units=d) for a,b,d in zip(t,q,c)])
    # Explicit same-input coherent-wave equivalence at zero dephasing.
    H=np.array([[0.,1.],[1.,.2]]);G=np.array([[.1,.1],[.1,.1]]);psi=np.array([1.,1j])/np.sqrt(2)
    qy,qt,*_=optical_integrals(H,G,.3,0.,np.outer(psi,psi.conj()))
    wy,wt=coupled_dipole_amplitude(H,G,.3,psi)
    (out/'optical_wave_equivalence.json').write_text(json.dumps(dict(q_yield=qy,wave_yield=wy,q_survival_ns=qt,wave_survival_ns=wt),indent=2))
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(2,2,figsize=(10,8),layout='constrained')
    panels=[('SLO variants', ['SLO nested KIE','SLO nested conditional D','SLO nested absolute D','DM conditional','DM absolute']),
            ('DNA', ['DNA gated exchange','DNA gated population','DNA exchange','DNA population']),('Ribosome (scenario)', ['PTC endpoint','PTC interior inventory','PTC coupled inventory']),
            ('Optical and RNA controls',['Optical yield','RNA P5ab rate','RNA P5ab rate cutoff 0.1 s'])]
    for ax,(title,names) in zip(axs.flat,panels):
        rr=[next(s for s in summary if s['group']==g) for g in names]
        y=np.arange(len(rr)); bq=ax.barh(y-.18,[s['q_MAPE'] for s in rr],.34,color='#216a78',label='Quantum-informed')
        bc=ax.barh(y+.18,[s['c_MAPE'] for s in rr],.34,color='#b07845',label='Classical reference')
        ax.bar_label(bq,fmt='%.1f',fontsize=8,padding=2);ax.bar_label(bc,fmt='%.1f',fontsize=8,padding=2)
        ax.set_yticks(y,[s['group'].replace('SLO variants ','').replace('SLO nested ','').replace('RNA P5ab ','P5ab ') for s in rr]); ax.invert_yaxis()
        ax.set_xlim(0,max(1,max(s[k] for s in rr for k in ['q_MAPE','c_MAPE']))*1.24); ax.set_xlabel('MAPE (%) — lower is better')
        ax.set_title(title);ax.grid(axis='x',alpha=.17)
    axs[0,0].legend(fontsize=8,loc='lower right')
    fig.savefig(out/'v6_comparative_errors.pdf');fig.savefig(out/'v6_comparative_errors.png',dpi=200);plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    rr=[r for r in rows if r['group']=='SLO nested KIE' and r['primary']]
    x=np.arange(len(rr))
    axs[0].errorbar(x,[r['observed'] for r in rr],yerr=[r['observation_pm'] for r in rr],fmt='ko',label='Published 40 C',capsize=2)
    for k,col,lab in [('quantum','#216a78','PCET'),('classical','#b07845','Activated'),('effective','#888888','Empirical temp. response')]:
        axs[0].plot(x,[r[k] if r[k] is not None else np.nan for r in rr],'o',color=col,label=lab,alpha=.8)
    axs[0].set_xticks(x,[r['item'] for r in rr],rotation=55,ha='right');axs[0].set_ylabel('Kinetic isotope effect');axs[0].set_title('(a) SLO variant transfer');axs[0].legend(fontsize=7)
    pr=[r for r in rows if r['group'] in ['PTC endpoint','PTC interior inventory'] and r['primary']]
    pr=sorted(pr,key=lambda r:float(r['item']))
    for k,col,lab in [('quantum','#216a78','Harmonic Q'),('classical','#b07845','Gated C')]:
        axs[1].plot([0]+[float(r['item']) for r in pr],[1]+[r[k] for r in pr],'o-',color=col,label=lab)
    axs[1].plot([0]+[float(r['item']) for r in pr],[1]+[r['observed'] for r in pr],'kx',label='Graph/rounded data')
    axs[1].set_xlabel('D2O mole fraction');axs[1].set_ylabel('Normalized rate');axs[1].set_title('(b) PTC inventory (scenario)');axs[1].legend(fontsize=8)
    fig.savefig(out/'v6_condition_predictions.pdf');fig.savefig(out/'v6_condition_predictions.png',dpi=200);plt.close(fig)
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=ROOT/'v6_results');main(p.parse_args().output)
