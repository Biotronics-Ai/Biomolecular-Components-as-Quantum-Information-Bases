"""V7 retrospective refinements. Every target kept; no target-selected hyperparameters.
Run after V6, which provides converged PCET predictions for independent channels.
"""
import csv,json,math,itertools
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import logit,expit
from physical_v6 import R,MASS,pcet_ratio,activated_kie
from physical_v7 import *
from benchmark_v6 import row,summarize
from validate import read,write_csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'v7_results'
def read_v6():
    with open(ROOT/'v6_results/predictions_v6.csv') as f:return list(csv.DictReader(f))

def slo():
    """Two gate subensembles plus competitive activated/rigid mixtures.
    Both nested on the other ten variants. Fractions chosen from same
    11-point grid; only 10 C anchor is available for held-out variant.
    """
    ds=read('slo_variants_2019.csv'); z={(d['variant'],int(d['temp_C'])):d for d in ds}
    vs=list(dict.fromkeys(d['variant'] for d in ds))
    old=read_v6(); qold={(r['item'],float(r['gate_cm'])):float(r['quantum']) for r in old if r['group']=='SLO variants KIE' and r['status']=='paired'}
    gates=[89.,165.,400.,800.,1600.]
    weights=np.linspace(0,1,11)
    out=[]; details=[]
    for v in vs:
        train=[w for w in vs if w!=v]
        ka={w:float(z[w,10]['KIE']) for w in vs}; kb={w:float(z[w,40]['KIE']) for w in train}
        kc={w:math.sqrt(MASS)*(ka[w]/math.sqrt(MASS))**(283.15/313.15) for w in vs}
        def loss(p):return np.mean([math.log(p[w]/kb[w])**2 for w in train])
        candidates=[]
        # Rigid anchor is a true limiting Q channel, but also supplied to C.
        for a,b in itertools.combinations(gates+[0.],2):
            if not all((w,g) in qold for w in vs for g in (a,b) if g):continue
            for f in weights:
                p={w:parallel_isotope_ratio([qold[w,a] if a else ka[w],qold[w,b] if b else ka[w]],[f,1-f]) for w in vs}
                candidates.append((loss(p),a,b,float(f),p[v]))
        # select only by training log KIE. Strong C has same H-flux rule.
        qfit=min(candidates)
        cfit=min((loss(p),float(f),p[v]) for f in weights for p in [{w:parallel_isotope_ratio([kc[w],ka[w]],[f,1-f]) for w in vs}])
        # empirical free slope (one trained scalar); shared absolute H fit
        emp=ka[v]*math.exp(np.mean([math.log(kb[w]/ka[w]) for w in train]))
        ha=float(z[v,10]['kH_s_inv']);hb=float(z[v,40]['kH_s_inv'])
        hpred=ha*math.exp(np.median([math.log(float(z[w,40]['kH_s_inv'])/float(z[w,10]['kH_s_inv'])) for w in train]))
        kobs=float(z[v,40]['KIE']); common=dict(gate_1_cm=qfit[1],gate_2_cm=qfit[2],q_weight=qfit[3],c_weight=cfit[1],q_training_log_mse=qfit[0],c_training_log_mse=cfit[0],calibration='10 C anchor + other 10 variants; 40 C held out',source='Hu2019 Table 1')
        for group,obs,q,c,e in [('SLO parallel KIE',kobs,qfit[-1],cfit[-1],emp),('SLO parallel conditional D',hb/kobs,hb/qfit[-1],hb/cfit[-1],hb/emp),('SLO parallel absolute D',hb/kobs,hpred/qfit[-1],hpred/cfit[-1],hpred/emp)]:
            out.append(row(group,v,obs,q,c,e,**common))
        details.append({'variant':v,**common})
    write_csv(OUT/'slo_folds.csv',details)
    return out

def dm():
    """2017 leave-one-temperature-out; more calibration information than
    cross-publication V6. Fixed stiff PCET slope from 2014 anchor (not
    fitted to 2017). 2017 other temperatures calibrate only log intercept,
    as for activated and constant controls. H trend weighted log regression."""
    ds=read('slo_temperature.csv'); old=read_v6()
    rr={r['item']:r for r in old if r['group']=='DM conditional' and r['primary']=='True'}
    y=[]; T=np.array([float(r['temperature_C'])+273.15 for r in ds])
    h=np.array([float(r['k_H_s_inv']) for r in ds]); d=np.array([float(r['k_D_s_inv']) for r in ds])
    kr=h/d; var=np.array([(float(r['k_H_SE_s_inv'])/float(r['k_H_s_inv']))**2+(float(r['k_D_SE_s_inv'])/float(r['k_D_s_inv']))**2 for r in ds])
    anchor=read('slo_calibration.csv')[0]; ta=float(anchor['temperature_C'])+273.15; ka=float(anchor['KIE'])
    r0=float(next(iter(rr.values()))['r0_A']); gate=float(next(iter(rr.values()))['gate_cm'])
    qtrend=np.array([math.log(pcet_ratio(t,r0,gate,n=16,order=96)) for t in T])
    ctrend=np.array([math.log(activated_kie(t,ta,ka)) for t in T])
    for i,r in enumerate(ds):
        keep=np.arange(len(ds))!=i
        def pred(trend):return math.exp(trend[i]+np.average(np.log(kr[keep])-trend[keep],weights=1/var[keep]))
        q,c,e=pred(qtrend),pred(ctrend),pred(np.zeros(len(ds)))
        # Shared H log-Arrhenius trend learned only from remaining 2017 points.
        x=1000/T; w=np.array([float(t['k_H_s_inv'])/float(t['k_H_SE_s_inv']) for t in ds])
        fit=np.polyfit(x[keep],np.log(h[keep]),1,w=w[keep]);hp=math.exp(np.polyval(fit,x[i]))
        for group,hh in [('DM weighted LOTO conditional',h[i]),('DM weighted LOTO absolute',hp)]:
            y.append(row(group,r['temperature_C']+' C',d[i],hh/q,hh/c,hh/e,source='Hu2017 Table 1; Hu2014 fixed slope anchor',calibration='other five temperatures in 2017; not cross-publication blind transfer'))
    return y

def rna():
    a={r['handle_kbp']:r for r in read('rna_p5ab.csv') if float(r['trap_pN_nm'])==.1}
    b={r['handle_kbp']:r for r in read('rna_p5ab.csv') if float(r['trap_pN_nm'])==.035}
    rows=[]
    for key,pm,group in [('rate_s_inv','rate_pm','RNA weighted rate'),('rate_cutoff_s_inv','rate_cutoff_pm','RNA weighted cutoff')]:
        for v in a:
            others=[z for z in a if z!=v]
            y=np.array([math.log(float(b[z][key])/float(a[z][key])) for z in others])
            variance=np.array([(float(b[z][pm])/float(b[z][key]))**2+(float(a[z][pm])/float(a[z][key]))**2 for z in others])
            ratio=math.exp(np.average(y,weights=1/variance))
            cl=float(a[v][key])*ratio
            # finite oscillator correction common across handles and cancels under calibration
            q=cl
            rows.append(row(group,v+' kbp',float(b[v][key]),q,cl,float(a[v][key])*math.exp(y.mean()),
                        calibration='other three handle pairs; inverse propagated log variance; target stiff rate only',source='Wen2007 Table 1',meaning='instrument control, not folding NQE'))
    return rows

def dna():
    ds={(x['context'],float(x['d2o_fraction'])):x for x in read('dna.csv')}
    d=read('dna_tao_pmf.csv'); nmr=read('dna_nmr_2025.csv')[0]
    delta=(np.array([float(x['classical_delta_F_kcal'])-float(x['pimd_H_delta_F_kcal']) for x in d[:2]])*(1-1/MASS))
    T=298.15;x=.1;eta=1.107/.8903
    p=lambda a,f:float(ds[a,f]['p_excited_fraction'])
    k=lambda a,f:float(ds[a,f]['k_ex_s_inv'])
    rows=[]
    # New NMR local tautomer weight is contextual, not sequence-specific.
    # Same local weight used in both contexts -> exact cancellation in the
    # common calibrated isotope offset. Alternate weights are sensitivity only.
    for src,tgt in [('CGC','GGC'),('GGC','CGC')]:
        for w in [.2,.5,float(nmr['local_g_enol_fraction'])]:
            results={}
            for kind,dd in [('q',delta),('c',np.zeros(2))]:
                def pure(ph,off,w):
                    return brentq(lambda h:mixed_population(h,x,dd+off,w,T)-ph,1e-12,1-1e-12)
                # infer isotope shift using other context D, then target H-rich only.
                phs=(p(src,x)-x*p(src,1))/(1-x)
                off=brentq(lambda off:isotope_occupancy(phs,dd+off,w,T)-p(src,1),-10,10)
                ht=pure(p(tgt,x),off,w)
                dt=isotope_occupancy(ht,dd+off,w,T)
                kr=apparent_forward_wait(k(src,x),p(src,x),k(tgt,x),p(tgt,x),k(src,1),p(src,1),dt,x,eta)
                results[kind]=(dt,kr,off)
            common=dict(weight_g=w,q_offset=results['q'][2],c_offset=results['c'][2],calibration='source H/D + target H-rich; common local weight from NMR contextual scenario',source='Rangadurai2020; Tao2024; 2025 NMR contextual')
            primary=w==float(nmr['local_g_enol_fraction'])
            for group,obs,idx in [('DNA fractionated population',p(tgt,1),0),('DNA fractionated exchange',k(tgt,1),1)]:
                rows.append(row(group,tgt,obs,results['q'][idx],results['c'][idx],None,primary,**common))
        # H-rich only: test separately without fitted offset, not equivalent budget
        # to preceding source-context experiment; local weight held fixed.
        w=float(nmr['local_g_enol_fraction'])
        ph=brentq(lambda h:mixed_population(h,x,delta,w,T)-p(tgt,x),1e-12,1-1e-12)
        rows.append(row('DNA H-only branch population',tgt,p(tgt,1),isotope_occupancy(ph,delta,w,T),p(tgt,x),None,
                        weight_g=w,calibration='target H-rich only; imported NMR branch fraction; no source D'))
    return rows

def ptc():
    # Unequal reactant local stretches (illustrative OH/NH values), fixed
    # Hessian couplings and solvent frequency; only D/H endpoint fits TS scale.
    qfr=np.array([3200.,3400.,3500.]); T=310.15; g=.25
    rows=[]
    for gate in [0.,g,.5]:
        for solvent in [3200.,3400.,3600.]:
            def q(x,s):return fractionation_inventory(T,x,qfr,s*qfr,.15,.30,gate,True,solvent=solvent)
            def c(x,p):return fractionation_inventory(T,x,qfr,qfr,.15,.30,gate,False,p,solvent)
            sf=brentq(lambda s:q(1,s)-.125,.1,1.5)
            penalty=brentq(lambda p:c(1,p)-.125,.01,1.)
            for r in read('ribosome.csv')[1:-1]:
                x=float(r['d2o_fraction']);obs=float(r['normalized_rate'])
                emp=(1-x+x*.125**(1/3))**3
                rows.append(row('PTC equilibrium-fractionated inventory',str(x),obs,q(x,sf),c(x,penalty),emp,gate==g and solvent==3400.,
                       gate_fraction=gate,solvent_cm=solvent,ts_scale=sf,c_penalty=penalty,source='Kuhlenkoetter2011 Fig3',
                       calibration='H+D endpoints only; illustrative Hessian and shared reactant fractionation'))
    return rows

def optical():
    data={(int(r['wavelength_nm']),float(r['trp_mM'])):r for r in read('optical_trp_2026.csv')}
    rows=[]
    # Theory ratios apply at 280 nm. Transfer to 295 nm is an explicit
    # assumption; do not score absolute polymerization or call branches independent.
    for branch in ['bgA','raw']:
        col=branch+'_yield'
        def obs(w,c):return float(data[w,c][col])/float(data[w,0][col])
        def network(c):return float(data[280,c]['theoretical_relative_ratio_280'])
        # one common unknown quenching rate per model. Low-dose 280 nm only.
        kq=max(0,(network(.25)/obs(280,.25)-1)/.25)
        kc=max(0,(1/obs(280,.25)-1)/.25)
        for w,c in [(280,1.),(295,.25),(295,1.)]:
            rows.append(row('Optical added-Trp '+branch,f'{w} nm, {c:g} mM',obs(w,c),
                optical_ratio(c,kq,network(c)),optical_ratio(c,kc),None,branch=='bgA',
                wavelength_nm=w,trp_mM=c,q_k=kq,c_k=kc,source='Gassab and Craddock 2026 arXiv v1 Tables 2-3',
                calibration='280 nm .25 mM + unspiked each wavelength; same-study theory prior, extrapolation to 295 nm'))
    # Separate optical experiment: both 280 nm spiked doses calibrate
    # an equilibrium occupancy c/(Kd+c). Two fitted parameters per model.
    # Q changes the optical radiative branching factor; C changes
    # nonradiative loss. These are mechanism scenarios, not a witness.
    for branch in ['bgA','raw']:
        col=branch+'_yield'
        def base(w):return float(data[w,0][col])
        def obs(w,c):return float(data[w,c][col])/base(w)
        y0=base(280)
        for kind in ['Q','C']:
            vals=[]
            for dose in [.25,1.]:
                r=obs(280,dose)
                # normalized yield after saturation written in physical
                # radiative or nonradiative parameter.
                if kind=='Q':
                    vals.append(1-r*(1-y0)/(1-r*y0))
                else:vals.append((1/r-1)/(1-y0))
            a,b=vals;ratio=b/a
            kd=(ratio-1)/(4-ratio) if 1<ratio<4 else None
            if kd is None:raise ValueError('nonphysical saturation anchor')
            amp=b*(kd+1)
            if kind=='Q' and amp>1:raise ValueError('radiative suppression exceeds unity')
            if kind=='Q':qpar=(kd,amp)
            else:cpar=(kd,amp)
        def predict(kind,w,c):
            kd,amp=qpar if kind=='Q' else cpar
            effect=amp*c/(kd+c); y=base(w)
            return (1-effect)/(1-y*effect) if kind=='Q' else 1/(1+(1-y)*effect)
        for c in [.25,1.]:
            rows.append(row('Optical occupancy '+branch,f'295 nm, {c:g} mM',obs(295,c),predict('Q',295,c),predict('C',295,c),obs(280,c),
                        q_kd=qpar[0],q_amplitude=qpar[1],c_kd=cpar[0],c_amplitude=cpar[1],source='Gassab and Craddock 2026 v1 Table 2',
                        calibration='both 280 nm spiked yields; 295 nm unspiked baseline; same two parameters; radiative suppression vs nonradiative gain'))
    return rows

def main():
    OUT.mkdir(exist_ok=True)
    rows=slo()+dm()+dna()+ptc()+optical()+rna()
    # raw branch shown separately; not pooled with bgA primary.
    for r in rows:
        if r['group']=='Optical added-Trp raw':r['primary']=True
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT/'predictions_v7.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    result=summarize(rows);write_csv(OUT/'summary_v7.csv',result)
    (OUT/'summary_v7.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))
    # Preserve every V6 protocol and append all V7 refinements; not a "best of".
    old=list(csv.DictReader(open(ROOT/'v6_results/summary_v6.csv')))
    for r in old:r['version']='V6'
    for r in result:r['version']='V7'
    allr=old+result
    write_csv(OUT/'all_protocols_v6_v7.csv',allr)
    plt.rcParams.update({'font.size':8.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(11,8.2),layout='constrained',gridspec_kw={'width_ratios':[1.12,1]})
    for ax,records,title in zip(axs,[old,result],['(a) Previous V6 protocols','(b) V7 refinements']):
        y=np.arange(len(records));q=np.array([float(r['q_MAPE']) for r in records]);c=np.array([float(r['c_MAPE']) for r in records])
        for i,(a,b) in enumerate(zip(q,c)):ax.plot([max(a,.01),max(b,.01)],[i-.13,i+.13],color='#bbb',lw=.9,zorder=1)
        ax.scatter(np.maximum(q,.01),y-.13,color='#216a78',s=32,label='Quantum-informed',zorder=3)
        ax.scatter(np.maximum(c,.01),y+.13,color='#b07845',marker='s',s=31,label='Gated/effective classical',zorder=3)
        ee=[(float(r['effective_MAPE']),i) for i,r in enumerate(records) if r['effective_MAPE'] not in [None,'']]
        ax.scatter([max(a,.01) for a,i in ee],[i for a,i in ee],color='#555',marker='D',s=20,label='Empirical control',zorder=4)
        names=[r['group'].replace('SLO variants ','SLO fixed: ').replace('SLO nested ','SLO nested: ').replace('SLO parallel ','SLO parallel: ').replace('PTC equilibrium-fractionated inventory','PTC fractionated inventory') for r in records]
        ax.set_yticks(y,names);ax.invert_yaxis();ax.set_xscale('log');ax.set_xlabel('MAPE (%) — lower is better');ax.set_title(title);ax.grid(axis='x',which='both',alpha=.18)
    axs[1].legend(loc='lower center',bbox_to_anchor=(.55,-.13),fontsize=8,frameon=False)
    fig.savefig(OUT/'v7_all_protocols.pdf');fig.savefig(OUT/'v7_all_protocols.png',dpi=200);plt.close(fig)
    # Paper figure avoids shrinking the 33-row audit onto one page.
    fig,ax=plt.subplots(figsize=(7.2,7.5),layout='constrained')
    y=np.arange(len(result));q=np.array([r['q_MAPE'] for r in result]);cl=np.array([r['c_MAPE'] for r in result])
    for i,(qv,cv) in enumerate(zip(q,cl)):
        ax.plot([qv,cv],[i-.14,i+.14],color='#aaa',zorder=1,lw=.9)
    ax.scatter(q,y-.14,color='#216a78',s=37,label='Quantum-informed',zorder=3)
    ax.scatter(cl,y+.14,color='#b07845',s=34,marker='s',label='Classical / effective',zorder=3)
    ee=[(r['effective_MAPE'],i) for i,r in enumerate(result) if r['effective_MAPE'] is not None]
    ax.scatter([v for v,i in ee],[i for v,i in ee],s=24,color='#555',marker='D',label='Empirical control',zorder=4)
    names=[r['group'].replace('SLO parallel ','SLO parallel: ').replace('DM weighted LOTO ','DM LOTO: ').replace('DNA fractionated ','DNA: ').replace('PTC equilibrium-fractionated inventory','PTC fractionated inventory') for r in result]
    ax.set_yticks(y,names,fontsize=9);ax.invert_yaxis();ax.set_xscale('log')
    ax.set_xlabel('Mean absolute percentage error (%) — lower is better')
    ax.grid(axis='x',which='both',alpha=.2);ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=8)
    fig.savefig(OUT/'v7_refinement_errors.pdf');fig.savefig(OUT/'v7_refinement_errors.png',dpi=200);plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(8.8,4),layout='constrained')
    for ax,group,title in [(axs[0],'PTC equilibrium-fractionated inventory','PTC inventory'),(axs[1],'Optical added-Trp bgA','Optical dose transfer')]:
        rr=[r for r in rows if r['group']==group and r['primary']]
        x=np.arange(len(rr)); ax.plot(x,[r['observed'] for r in rr],'ko',label='Published')
        for key,lab,col,m in [('quantum','Quantum-informed','#216a78','o'),('classical','Classical','#b07845','s'),('effective','Empirical','#555','D')]:
            if all(r[key] is not None for r in rr):ax.plot(x,[r[key] for r in rr],marker=m,ls='none',label=lab,color=col)
        ax.set_xticks(x,[r['item'].replace(', ','\n') for r in rr]);ax.set_title(title);ax.set_ylabel('Normalized rate / yield');ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.savefig(OUT/'v7_condition_predictions.pdf');fig.savefig(OUT/'v7_condition_predictions.png',dpi=200);plt.close(fig)
if __name__=='__main__':main()
