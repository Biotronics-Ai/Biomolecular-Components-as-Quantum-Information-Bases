"""Postprocessing only; no model selection on test observations."""
from pathlib import Path
import csv,math,json,itertools
import numpy as np
from scipy.optimize import brentq
from physical_v6 import *
from validate import read,write_csv
from benchmark_v6 import CFG
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'v6_results'
def main():
    rows=list(csv.DictReader(open(OUT/'predictions_v6.csv')))
    variants={(r['variant'],int(r['temp_C'])):r for r in read('slo_variants_2019.csv')}
    kw=dict(lam=CFG['pcet_lam_kcal'],dg=CFG['pcet_dg_kcal'],stretch=CFG['pcet_stretch_cm'],
            n=CFG['pcet_states'],order=CFG['pcet_quadrature'])
    sensitivity=[]; ablation=[]
    for x in rows:
        if x['group']!='SLO nested KIE':continue
        v=x['item'];g=float(x['gate_cm']);r0=float(x['r0_A']); a,b=variants[v,10],variants[v,40]
        for a_sign,b_sign in itertools.product([-1,1],repeat=2):
            ka=float(a['KIE'])+a_sign*float(a['KIE_reported_pm']); kb=float(b['KIE'])+b_sign*float(b['KIE_reported_pm'])
            r=brentq(lambda d:math.log(pcet_ratio(283.15,d,g,**kw)/ka),max(0,r0-.3),r0+.3)
            q=pcet_ratio(313.15,r,g,**kw);cl=activated_kie(313.15,283.15,ka)
            sensitivity.append(dict(variant=v,source_sign=a_sign,target_sign=b_sign,gate_cm=g,observed_KIE=kb,q=q,c=cl,
                                    q_APE=abs(q/kb-1)*100,c_APE=abs(cl/kb-1)*100,advantage_pp=100*(abs(cl/kb-1)-abs(q/kb-1))))
        ca=pcet_kernel(313.15,r0,g,1.,quantum=False,**kw)
        cd=pcet_kernel(313.15,r0,g,MASS,quantum=False,**kw)
        q=pcet_ratio(313.15,r0,g,**kw)
        ablation.append(dict(variant=v,gate_cm=g,q_KIE=q,strict_classical_gap_KIE=ca/cd,
                            fitted_effective_activated_KIE=float(x['classical']),observed_KIE=float(x['observed']),
                            caveat='strict classical uses Q-calibrated displacement as mechanism ablation, not equally calibrated primary reference'))
    write_csv(OUT/'slo_nested_corners.csv',sensitivity);write_csv(OUT/'pcet_classical_gap_ablation.csv',ablation)
    # Correlated derived readouts are kept separate from independent target counts.
    derived=[]
    lookup={(r['group'],r['item']):r for r in rows if r['primary']=='True'}
    for v in sorted({z[0] for z in variants}):
        h=float(variants[v,40]['kH_s_inv'])
        for proto in ['SLO variants','SLO nested']:
            k=lookup[proto+' KIE',v]; dr=lookup[proto+' absolute D',v]
            hp=float(k['quantum'])*float(dr['quantum'])
            derived.append(dict(group=proto+' shared H rate',item=v,observed=h,q=hp,c=hp,q_APE=100*abs(hp/h-1),c_APE=100*abs(hp/h-1),status='shared H estimator, not independent'))
    for proto in ['DNA','DNA gated']:
        for v in ['CGC','GGC']:
            kr=lookup[proto+' exchange',v]; pop=lookup[proto+' population',v]
            for prefix in ['forward','reverse']:
                def rr(k,p):
                    p=float(p)
                    return float(k)*(p if prefix=='forward' else 1-p)
                ob=rr(kr['observed'],pop['observed']);q=rr(kr['quantum'],pop['quantum']);cl=rr(kr['classical'],pop['classical'])
                derived.append(dict(group=proto+' apparent '+prefix,item=v,observed=ob,q=q,c=cl,q_APE=100*abs(q/ob-1),c_APE=100*abs(cl/ob-1),status='derived pooled two-state readout, not independent'))
    write_csv(OUT/'derived_readouts_v6.csv',derived)
    summary=list(csv.DictReader(open(OUT/'summary_v6.csv')))
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42})
    fig,ax=plt.subplots(figsize=(7.9,8.8),layout='constrained')
    yy=np.arange(len(summary)); q=np.array([float(s['q_MAPE']) for s in summary]);cl=np.array([float(s['c_MAPE']) for s in summary])
    ax.axhspan(-.5,7.5,color='#e8f3f4',alpha=.55)
    ax.axhspan(11.5,14.5,color='#fcf2e6',alpha=.65)
    for i,(a,b) in enumerate(zip(q,cl)): ax.plot([a,b],[i-.15,i+.15],color='#aaa',lw=1.1,zorder=1)
    ax.scatter(q,yy-.15,label='Quantum-informed',color='#216a78',s=35,zorder=3)
    ax.scatter(cl,yy+.15,label='Classical comparator',color='#b07845',marker='s',s=33,zorder=3)
    ep=[(float(s['effective_MAPE']),i) for i,s in enumerate(summary) if s['effective_MAPE']]
    ax.scatter([p[0] for p in ep],[p[1] for p in ep],marker='D',s=25,color='#555555',label='Effective control',zorder=4)
    names=[s['group'].replace('SLO variants ','SLO fixed: ').replace('SLO nested ','SLO nested: ').replace('PTC interior inventory','PTC interiors (H only)').replace('PTC coupled inventory','PTC interiors (H+D)').replace('RNA P5ab rate cutoff 0.1 s','RNA P5ab (0.1 s cutoff)') for s in summary]
    ax.set_xscale('log'); ax.set_yticks(yy,names,fontsize=10)
    ax.set_ylim(len(summary)-.55,-.55);ax.set_xlabel('Mean absolute percentage error (%) — log scale')
    ax.grid(axis='x',which='both',alpha=.2);ax.spines[['top','right']].set_visible(False)
    ax.legend(fontsize=9,loc='lower center',bbox_to_anchor=(.5,1.005),ncol=2,frameon=False)
    fig.savefig(OUT/'v6_all_protocols.pdf');fig.savefig(OUT/'v6_all_protocols.png',dpi=180);plt.close(fig)
    print('SLO conditional KIE corners:',sum(x['advantage_pp']>0 for x in sensitivity),'of',len(sensitivity))
if __name__=='__main__':main()
