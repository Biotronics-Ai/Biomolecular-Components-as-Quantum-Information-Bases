"""V8 traceable final comparison; previous V7 results are immutable.

The three preidentified unsuccessful transfer exercises are revised;
the two occupancy rows are refreshed with the source version 2 data. One-anchor data budgets do not change. The new
central point policies are retrospective, physics/identifiability
motivated, not validated prospective model selection. All original
results and their failure conditions are retained in v7_results.
"""
import csv, math, json
from pathlib import Path
import numpy as np
from physical_v6 import MASS
from physical_v8 import *
from benchmark_v6 import row,summarize
from validate import read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'v8_results'
TARGETED={
 'DNA H-only branch population':'DNA H-only sign-gated population',
 'Optical added-Trp bgA':'Optical one-anchor bgA',
 'Optical added-Trp raw':'Optical one-anchor raw',
}
REPLACEMENTS={**TARGETED,'Optical occupancy bgA':'Optical occupancy bgA','Optical occupancy raw':'Optical occupancy raw'}
def dna():
    source=read('dna_tao_pmf.csv')
    shift=np.array([(float(r['classical_delta_F_kcal'])-float(r['pimd_H_delta_F_kcal']))*(1-1/MASS) for r in source[:2]])
    ds={(r['context'],float(r['d2o_fraction'])):r for r in read('dna.csv')}
    results=[]
    for context in ['CGC','GGC']:
        ph=float(ds[context,.1]['p_excited_fraction'])
        q,lo,hi,unresolved=dna_partial_identification(ph,.1,shift,298.15)
        # H-only C has no identified isotope equilibrium shift.
        c=ph
        obs=float(ds[context,1.]['p_excited_fraction'])
        results.append(row('DNA H-only sign-gated population',context,obs,q,c,None,
            interval_lo=lo,interval_hi=hi,sign_unresolved=unresolved,interval_covers_observation=lo<=obs<=hi,
            shift_1_kcal=float(shift[0]),shift_2_kcal=float(shift[1]),
            calibration='same H-rich anchor only; no local branch identification; no D fit',
            source='Rangadurai2020 Fig6; Tao2024 PMF scenario',
            interpretation='point sign-gate; scenario envelope is not a confidence interval'))
    return results

def optical():
    d={(int(r['wavelength_nm']),float(r['trp_protein_molar_ratio'])):r for r in read('optical_trp_2026_v2.csv')}
    rows=[]
    for branch in ['bgA','raw']:
        col=branch+'_yield'
        def base(w):return float(d[w,0.][col])
        def obs(w,r):return float(d[w,r][col])/base(w)
        for w,r in [(280,1.),(295,.25),(295,1.)]:
            q,lo,hi,B=optical_partial_identification(base(280),obs(280,.25),.25,base(w),r)
            observed=obs(w,r)
            # Independent-radiative and nonradiative parameterizations give
            # an identical profile, so the same minimax log-loss center.
            c=q
            rows.append(row('Optical one-anchor '+branch,f'{w} nm, {r:g}:1',observed,q,c,None,
              wavelength_nm=w,trp_protein_molar_ratio=r,interval_lo=lo,interval_hi=hi,
              interval_covers_observation=lo<=observed<=hi,anchor_B=B,
              source='Gassab & Craddock arXiv:2604.18604v2 Tables2-3',
              calibration='unspiked each wavelength and 280nm 0.25:1 only; Kc profiled over [0,infinity)',
              interpretation='matched radiative/nonradiative admissible set; minimax log midpoint'))
        # Two 280 nm dose anchors already appeared in V7. Repeat using
        # exact v2 table means; no extra target information.
        A=[(1/obs(280,r)-1)/(1-base(280)) for r in [.25,1.]]
        ratio=A[1]/A[0]
        if not 1<ratio<4:raise ValueError('no nonnegative finite saturation fit')
        Kc=(ratio-1)/(4-ratio); b=A[1]*(Kc+1)
        K,a=radiative_parameters(Kc,b)
        for r in [.25,1.]:
            q=normalized_yield_radiative(base(295),r,K,a)
            c=normalized_yield_nonradiative(base(295),r,Kc,b)
            rows.append(row('Optical occupancy '+branch,f'295 nm, {r:g}:1',obs(295,r),q,c,obs(280,r),
                      wavelength_nm=295,trp_protein_molar_ratio=r,
                      q_K=K,q_a=a,c_Kc=Kc,c_b=b,source='Gassab & Craddock arXiv:2604.18604v2 Table2',
                      calibration='both spiked 280nm anchors + unspiked 295nm, same budget as V7'))
    return rows

def main():
    OUT.mkdir(exist_ok=True)
    with open(ROOT/'v7_results/summary_v7.csv') as f:old=list(csv.DictReader(f))
    # Original V7 condition predictions are kept exactly. Select unchanged
    # primary rows for the final V8 comparison, and add explicit new rows.
    with open(ROOT/'v7_results/predictions_v7.csv') as f:previous=list(csv.DictReader(f))
    latest=dna()+optical()
    new_summary={s['group']:s for s in summarize(latest)}
    final=[]
    for r in old:
        if r['group'] in REPLACEMENTS:
            z=dict(new_summary[REPLACEMENTS[r['group']]])
            z['previous_group']=r['group'];z['version']='V8'
        else:
            z=dict(r);z['previous_group']=r['group'];z['version']='V7 retained'
        final.append(z)
    def write(path,rows):
        keys=list(dict.fromkeys(k for r in rows for k in r))
        with open(path,'w',newline='') as f:
            w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
    write(OUT/'refined_predictions_v8.csv',latest)
    write(OUT/'final_summary_v8.csv',final)
    write(OUT/'all_final_predictions_v8.csv',[dict(r,version='V7 retained') for r in previous if r['primary']=='True' and r['group'] not in REPLACEMENTS]+[dict(r,version='V8') for r in latest])
    changes=[]
    for old_name,new_name in TARGETED.items():
        a=next(r for r in old if r['group']==old_name);b=new_summary[new_name]
        changes.append(dict(old_protocol=old_name,new_protocol=new_name,V7_Q_MAPE=float(a['q_MAPE']),V7_C_MAPE=float(a['c_MAPE']),V8_Q_MAPE=b['q_MAPE'],V8_C_MAPE=b['c_MAPE']))
    write(OUT/'targeted_improvements.csv',changes)
    (OUT/'final_summary_v8.json').write_text(json.dumps(final,indent=2))
    print(json.dumps(changes,indent=2))
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    colorq='#216a78';colorc='#b07845';colore='#555555'
    fig,ax=plt.subplots(figsize=(7.6,7.0),layout='constrained')
    y=np.arange(len(final));q=np.array([float(r['q_MAPE']) for r in final]);c=np.array([float(r['c_MAPE']) for r in final])
    names=[r['group'].replace('SLO parallel ','SLO: ').replace('DM weighted LOTO ','DM LOTO: ').replace('PTC equilibrium-fractionated inventory','PTC fractionated inventory').replace('DNA H-only sign-gated population','DNA H-only (sign-gated)') for r in final]
    for i,(u,v) in enumerate(zip(q,c)):
        if u+1e-8<v:ax.axhspan(i-.45,i+.45,color='#e9f4f3',zorder=0)
        ax.plot([u,v],[i-.14,i+.14],color='#999',lw=1,zorder=1)
    ax.scatter(q,y-.14,c=colorq,s=38,label='Quantum-informed',zorder=3)
    ax.scatter(c,y+.14,c=colorc,s=35,marker='s',label='Matched classical/effective',zorder=3)
    ee=[(float(r['effective_MAPE']),i) for i,r in enumerate(final) if r['effective_MAPE'] not in [None,'']]
    ax.scatter([v for v,i in ee],[i for v,i in ee],c=colore,marker='D',s=25,label='Separate empirical',zorder=4)
    ax.set_yticks(y,names);ax.invert_yaxis();ax.set_xlabel('MAPE (%) — lower is better');ax.grid(axis='x',alpha=.22)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=8)
    fig.savefig(OUT/'v8_final_comparison.pdf');fig.savefig(OUT/'v8_final_comparison.png',dpi=220);plt.close(fig)

    fig,axs=plt.subplots(1,3,figsize=(10.2,3.7),layout='constrained')
    for ax,group,title in zip(axs,['DNA H-only sign-gated population','Optical one-anchor bgA','Optical one-anchor raw'],['DNA: population','MT: background-corrected','MT: raw']):
        rr=[r for r in latest if r['group']==group]; x=np.arange(len(rr))
        factor=100 if group.startswith('DNA') else 1
        lo=np.array([r['interval_lo']*factor for r in rr]);hi=np.array([r['interval_hi']*factor for r in rr])
        pp=np.array([r['quantum']*factor for r in rr]);ob=np.array([r['observed']*factor for r in rr])
        ax.vlines(x,lo,hi,color='#91bac0',lw=5,label='Admissible profile')
        ax.scatter(x,pp,color=colorq,s=45,marker='D',label='Q/C point',zorder=3)
        ax.scatter(x,ob,facecolors='white',edgecolors='black',s=50,label='Observed',zorder=4)
        ax.set_xticks(x,[r['item'].replace(', ','\n') for r in rr],fontsize=8)
        ax.set_title(title,fontsize=10);ax.set_ylabel('Population (%)' if factor==100 else 'Relative fluorescence yield')
        ax.grid(axis='y',alpha=.2)
    axs[0].legend(loc='best',fontsize=7,frameon=False)
    fig.savefig(OUT/'v8_profile_predictions.pdf');fig.savefig(OUT/'v8_profile_predictions.png',dpi=220);plt.close(fig)

if __name__=='__main__':main()
