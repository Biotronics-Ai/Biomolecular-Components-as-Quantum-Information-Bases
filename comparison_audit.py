"""V5 consolidated retrospective predictive-error audit; no refitting.
Run after V1-V4 scripts. The DNA comparator alone has a gated architecture.
Output pairs preserve target/condition provenance and infeasible cases.
"""
import argparse, csv, json, math
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from validate import write_csv

ROOT=Path(__file__).resolve().parent
TOL=1e-8
QCOL='#216a78'; CCOL='#b27845'; EFCOL='#8b9097'

def read_csv(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))

def ape(y,p):
    return 100*abs(p/y-1)

def winner(q,c):
    return 'tie' if abs(q-c)<=TOL else 'quantum' if q<c else 'classical'

def pair(domain,protocol,condition,observable,unit,observed,q_model,c_model,q,c,comparator,role,source,settings='',q_status='ok',c_status='ok'):
    y=float(observed); valid=q_status=='ok' and c_status=='ok' and q is not None and c is not None
    qe=ape(y,float(q)) if valid else None
    ce=ape(y,float(c)) if valid else None
    return dict(domain=domain,protocol=protocol,condition=condition,observable=observable,unit=unit,
        observed=y,quantum_model=q_model,classical_model=c_model,quantum_prediction=q,classical_prediction=c,
        quantum_APE_pct=qe,classical_APE_pct=ce,classical_minus_quantum_pp=ce-qe if valid else None,
        winner=winner(qe,ce) if valid else 'infeasible',comparator_type=comparator,role=role,
        settings=settings,quantum_status=q_status,classical_status=c_status,source_file=source)

def build_pairs(root=ROOT):
    rows=[]
    s=read_csv(root/'fair_results/slo_predictions.csv')
    grouped=defaultdict(dict)
    for r in s:grouped[r['protocol'],float(r['temperature_C'])][r['model']]=r
    for (protocol,temp), g in sorted(grouped.items()):
        q=g['quantum_rigid']
        for qm in [m for m in g if m=='quantum_rigid' or m.startswith('quantum_sampling_')]:
            for cm in (['classical_activated','empirical_constant_ratio']+(['empirical_two_parameter_arrhenius'] if 'empirical_two_parameter_arrhenius' in g else [])) if qm=='quantum_rigid' else ['classical_activated']:
                a,b=g[qm],g[cm]
                role='primary' if qm=='quantum_rigid' and cm=='classical_activated' else 'alternative'
                rows.append(pair('SLO',protocol,f'{temp:g} C','D rate','s^-1',a['observed_D_s_inv'],qm,cm,
                                 float(a['predicted_D_s_inv']),float(b['predicted_D_s_inv']),
                                 'activated (not gated)' if cm=='classical_activated' else 'empirical rate ratio (not gated)',
                                 role,'fair_results/slo_predictions.csv'))
    g=read_csv(root/'gated_results/dna_gated_predictions.csv')
    grouped=defaultdict(dict)
    for r in g:grouped[tuple(r[k] for k in ('calibration_context','withheld_context','sites','viscosity_ratio','intrinsic_KIE_scenario'))][r['model']]=r
    for (source,target,n,eta,R),d in sorted(grouped.items()):
        if 'quantum_overlap' not in d or 'classical_activated' not in d:continue
        q,c=d['quantum_overlap'],d['classical_activated']
        primary=n=='1' and float(eta)>1 and float(R)==10.15
        role='primary' if primary else 'scenario_sensitivity'
        config=f'n={n}; eta_ratio={float(eta):.9g}; Kloc={R}'
        for obs,obskey,pkey,unit in [('D exchange rate','reported_s_inv','prediction_s_inv','s^-1'),('D excited-state population','reported_population','predicted_population','fraction')]:
            rows.append(pair('DNA',f'{source} to {target}',target,obs,unit,q[obskey],'gated quantum overlap','gated activated',
                     float(q[pkey]) if q[pkey] else None,float(c[pkey]) if c[pkey] else None,'gated activated',role,
                     'gated_results/dna_gated_predictions.csv',config,q['status'],c['status']))
    # Previous architecture (same inputs), useful as a distinct reference not the final gated matchup.
    for (source,target,n,eta,R),d in sorted(grouped.items()):
        if 'single_barrier_eckart' not in d or 'single_barrier_activated' not in d:continue
        q,c=d['single_barrier_eckart'],d['single_barrier_activated']
        rows.append(pair('DNA',f'{source} to {target}',target,'D exchange rate','s^-1',q['reported_s_inv'],'single barrier Eckart','single barrier activated',
                         float(q['prediction_s_inv']) if q['prediction_s_inv'] else None,float(c['prediction_s_inv']) if c['prediction_s_inv'] else None,
                         'single barrier activated (not gated)','previous_architecture','gated_results/dna_gated_predictions.csv',
                         f'n={n}; eta_ratio={float(eta):.9g}',q['status'],c['status']))
    rib=read_csv(root/'fair_results/ribosome_equally_calibrated.csv')
    rg=defaultdict(dict)
    for r in rib:rg[float(r['width_A']),float(r['prefactor_exponent'])][r['model']]=r
    for (width,ex),d in sorted(rg.items()):
        q,c=d['exact_Eckart'],d['classical_activated']
        rows.append(pair('Ribosome','H-only calibration',f'{width:g} A; a={ex:g}','D rate','s^-1',q['observed_D_s_inv'],'exact Eckart','classical step transmission',
                         float(q['predicted_D_s_inv']),float(c['predicted_D_s_inv']),'classical step (not gated)',
                         'primary' if ex==.5 else 'scenario_sensitivity','fair_results/ribosome_equally_calibrated.csv'))
    # Same calibrated optical gain can equivalently be represented by changing
    # nonradiative instead of radiative competition; test algebraic equivalence.
    o=read_csv(root/'data/optical.csv')
    yy={(r['sample'],int(r['wavelength_nm'])):float(r['yield_fraction']) for r in o}
    G=yy['MT',280]/(1-yy['MT',280])*(1-yy['TuD',280])/yy['TuD',280]
    M=json.loads((root/'precision_results/parameters.json').read_text())['optical']['spectral_moment_ratio']
    y=yy['TuD',295]; ref=yy['MT',295]; g=G*M
    p_q=g*y/(1-y+g*y)
    p_c=y/(y+(1-y)/g)
    rows.append(pair('Optical','280 to 295 nm','295 nm MT','fluorescence yield','fraction',ref,'effective radiative gain','equivalent nonradiative branching',
                     p_q,p_c,'effective branching (not gated)','effective_equivalence','data/optical.csv; precision_results/parameters.json'))
    rows.append(pair('Optical','280 to 295 nm','295 nm MT','fluorescence yield','fraction',ref,'effective radiative gain','no-change baseline',
                     p_q,y,'uncalibrated no-change (not gated)','effective_control','data/optical.csv; precision_results/parameters.json'))
    return rows

def derived_pairs(rows,root=ROOT):
    """Correlated readouts: not additional validation observations.
    SLO H in conditional protocols is an input (not scored).
    """
    out=[]
    experimental={float(r['temperature_C']):r for r in read_csv(root/'data/slo_temperature.csv')}
    s=defaultdict(dict)
    for r in read_csv(root/'fair_results/slo_predictions.csv'):
        s[r['protocol'],float(r['temperature_C'])][r['model']]=r
    for (prot,temp),g in sorted(s.items()):
        q,c=g['quantum_rigid'],g['classical_activated'];obs=experimental[temp]
        settings='reported KIE from the same H/D measurements, not independent'
        out.append(pair('SLO',prot,f'{temp:g} C','reported KIE','ratio',obs['KIE_reported'],'quantum rigid','classical activated',float(q['predicted_KIE']),float(c['predicted_KIE']),'activated (not gated)','derived_readout','fair_results/slo_predictions.csv; data/slo_temperature.csv',settings))
        if prot=='2014_to_2017_absolute':
            out.append(pair('SLO',prot,f'{temp:g} C','H rate','s^-1',obs['k_H_s_inv'],'shared H Arrhenius input','shared H Arrhenius input',float(q['H_rate_input_or_prediction']),float(c['H_rate_input_or_prediction']),'shared absolute H transfer (not gated)','derived_readout','fair_results/slo_predictions.csv; data/slo_temperature.csv','common baseline, not quantum-specific'))
    for t in ['GGC','CGC']:
        k=primary(rows,'DNA',condition=t,observable='D exchange rate')[0]
        p=primary(rows,'DNA',condition=t,observable='D excited-state population')[0]
        for name,fun in [('apparent forward rate',lambda k,p:k*p),('apparent reverse rate',lambda k,p:k*(1-p))]:
            out.append(pair('DNA',k['protocol'],t,name,'s^-1',fun(k['observed'],p['observed']),k['quantum_model'],k['classical_model'],fun(k['quantum_prediction'],p['quantum_prediction']),fun(k['classical_prediction'],p['classical_prediction']),'gated activated','derived_readout','gated_results/dna_gated_predictions.csv','two-state apparent rate reconstructed from same k_ex and graphical p'))
    return out

def empirical_controls(root=ROOT):
    # These observables do not have a genuine paired quantum and classical
    # model. Keep every relevant effective prediction, not a fake Q/C pair.
    p=read_csv(root/'precision_results/predictions.csv')
    return [{**r,'comparison_class':'effective transport, no explicit Q/C pair' if r['target']=='14PF MT KQ' else 'classical proton-inventory, no Q model'}
            for r in p if r['target']=='14PF MT KQ' or r['target'].startswith('inventory x=')]

def summarize(rows):
    grouped=defaultdict(list)
    for r in rows:
        if r['domain']=='SLO':
            key=(r['domain'],r['protocol'],r['observable'],r['quantum_model'],r['classical_model'],r['role'],'')
        else:
            key=(r['domain'],r['protocol'],r['observable'],r['quantum_model'],r['classical_model'],r['role'],r['condition']+' '+r['settings'])
        grouped[key].append(r)
    out=[]
    for (dom,prot,obs,q,c,role,setting),g in grouped.items():
        v=[r for r in g if r['winner']!='infeasible']; counts=Counter(r['winner'] for r in g)
        out.append(dict(domain=dom,protocol=prot,observable=obs,quantum_model=q,classical_model=c,role=role,settings=setting,
                        n=len(g),feasible=len(v),quantum_MAPE_pct=np.mean([r['quantum_APE_pct'] for r in v]) if v else None,
                        classical_MAPE_pct=np.mean([r['classical_APE_pct'] for r in v]) if v else None,
                        quantum_lower=counts['quantum'],classical_lower=counts['classical'],ties=counts['tie'],infeasible=counts['infeasible']))
    return out

def primary(rows,dom,**kw):
    return [r for r in rows if r['domain']==dom and r['role']=='primary' and all(r[k]==v for k,v in kw.items())]

def main(out,root=ROOT):
    out.mkdir(parents=True,exist_ok=True)
    rows=build_pairs(root);ctrl=empirical_controls(root);summary=summarize(rows); derived=derived_pairs(rows,root);derived_summary=summarize(derived)
    write_csv(out/'paired_target_errors.csv',rows)
    write_csv(out/'comparison_summary.csv',summary)
    write_csv(out/'derived_readout_errors.csv',derived)
    write_csv(out/'derived_readout_summary.csv',derived_summary)
    write_csv(out/'effective_controls_no_quantum_pair.csv',ctrl)
    coverage=[
      dict(observable='SLO isotope-resolved D rate',classification='Paired with activated classical model, not gated',coverage='All 18 final prediction instances plus sampled Q and empirical alternatives',source='fair_results/slo_predictions.csv'),
      dict(observable='DNA pure-D mismatch exchange rate',classification='Paired gated Q / gated activated',coverage='Two directions, two site counts, two viscosity choices, six local ratios; retain infeasible cases; previous architecture also retained',source='gated_results/dna_gated_predictions.csv'),
      dict(observable='DNA excited-state population',classification='Shared thermodynamic constraint, not a kinetic quantum advantage',coverage='Same paired gated grid',source='gated_results/dna_gated_predictions.csv'),
      dict(observable='Ribosomal D2O rate',classification='Paired exact Eckart and classical step, not gated',coverage='Two widths and two prefactor cases',source='fair_results/ribosome_equally_calibrated.csv'),
      dict(observable='MT fluorescence yield',classification='Effective radiative vs equivalent nonradiative branching, not a quantum witness',coverage='295 nm held-out target; 280 nm calibration not counted',source='data/optical.csv; precision_results/parameters.json'),
      dict(observable='MT quenching coefficient',classification='Effective transport vs free tubulin, no quantum model',coverage='One 14-PF target',source='precision_results/predictions.csv'),
      dict(observable='Ribosome proton inventory',classification='Classical kinetic inventory, no quantum model',coverage='All three interior points, all five scenarios and original/alternate source transcription MAE',source='precision_results/predictions.csv; precision_results/inventory_metrics.csv'),
      dict(observable='SLO KIE and absolute H rate; DNA apparent forward/reverse rates',classification='Correlated derived readouts / shared baseline, not additional independent targets',coverage='All SLO temperature protocols for KIE, absolute H predictions; DNA primary gated folds, forward and reverse rates',source='derived_readout_errors.csv; derived_readout_summary.csv'),
      dict(observable='Illustrative optical / DNA / ribosomal / reset models',classification='No independently measured target; no predictive accuracy',coverage='All original computed observables unchanged',source='model_results.csv'),
      dict(observable='Numerical verification and input corners',classification='Numerical checks and deterministic robustness, not additional observed targets',coverage='All original checks, corners and infeasible cases retained',source='precision_results/; fair_results/; gated_results/')]
    write_csv(out/'coverage.csv',coverage)
    sloprots=['2014_to_2017_conditional','2014_to_2017_absolute','2017_leave_one_temperature_out']
    slonames=['Cross-study\nconditional','Cross-study\nabsolute','Leave-one-\ntemperature-out']
    slo={p:primary(rows,'SLO',protocol=p) for p in sloprots}
    dna=[r for r in rows if r['domain']=='DNA' and r['comparator_type']=='gated activated' and r['observable']=='D exchange rate']
    dna_counts=dict(Counter(r['winner'] for r in dna))
    totals={'slo':{p:dict(counts=dict(Counter(r['winner'] for r in g)),Q_MAPE=np.mean([r['quantum_APE_pct'] for r in g]),C_MAPE=np.mean([r['classical_APE_pct'] for r in g])) for p,g in slo.items()},
            'DNA_gated_rate_grid':dna_counts,'DNA_gated_primary':dict(Counter(r['winner'] for r in primary(rows,'DNA',observable='D exchange rate'))),
            'ribosome_all_scenarios':dict(Counter(r['winner'] for r in rows if r['domain']=='Ribosome')),
            'notes':'Only DNA has an explicit gated classical comparator. SLO and ribosome use different specified classical references; optical and inventory are effective controls. Repeated protocols/scenarios are not independent trials. No pooled cross-domain accuracy.'}
    (out/'audit_summary.json').write_text(json.dumps(totals,indent=2))
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titlesize':11})
    # Primary cross-domain panel: same metric, separate domain axes.
    fig,axs=plt.subplots(2,2,figsize=(8.3,8.1),layout='constrained')
    def bars(ax,labels,q,c,ql='Quantum',cl='Classical',log=False):
        x=np.arange(len(labels));bq=ax.bar(x-.19,q,.36,color=QCOL,label=ql);bc=ax.bar(x+.19,c,.36,color=CCOL,label=cl)
        ax.set_xticks(x,labels,fontsize=8);ax.set_ylabel('Relative error (%)')
        if log:ax.set_yscale('log');ax.set_ylim(3,3500)
        else:ax.set_ylim(0,max(q+c)*1.25+1)
        ax.bar_label(bq,fmt='%.1f',fontsize=8,padding=2);ax.bar_label(bc,fmt='%.1f',fontsize=8,padding=2)
        ax.legend(fontsize=8,loc='upper right')
    ax=axs[0,0]
    bars(ax,slonames,[totals['slo'][p]['Q_MAPE'] for p in sloprots],[totals['slo'][p]['C_MAPE'] for p in sloprots],
         'Quantum overlap','Activated (not gated)')
    ax.set_title('(a) SLO: six-temperature MAPE');ax.set_ylim(0,54)
    ax=axs[0,1]
    d=[primary(rows,'DNA',condition=t,observable=o)[0] for o in ['D exchange rate','D excited-state population'] for t in ['GGC','CGC']]
    bars(ax,['GGC\nrate','CGC\nrate','GGC\npop.','CGC\npop.'],[r['quantum_APE_pct'] for r in d],[r['classical_APE_pct'] for r in d],
         'Gated quantum','Gated activated')
    ax.set_title('(b) DNA: matched gated models');ax.set_ylim(0,15)
    ax=axs[1,0]
    d=[r for r in rows if r['domain']=='Ribosome']
    bars(ax,['0.5 Å\nfixed pref.','0.5 Å\nmass pref.','0.8 Å\nfixed pref.','0.8 Å\nmass pref.'],[r['quantum_APE_pct'] for r in d],[r['classical_APE_pct'] for r in d],
         'Exact Eckart','Activated step',True)
    ax.set_title('(c) Ribosome: endpoint APE (log scale)')
    ax=axs[1,1]
    d=[r for r in rows if r['domain']=='Optical']; q=d[0]['quantum_APE_pct']; c=d[0]['classical_APE_pct']; base=d[1]['classical_APE_pct']
    tr={r['model']:float(r['relative_error_pct']) for r in ctrl if r['target']=='14PF MT KQ'}
    b=ax.bar(np.arange(5),[q,c,base,tr['local_transport_invariance'],tr['free_tubulin_reference']],color=[QCOL,CCOL,EFCOL,'#67929b',EFCOL])
    ax.set_xticks(np.arange(5),['Radiative\ngain','Classical\nbranching','No\nchange','Local\ntransfer','Free\ntubulin'],fontsize=7)
    ax.set_ylabel('Relative error (%)');ax.bar_label(b,fmt='%.1f',padding=2,fontsize=8);ax.set_ylim(0,80)
    ax.axvline(2.5,ls=':',color='gray');ax.text(1,75,'MT yield',ha='center',fontsize=9);ax.text(3.5,75,'Quenching',ha='center',fontsize=9)
    ax.set_title('(d) Optical: effective readouts, not Q/C tests')
    fig.savefig(out/'final_predictive_accuracy.pdf');fig.savefig(out/'final_predictive_accuracy.png',dpi=240);plt.close(fig)
    # Diagnostic comparisons: label exact differences rather than hide ties.
    fig,axs=plt.subplots(3,1,figsize=(7.7,10.1),layout='constrained',gridspec_kw={'height_ratios':[1.05,1.8,1.3]})
    ax=axs[0]
    vals=[];labs=[]
    for prot,name in zip(sloprots,['Conditional','Absolute','LOTO']):
        grp=sorted(slo[prot],key=lambda r:float(r['condition'].split()[0]))
        vals.append([r['classical_minus_quantum_pp'] if r['winner']!='tie' else 0 for r in grp]);labs.append(name)
    arr=np.asarray(vals); scale=max(abs(arr.min()),abs(arr.max()))
    im=ax.imshow(arr,cmap='RdBu',norm=TwoSlopeNorm(vmin=-scale,vcenter=0,vmax=scale),aspect='auto')
    for i,j in np.ndindex(arr.shape):ax.text(j,i,f'{arr[i,j]:+.1f}' if arr[i,j] else '0.0',ha='center',va='center',fontsize=9,color='white' if abs(arr[i,j])>.6*scale else 'black')
    ax.set_xticks(range(6),[5,10,15,20,25,30]);ax.set_yticks(range(3),labs);ax.set_xlabel('Temperature (°C)');ax.set_title('(a) SLO: classical minus quantum APE (pp)')
    fig.colorbar(im,ax=ax,fraction=.03,pad=.025)
    ax=axs[1]
    Rs=[4.,6.,8.,10.15,12.,16.]; labels=[]; mat=[]
    for t in ['GGC','CGC']:
      for n in [1,2]:
        for vis in [False,True]:
          labels.append(f'{t}, n={n}, '+('visc.' if vis else 'no visc.'))
          gr=[]
          for R in Rs:
            candidates=[r for r in dna if r['condition']==t and r['settings'].startswith(f'n={n};') and (float(r['settings'].split('; ')[1].split('=')[1])>1)==vis and float(r['settings'].split('; ')[2].split('=')[1])==R]
            assert len(candidates)==1
            r=candidates[0];gr.append(np.nan if r['winner']=='infeasible' else 0 if r['winner']=='tie' else r['classical_minus_quantum_pp'])
          mat.append(gr)
    mat=np.asarray(mat); scale=max(abs(np.nanmin(mat)),abs(np.nanmax(mat)),.001)
    cmap=plt.get_cmap('RdBu').copy();cmap.set_bad('#dedede')
    im=ax.imshow(np.ma.masked_invalid(mat),cmap=cmap,norm=TwoSlopeNorm(vmin=-scale,vcenter=0,vmax=scale),aspect='auto')
    for i,j in np.ndindex(mat.shape):
        a=mat[i,j];ax.text(j,i,'N/A' if np.isnan(a) else f'{a:+.3f}' if a else '0.000',ha='center',va='center',fontsize=8,color='white' if not np.isnan(a) and abs(a)>.65*scale else 'black')
    ax.set_yticks(range(len(labels)),labels,fontsize=8);ax.set_xticks(range(len(Rs)),[f'{r:g}' for r in Rs]);ax.set_xlabel('Intrinsic isotope-ratio scenario')
    ax.set_title('(b) DNA: gated classical minus gated quantum APE (pp)');fig.colorbar(im,ax=ax,fraction=.03,pad=.025)
    ax=axs[2];inv=read_csv(root/'precision_results/inventory_metrics.csv')
    x=np.arange(len(inv));a=[100*float(r['MAE']) for r in inv];b=[100*float(r['alternate_graph_read_MAE']) for r in inv]
    ba=ax.bar(x-.19,a,.36,color=CCOL,label='Original graphical reading');bb=ax.bar(x+.19,b,.36,color=EFCOL,label='Alternative reading')
    ax.bar_label(ba,fmt='%.2f',fontsize=8,padding=2);ax.bar_label(bb,fmt='%.2f',fontsize=8,padding=2)
    ax.set_xticks(x,['1','2','3','4','∞']);ax.set_xlabel('Equivalent proton contributions');ax.set_ylabel('MAE (fraction × 100)');ax.set_ylim(0,16)
    ax.set_title('(c) Ribosomal inventory: classical kinetic controls only');ax.legend(fontsize=8)
    fig.savefig(out/'comparison_diagnostics.pdf');fig.savefig(out/'comparison_diagnostics.png',dpi=240);plt.close(fig)
    # Derived or shared readouts, kept apart from independent target audit.
    fig,axs=plt.subplots(2,1,figsize=(7.2,6.8),layout='constrained')
    ax=axs[0]
    groups=[[r for r in derived if r['protocol']==p and r['observable']=='reported KIE'] for p in sloprots]
    groups.append([r for r in derived if r['observable']=='H rate'])
    bars(ax,['KIE\nconditional','KIE\nabsolute','KIE\nLOTO','H rate\nabsolute'],[np.mean([r['quantum_APE_pct'] for r in g]) for g in groups],[np.mean([r['classical_APE_pct'] for r in g]) for g in groups],
         'Quantum-side','Classical-side')
    ax.set_title('(a) SLO: KIE and shared absolute H-rate MAPE');ax.set_ylim(0,64)
    ax=axs[1]
    bars(ax,['GGC\nforward','GGC\nreverse','CGC\nforward','CGC\nreverse'],[r['quantum_APE_pct'] for r in derived if r['domain']=='DNA'],[r['classical_APE_pct'] for r in derived if r['domain']=='DNA'],'Gated quantum','Gated activated')
    ax.set_title('(b) DNA: apparent rates derived from exchange and population');ax.set_ylim(0,16)
    fig.savefig(out/'derived_readout_accuracy.pdf');fig.savefig(out/'derived_readout_accuracy.png',dpi=240);plt.close(fig)
    print(json.dumps(totals,indent=2))

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--output',type=Path,default=ROOT/'comparison_results');main(cli.parse_args().output)
