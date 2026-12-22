"""V2 retrospective model refinement; run with python optimize.py.
All test targets are used only by add()/plotting; models are not fitted to them.
Model development occurred after publication/inspection of the targets.
"""
import argparse, itertools, json, math, platform
from pathlib import Path
import numpy as np
import scipy
from validate import read,write_csv,add,radiative_gain,odds,inventory,fit_height,wkb_rate,fit_dna_calibration
from precise_models import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def spectral_moment(peak_nm,fwhm_cm):
    mu=1e7/peak_nm
    sigma=fwhm_cm/(2*math.sqrt(2*math.log(2)))
    return mu**3+3*mu*sigma**2

def optical_prediction(mt280,tud280,tud295,correction=1.):
    return radiative_gain(tud295,correction*odds(mt280)/odds(tud280))

def directional_ratio(h1,d1,h2,p1h,p1d,p2h):
    kf=h2*p2h*(d1*p1d)/(h1*p1h)
    kr=h2*(1-p2h)*(d1*(1-p1d))/(h1*(1-p1h))
    return kf+kr,kf/(kf+kr)

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    rows=[]; params={}; sensitivity=[]
    def sens(domain,model,case,pred,unit):
        sensitivity.append(dict(domain=domain,model=model,case=case,prediction=pred,unit=unit))
    def record(domain,target,model,obs,pred,unit,scale=None,role='retrospective_heldout'):
        add(rows,domain,target,model,obs,pred,unit,role,scale)
    op={(int(r['wavelength_nm']),r['sample']):r for r in read('optical.csv')}
    ext={(r['observable'],r['condition']):r for r in read('optical_extended.csv')}
    def val(k,s):return float(ext[k,s]['value'])
    def y(w,s):return float(op[w,s]['yield_fraction'])
    def u(w,s):return float(op[w,s]['reported_plusminus_fraction'])
    def moment(w,s):return spectral_moment(val('emission_peak',f'{w}_{s}'),val('emission_fwhm',f'{w}_{s}'))
    correction=(moment(295,'MT')/moment(295,'TuD'))/(moment(280,'MT')/moment(280,'TuD'))
    obs=y(295,'MT')
    for model,pred in [('no_change',y(295,'TuD')),('ideal_bright_gain_2',radiative_gain(y(295,'TuD'),2)),
                       ('V1_effective_gain',optical_prediction(y(280,'MT'),y(280,'TuD'),y(295,'TuD'))),
                       ('spectral_moment_gain',optical_prediction(y(280,'MT'),y(280,'TuD'),y(295,'TuD'),correction))]:
        record('proteome','295 nm MT yield',model,obs,pred,'fraction',u(295,'MT'))
    for bound in ['280_MT_uncorrected_lower','280_MT_scattering_corrected_upper']:
        v=val('yield',bound); e=float(ext['yield',bound]['reported_plusminus'])
        sens('proteome','spectral_moment_gain',bound,optical_prediction(v,y(280,'TuD'),y(295,'TuD'),correction),'fraction')
        for a,b,c in itertools.product([-1,1],repeat=3):
            sens('proteome','spectral_moment_gain',f'{bound}_{a}_{b}_{c}',optical_prediction(v+a*e,y(280,'TuD')+b*u(280,'TuD'),y(295,'TuD')+c*u(295,'TuD'),correction),'fraction')
    # Independent source, different observable. No parameters fitted to 14PF value.
    q=val('quenching_KQ','14PF_MT')
    for model,pr in [('free_tubulin_reference',val('quenching_KQ','free_tubulin')),('local_transport_invariance',val('quenching_KQ','13PF_MT'))]:
        record('proteome','14PF MT KQ',model,q,pr,'ns^-1',float(ext['quenching_KQ','14PF_MT']['reported_plusminus']))
    params['optical']={'spectral_moment_ratio':correction,'assumptions':'Gaussian wavenumber emission proxy; equal transition-dipole spectral weighting; effective nonradiative competition unchanged','source_conditions':'280 nm gain calibration; 295 nm MT test; 13PF to 14PF KQ comparison from separate study'}
    dna={(r['context'],float(r['d2o_fraction'])):r for r in read('dna.csv')}
    def k(c,x):return float(dna[c,x]['k_ex_s_inv'])
    def p(c,x):return float(dna[c,x]['p_excited_fraction'])
    T=float(dna['CGC',.1]['temperature_K']); x=.1
    h1,d1,h2=k('CGC',x),k('CGC',1),k('GGC',x)
    p1h,p1d,p2h=p('CGC',x),p('CGC',1),p('GGC',x)
    target=k('GGC',1); ptarget=p('GGC',1); scale=float(dna['GGC',1]['k_ex_reported_plusminus'])
    def dk(model,pred):record('genome','GGC D2O k_ex',model,target,pred,'s^-1',scale)
    v,w=fit_dna_calibration(h1,d1,T,x); vg=fit_height(w,T,x,h2)
    dk('V1_WKB_shared_width',wkb_rate(vg,w,MD,T))
    dk('isotope_invariant',h2)
    dk('mass_prefactor',h2*math.sqrt(MH/MD)/(1-x+x*math.sqrt(MH/MD)))
    dk('empirical_shared_ratio',h2*d1/h1)
    params['DNA']={}
    for shape,asym in [('square',False),('eckart',False),('eckart',True)]:
        a=delta_from_population(p1h,T) if asym else 0.
        b=delta_from_population(p2h,T) if asym else 0.
        V,L=fit_shared(shape,T,x,h1,d1,a)
        for curvature in ([False,True] if shape=='eckart' else [False]):
            force=eckart_k_force(V,a,L) if curvature else None
            V2,L2=fit_v(shape,L,T,x,h2,b,force=force)
            model=shape+('_asymmetric' if asym else '_symmetric')+('_shared_curvature' if curvature else '_shared_scale')
            dk(model,exchange_rate(shape,V2,L2,MD,T,b))
            params['DNA'][model]=dict(cal_height_eV=V,cal_scale_A=L,test_height_eV=V2,test_scale_A=L2,cal_delta_eV=a,test_delta_eV=b,curvature_eV_A2=force)
    for curv in [False,True]:
        name='eckart_isotope_split_'+('shared_curvature' if curv else 'shared_scale')
        pred,predp,par=isotope_split_transfer(T,x,h1,d1,h2,p1h,p1d,p2h,curv)
        dk(name,pred); params['DNA'][name]=par
        record('genome','GGC D2O p_ES',name,ptarget,predp,'fraction',role='graph_estimate_heldout')
    pr,pp=directional_ratio(h1,d1,h2,p1h,p1d,p2h)
    dk('empirical_directional_ratio',pr)
    record('genome','GGC D2O p_ES','empirical_directional_ratio',ptarget,pp,'fraction',role='graph_estimate_heldout')
    record('genome','GGC D2O p_ES','V1_invariant_splitting',ptarget,p2h,'fraction',role='graph_estimate_heldout')
    # Corner analysis: 3 rates and 3 population inputs, no use of GGC D data.
    for signs in itertools.product([-1,1],repeat=6):
        vals=[v+s*b for v,s,b in zip([h1,d1,h2,p1h,p1d,p2h],signs,[200,142,200,.0001,.0001,.0001])]
        pred,pp,_=isotope_split_transfer(T,x,*vals,True)
        sens('genome','eckart_isotope_split_shared_curvature',str(signs),pred,'s^-1')
        sens('genome','eckart_isotope_split_shared_curvature_population',str(signs),pp,'fraction')
        pred,pp=directional_ratio(*vals)
        sens('genome','empirical_directional_ratio',str(signs),pred,'s^-1')
    # Ribosomal model: both earlier widths retained; Eckart width is FWHM, not logistic scale.
    rib={float(r['d2o_fraction']):r for r in read('ribosome.csv')}
    rh=float(rib[0]['absolute_rate_s_inv']); rd=float(rib[1]['absolute_rate_s_inv']); temp=310.15
    params['ribosome']={}
    profile=[]
    for shape in ['square','eckart']:
        for width in np.linspace(.4,1.1,29):
            width=float(width); L=width if shape=='square' else width/(4*math.acosh(math.sqrt(2)))
            V,_=fit_v(shape,L,temp,0,rh)
            pred=exchange_rate(shape,V,L,MD,temp)
            profile.append(dict(model=shape,width_A=width,height_eV=V,D_rate_s_inv=pred))
            if any(abs(width-a)<1e-12 for a in [.5,.8]):
                name=f'{shape}_{width:.1f}A'
                record('ribosome','D2O rate',name,rd,pred,'s^-1')
                params['ribosome'][name]={'height_eV':V,'scale_A':L,'width_A':width}
    for width in [.5,.8]:
        v=fit_height(width,temp,0,rh)
        record('ribosome','D2O rate',f'V1_WKB_{width:.1f}A',rd,wkb_rate(v,width,MD,temp),'s^-1')
    record('ribosome','D2O rate','isotope_invariant',rd,rh,'s^-1')
    record('ribosome','D2O rate','mass_prefactor',rd,rh*math.sqrt(MH/MD),'s^-1')
    for m in [1,2,3,4,'infinity']:
        for n in [.25,.5,.75]:
            pred=inventory(n,rd/rh,m); target=float(rib[n]['normalized_rate'])
            record('ribosome',f'inventory x={n}',f'inventory_m{m}',target,pred,'fraction',.03,role='graph_estimate_heldout')
            for lo,hi in itertools.product([-.05,.05],repeat=2):
                sens('ribosome',f'inventory_m{m}',f'x={n}, H={rh+lo},D={rd+hi}',inventory(n,(rd+hi)/(rh+lo),m),'fraction')
    # Independent numerical integration cross-check and matched Q-C rate differentials.
    numerical=[]
    for mass,label in [(MH,'H'),(MD,'D')]:
        for E in [.25,.45,.65,.85]:
            analytical=eckart_probability(E,.77,.23,mass,.16)
            numeric=eckart_ode_probability(E,.77,.23,mass,.16)
            numerical.append(dict(isotope=label,energy_eV=E,analytical=analytical,numerical=numeric,relative_error=abs(numeric/analytical-1)))
    write_csv(out/'numerical_schrodinger_checks.csv',numerical)
    differentials=[]
    for name,par in params['DNA'].items():
        if 'eckart' not in name:continue
        V,L=par['test_height_eV'],par['test_scale_A']
        delta=par.get('pred_delta_D_eV',par.get('test_delta_eV',0.))
        q=exchange_rate('eckart',V,L,MD,T,delta); c=classical_rate(V,T,delta,bool(delta))
        differentials.append(dict(domain='genome',model=name,quantum_s_inv=q,classical_s_inv=c,differential_s_inv=q-c,enhancement=q/c,role='matched_same_Q_calibrated_potential_not_separate_fit'))
    for name,par in params['ribosome'].items():
        shape=name.split('_')[0]; V,L=par['height_eV'],par['scale_A']
        q=exchange_rate(shape,V,L,MD,temp); c=classical_rate(V,temp)
        differentials.append(dict(domain='ribosome',model=name,quantum_s_inv=q,classical_s_inv=c,differential_s_inv=q-c,enhancement=q/c,role='matched_same_Q_calibrated_potential_not_separate_fit'))
    write_csv(out/'matched_quantum_classical_differentials.csv',differentials)
    write_csv(out/'predictions.csv',rows);write_csv(out/'sensitivity.csv',sensitivity);write_csv(out/'ribosome_width_profile.csv',profile)
    (out/'parameters.json').write_text(json.dumps(params,indent=2))
    metrics=[]
    for m in [1,2,3,4,'infinity']:
        rr=[r for r in rows if r['model']==f'inventory_m{m}']
        metrics.append(dict(model=f'inventory_m{m}',MAE=sum(r['absolute_error'] for r in rr)/len(rr),max_abs_error=max(r['absolute_error'] for r in rr),alternate_graph_read_MAE=float(np.mean(np.abs(np.array([r['predicted'] for r in rr])-[.66,.40,.24])))))
    write_csv(out/'inventory_metrics.csv',metrics)
    (out/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),indent=2))
    def get(model,target):return next(r['predicted'] for r in rows if r['model']==model and r['target']==target)
    # Publication figure: no truncation of adverse results.
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(3,2,figsize=(8.7,10.1),layout='constrained')
    ax=axs[0,0]; labels=['No change','Ideal 2','V1 gain','Spectral gain']; models=['no_change','ideal_bright_gain_2','V1_effective_gain','spectral_moment_gain']
    ax.bar(range(4),[100*get(m,'295 nm MT yield') for m in models],color=['#9aabb5','#9aabb5','#5d879e','#216a78']);ax.axhspan(13.1,16.3,color='#e7a64c',alpha=.23);ax.axhline(14.7,color='#9b5c16',ls='--');ax.set_xticks(range(4),labels,rotation=23,ha='right');ax.set_ylabel('MT quantum yield (%)');ax.set_title('(a) 295 nm optical transfer')
    ax=axs[0,1]; ax.bar([0,1],[get(m,'14PF MT KQ') for m in ['free_tubulin_reference','local_transport_invariance']],color=['#9aabb5','#216a78']);ax.axhspan(20.69,22.49,color='#e7a64c',alpha=.23);ax.axhline(21.59,color='#9b5c16',ls='--');ax.set_xticks([0,1],['Free tubulin','13PF → 14PF']);ax.set_ylabel(r'$K_Q$ (ns$^{-1}$)');ax.set_title('(b) Independent transport study')
    ax=axs[1,0]; models=['V1_WKB_shared_width','square_symmetric_shared_scale','eckart_symmetric_shared_scale','eckart_asymmetric_shared_curvature','eckart_isotope_split_shared_curvature','empirical_directional_ratio']; labels=['WKB','Exact square','Smooth symmetric','Asym. curvature','Isotope split','Empirical direction'];ax.barh(range(len(models)),[get(m,'GGC D2O k_ex') for m in models],color=['#5d879e']+['#216a78']*4+['#9aabb5']);ax.set_yticks(range(len(labels)),labels);ax.invert_yaxis();ax.axvspan(k('GGC',1)-scale,k('GGC',1)+scale,color='#e7a64c',alpha=.23);ax.axvline(k('GGC',1),color='#9b5c16',ls='--');ax.set_xlabel(r'$k_{ex}$ (s$^{-1}$)');ax.set_title('(c) GGC isotope transfer')
    ax=axs[1,1]
    for shape,color in [('square','#5d879e'),('eckart','#216a78')]:
        rr=[r for r in profile if r['model']==shape];ax.plot([r['width_A'] for r in rr],[r['D_rate_s_inv'] for r in rr],label=shape,color=color)
    ax.axhline(rd,color='#9b5c16',ls='--',label='Rounded D rate');ax.axvline(.5,color='grey',ls=':');ax.axvline(.8,color='grey',ls=':');ax.set_yscale('log');ax.set_xlabel('Width / FWHM (Å)');ax.set_ylabel(r'$k_D$ (s$^{-1}$)');ax.set_title('(d) Ribosome width sensitivity');ax.legend(fontsize=8)
    ax=axs[2,0]; xx=np.linspace(0,1,101)
    for m,c in [(1,'#a1adb5'),(2,'#7695a5'),(3,'#216a78'),(4,'#926ca8')]:ax.plot(xx,[inventory(n,rd/rh,m) for n in xx],label=f'm={m}',color=c)
    ax.errorbar([.25,.5,.75],[float(rib[n]['normalized_rate']) for n in [.25,.5,.75]],yerr=.03,color='black',fmt='o',capsize=3,label='Graph reads');ax.scatter([0,1],[1,rd/rh],marker='s',color='black');ax.set_xlabel('D₂O mole fraction');ax.set_ylabel(r'$k(x)/k(0)$');ax.set_title('(e) Endpoint-conditioned inventory');ax.legend(fontsize=8)
    ax=axs[2,1]; vals=[r['prediction'] for r in sensitivity if r['model']=='eckart_isotope_split_shared_curvature' and r['unit']=='s^-1']; center=get('eckart_isotope_split_shared_curvature','GGC D2O k_ex');ax.scatter(vals,np.zeros(len(vals)),alpha=.35,color='#216a78',s=13,label='64 input corners');ax.scatter([center],[0],marker='D',color='#174a55',s=45,label='Central');ax.axvspan(k('GGC',1)-scale,k('GGC',1)+scale,color='#e7a64c',alpha=.23);ax.axvline(k('GGC',1),color='#9b5c16',ls='--',label='Observed');ax.set_yticks([]);ax.set_xlabel(r'$k_{ex}$ (s$^{-1}$)');ax.set_title('(f) DNA input sensitivity');ax.legend(fontsize=8,loc='upper right')
    fig.savefig(out/'precision_validation.pdf');fig.savefig(out/'precision_validation.png',dpi=220);plt.close(fig)
    print('Wrote',out,'with',len(rows),'predictions and',len(sensitivity),'sensitivity scenarios')
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--output',type=Path,default=ROOT/'precision_results');main(cli.parse_args().output)
