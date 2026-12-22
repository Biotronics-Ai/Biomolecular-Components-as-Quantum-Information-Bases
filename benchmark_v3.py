"""V3 equal-calibration comparisons; run python benchmark_v3.py.
2014 SLO calibration -> six 2017 assay targets; 2017 H rates are used only
for conditional predictions. A separate H/D transfer excludes all 2017 rates.
No data were measured by this project. All tests are retrospective.
"""
import argparse,itertools,json,math,platform
from pathlib import Path
import numpy as np
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from validate import read,write_csv
from quantum_overlap import *
from multisite import q_transfer,c_transfer
from precise_models import MH,MD,fit_v,exchange_rate
ROOT=Path(__file__).resolve().parent

def metrics(obs,pred):
    obs=np.asarray(obs);pred=np.asarray(pred)
    return dict(MAE=float(np.mean(abs(pred-obs))),RMSE=float(np.sqrt(np.mean((pred-obs)**2))),
                MAPE_pct=float(100*np.mean(abs(pred/obs-1))),log_RMSE=float(np.sqrt(np.mean(np.log(pred/obs)**2))))

def loo_predictions(T,H,D):
    """No target D in fold fit. Equal-weight log KIE objective, all five rows used."""
    T=np.asarray(T);H=np.asarray(H);D=np.asarray(D); X=1/T; Y=np.log(H/D)
    result={m:[] for m in ['quantum_rigid','classical_activated','empirical_constant_ratio','empirical_two_parameter_arrhenius']}
    for i in range(len(T)):
        train=np.arange(len(T))!=i
        const=np.exp(np.mean(Y[train]))
        barrier=np.dot(X[train],Y[train]-np.log(SQRT_MASS))/np.dot(X[train],X[train])
        poly=np.polyfit(X[train],Y[train],1)
        result['quantum_rigid'].append(H[i]/const)
        result['empirical_constant_ratio'].append(H[i]/const)
        result['classical_activated'].append(H[i]/(SQRT_MASS*np.exp(barrier*X[i])))
        result['empirical_two_parameter_arrhenius'].append(H[i]/np.exp(np.polyval(poly,X[i])))
    return {m:np.asarray(v) for m,v in result.items()}

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    tab=read('slo_temperature.csv'); cal=read('slo_calibration.csv')[0]
    a=lambda col:np.array([float(r[col]) for r in tab])
    Tc=a('temperature_C');T=Tc+273.15;H=a('k_H_s_inv');D=a('k_D_s_inv');He=a('k_H_SE_s_inv');De=a('k_D_SE_s_inv')
    T0=float(cal['temperature_C'])+273.15;K0=float(cal['KIE']);Kerr=float(cal['KIE_reported_plusminus'])
    H0=float(cal['k_H_s_inv']);H0e=float(cal['k_H_reported_plusminus']);Ea=float(cal['Ea_H_kcal_mol']);Eae=float(cal['Ea_H_reported_plusminus'])
    ratios={'quantum_rigid':quantum_kie(T,T0,K0),'classical_activated':classical_kie(T,T0,K0),
            'classical_mass_only':np.full(len(T),SQRT_MASS),'empirical_constant_ratio':np.full(len(T),K0)}
    for c0 in [.005,.02,.05]:
        for omega in [250.,500.]:
            ratios[f'quantum_sampling_c{c0}_omega{omega:g}']=quantum_kie(T,T0,K0,c0,omega)
    htransfer=arrhenius_H(T,T0,H0,Ea)
    predictions=[];metrics_rows=[]
    def store_predictions(protocol,model,pred,base):
        for i in range(len(T)):
            predictions.append(dict(protocol=protocol,model=model,temperature_C=Tc[i],observed_D_s_inv=D[i],observed_D_SE_s_inv=De[i],
                                    H_rate_input_or_prediction=base[i],predicted_D_s_inv=pred[i],predicted_KIE=base[i]/pred[i],relative_error_pct=100*abs(pred[i]/D[i]-1)))
        metrics_rows.append(dict(protocol=protocol,model=model,n=len(T),**metrics(D,pred)))
    for model,ratio in ratios.items():
        store_predictions('2014_to_2017_conditional',model,H/ratio,H)
        store_predictions('2014_to_2017_absolute',model,htransfer/ratio,htransfer)
    for model,pred in loo_predictions(T,H,D).items():store_predictions('2017_leave_one_temperature_out',model,pred,H)
    write_csv(out/'slo_predictions.csv',predictions);write_csv(out/'slo_metrics.csv',metrics_rows)
    novel=[]
    for proto in ['2014_to_2017_conditional','2014_to_2017_absolute']:
        for model in ['quantum_rigid','classical_activated']:
            pr=[r['predicted_D_s_inv'] for r in predictions if r['protocol']==proto and r['model']==model and r['temperature_C']!=30.]
            novel.append(dict(protocol=proto,model=model,n=5,**metrics(D[Tc!=30],pr)))
    write_csv(out/'slo_novel_temperature_metrics.csv',novel)
    # Deterministic all-corner paired perturbations of common inputs and targets.
    # No independence/distribution is asserted for reported standard errors.
    corners=[]
    for signs in itertools.product([-1,1],repeat=13):
        kk=K0+signs[0]*Kerr; hh=H+He*np.array(signs[1:7]); dd=D+De*np.array(signs[7:13])
        q=hh/quantum_kie(T,T0,kk);c=hh/classical_kie(T,T0,kk)
        mq=metrics(dd,q)['MAPE_pct'];mc=metrics(dd,c)['MAPE_pct']
        corners.append(dict(protocol='conditional',KIE_cal=kk,H_SE_signs=' '.join(map(str,signs[1:7])),D_SE_signs=' '.join(map(str,signs[7:13])),Q_MAPE_pct=mq,C_MAPE_pct=mc,C_minus_Q_pct_points=mc-mq))
    write_csv(out/'slo_uncertainty_corners.csv',corners)
    abs_corners=[]
    for signs in itertools.product([-1,1],repeat=9):
        kk=K0+signs[0]*Kerr;h0=H0+signs[1]*H0e;ea=Ea+signs[2]*Eae;dd=D+De*np.array(signs[3:])
        hh=arrhenius_H(T,T0,h0,ea);mq=metrics(dd,hh/quantum_kie(T,T0,kk))['MAPE_pct'];mc=metrics(dd,hh/classical_kie(T,T0,kk))['MAPE_pct']
        abs_corners.append(dict(KIE_cal=kk,H_anchor=h0,Ea_H=ea,D_SE_signs=' '.join(map(str,signs[3:])),Q_MAPE_pct=mq,C_MAPE_pct=mc,C_minus_Q_pct_points=mc-mq))
    write_csv(out/'slo_absolute_uncertainty_corners.csv',abs_corners)
    def summary(cs):
        v=np.array([r['C_minus_Q_pct_points'] for r in cs]); return dict(corners=len(v),min_C_minus_Q=float(v.min()),max_C_minus_Q=float(v.max()),Q_better_count=int((v>0).sum()))
    # DNA: matched occupancy, prefactor, and optionally pure-solvent viscosity proxy.
    dna={(r['context'],float(r['d2o_fraction'])):r for r in read('dna.csv')}
    k=lambda c,x:float(dna[c,x]['k_ex_s_inv'])
    p=lambda c,x:float(dna[c,x]['p_excited_fraction'])
    args=(298.15,.1,k('CGC',.1),k('CGC',1),k('GGC',.1),p('CGC',.1),p('CGC',1),p('GGC',.1))
    d_obs=k('GGC',1);p_obs=p('GGC',1)
    vis={r['solvent']:float(r['dynamic_viscosity_mPa_s']) for r in read('solvent_viscosity.csv')}
    vh=vis['H2O'];vd=vis['D2O'];x=.1
    dna_rows=[]
    def append_dna(model,n,exp,friction,curv,pred,predp,params):
        dna_rows.append(dict(model=model,sites=n,prefactor_exponent=exp,viscosity_proxy=friction,shared_curvature=curv,predicted_rate_s_inv=pred,observed_rate_s_inv=d_obs,
                    rate_error_pct=100*abs(pred/d_obs-1),predicted_population=predp,observed_population=p_obs,population_error_pct=100*abs(predp/p_obs-1),parameters=json.dumps(params)))
    for n,exp,friction in itertools.product([1,2],[0.,.5],[False,True]):
        gh=vh/((1-x)*vh+x*vd) if friction else 1.;gd=vh/vd if friction else 1.
        inputs=(args[0],args[1],args[2]/gh,args[3]/gd,args[4]/gh,*args[5:])
        for curv in [False,True]:
            pred,predp,par=q_transfer(*inputs,n,exp,curv)
            par.update(H_solvent_multiplier=gh,D_solvent_multiplier=gd)
            append_dna('exact_Eckart',n,exp,friction,curv,pred*gd,predp,par)
        pred,predp,par=c_transfer(*inputs,n,exp)
        par.update(H_solvent_multiplier=gh,D_solvent_multiplier=gd)
        append_dna('classical_activated',n,exp,friction,None,pred*gd,predp,par)
    write_csv(out/'dna_equally_calibrated.csv',dna_rows)
    # Joint corner sensitivity on the one-site shared-curvature, fixed harmonic
    # prefactor + pure-water viscosity-proxy model; exactly the same inputs for C.
    dna_corners=[]
    gh=vh/((1-x)*vh+x*vd);gd=vh/vd
    for signs in itertools.product([-1,1],repeat=6):
        vals=[v+s*t for v,s,t in zip(args[2:],signs,[200,142,200,.0001,.0001,.0001])]
        adjusted=(args[0],args[1],vals[0]/gh,vals[1]/gd,vals[2]/gh,*vals[3:])
        q,_,_=q_transfer(*adjusted,n=1,exponent=.5,curv=True)
        c,_,_=c_transfer(*adjusted,n=1,exponent=.5)
        q*=gd;c*=gd
        eq=100*abs(q/d_obs-1);ec=100*abs(c/d_obs-1)
        dna_corners.append(dict(signs=' '.join(map(str,signs)),Q_prediction=q,C_prediction=c,Q_abs_error_pct=eq,C_abs_error_pct=ec,C_minus_Q_pct_points=ec-eq))
    write_csv(out/'dna_paired_input_corners.csv',dna_corners)
    # Ribosome same H-only calibration. Classical and Q are fitted to the SAME H target;
    # no width chosen based on D. Use same two widths as V2 and both mass prefactors.
    rib={float(r['d2o_fraction']):r for r in read('ribosome.csv')}
    rh=float(rib[0]['absolute_rate_s_inv']);rd=float(rib[1]['absolute_rate_s_inv']);temp=310.15
    ribrows=[]
    for width,exp in itertools.product([.5,.8],[0.,.5]):
        L=width/(4*math.acosh(math.sqrt(2)))
        V,_=fit_v('eckart',L,temp,0,rh)
        Q=exchange_rate('eckart',V,L,MD,temp)*(MH/MD)**exp
        C=rh*(MH/MD)**exp
        for model,v in [('exact_Eckart',Q),('classical_activated',C)]:
            ribrows.append(dict(model=model,width_A=width,H_rate_s_inv=rh,observed_D_s_inv=rd,prefactor_exponent=exp,predicted_D_s_inv=v,error_pct=100*abs(v/rd-1)))
    write_csv(out/'ribosome_equally_calibrated.csv',ribrows)
    rib_corners=[]
    for width,dh,dd in itertools.product([.5,.8],[-.05,.05],[-.05,.05]):
        Hround=rh+dh;Dround=rd+dd
        L=width/(4*math.acosh(math.sqrt(2))); V,_=fit_v('eckart',L,temp,0,Hround)
        Q=exchange_rate('eckart',V,L,MD,temp)*(MH/MD)**.5;C=Hround*(MH/MD)**.5
        eq=100*abs(Q/Dround-1);ec=100*abs(C/Dround-1)
        rib_corners.append(dict(width_A=width,H_rounding_corner=Hround,D_rounding_corner=Dround,Q_prediction=Q,C_prediction=C,Q_error_pct=eq,C_error_pct=ec,C_minus_Q_pct_points=ec-eq))
    write_csv(out/'ribosome_rounding_sensitivity.csv',rib_corners)
    checks=[]
    for c0 in [0.,.005,.02,.05]:
        g=fit_action(K0,c0)
        for q in [1.,SQRT_MASS]:
            analytical=np.exp(log_overlap(q,g,c0));numerical=overlap_quadrature(q,g,c0)
            checks.append(dict(c0=c0,mass_scale=q,analytical=analytical,numerical=numerical,relative_error=abs(numerical/analytical-1)))
    write_csv(out/'overlap_quadrature_checks.csv',checks)
    summary_data=dict(conditional_corners=summary(corners),absolute_corners=summary(abs_corners),DNA_paired_corners=summary(dna_corners),ribosome_rounding_corners=summary(rib_corners),calibration_action=fit_action(K0),classical_barrier_shift_kcal_mol=classical_activation_shift(T0,K0),
                      assumptions='Rigid overlap is a reduced PCET limit; same calibration KIE for both, empirical constant ratio identical. Flexible Arrhenius control uses two isotope parameters.',
                      environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    (out/'summary.json').write_text(json.dumps(summary_data,indent=2))
    # Publication-ready figure (physical reference colored consistently).
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(2,2,figsize=(9,7.2),layout='constrained')
    colors={'quantum_rigid':'#216a78','classical_activated':'#b27845','empirical_two_parameter_arrhenius':'#7c8193'}
    ax=axs[0,0]
    ax.errorbar(Tc,H/D,yerr=a('KIE_SE'),fmt='o',color='black',capsize=3,label='2017 measured')
    ax.errorbar([30],[K0],yerr=[Kerr],fmt='s',mfc='white',color='black',capsize=3,label='2014 calibration')
    for m in ['quantum_rigid','classical_activated']:ax.plot(Tc,ratios[m],color=colors[m],label=m.replace('_',' '))
    ax.set(xlabel='Temperature (°C)',ylabel='Kinetic isotope effect H/D',title='(a) Cross-publication isotope transfer');ax.legend(fontsize=8)
    ax=axs[0,1];ax.errorbar(Tc,D*1e5,yerr=De*1e5,fmt='o',color='black',capsize=3,label='2017 measured D')
    for m in ['quantum_rigid','classical_activated']:
        ax.plot(Tc,H/ratios[m]*1e5,color=colors[m],label=m.replace('_',' '))
        ax.plot(Tc,htransfer/ratios[m]*1e5,color=colors[m],ls='--')
    ax.set(xlabel='Temperature (°C)',ylabel=r'$k_D$ ($10^{-5}$ s$^{-1}$)',title='(b) D rate: conditional / absolute (--)' );ax.legend(fontsize=8)
    ax=axs[1,0];protocols=['2014_to_2017_conditional','2014_to_2017_absolute','2017_leave_one_temperature_out'];names=['Cross-study\nconditional','Cross-study\nabsolute','2017\nLOTO']
    for i,m in enumerate(['quantum_rigid','classical_activated','empirical_two_parameter_arrhenius']):
        for j,protocol in enumerate(protocols):
            z=next((r['MAPE_pct'] for r in metrics_rows if r['protocol']==protocol and r['model']==m),None)
            if z is not None:ax.bar(j+(i-1)*.22,z,.21,color=colors[m],label=m.replace('_',' ') if (j==0 or (i==2 and j==2)) else None)
    ax.set_xticks(range(3),names);ax.set_ylabel('MAPE of D rate (%)');ax.set_ylim(0,56);ax.set_title('(c) Matched calibration accuracy');ax.legend(fontsize=8)
    ax=axs[1,1]
    diff=np.array([r['C_minus_Q_pct_points'] for r in corners])
    ax.hist(diff,bins=30,color='#216a78',alpha=.8);ax.axvline(0,color='black',ls='--')
    ax.set(xlabel='Classical minus quantum MAPE (pp)',ylabel='Corner count',title='(d) Paired input sensitivity (8,192 corners)')
    fig.savefig(out/'fair_quantum_classical.pdf');fig.savefig(out/'fair_quantum_classical.png',dpi=220);plt.close(fig)
    print('Wrote V3:',out)
    for m in metrics_rows:
        if m['model'] in ['quantum_rigid','classical_activated','empirical_two_parameter_arrhenius']:print(m)
    print(json.dumps(summary_data,indent=2))
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--output',type=Path,default=ROOT/'fair_results');main(cli.parse_args().output)
