"""Retrospective external-data benchmarks; no measured data generated.
Run: python validate.py [--output PATH]. All fits use designated inputs only.
"""
from pathlib import Path
import argparse
import csv
import itertools
import json
import math
import platform
import numpy as np
import scipy
from scipy.constants import elementary_charge as EC, Boltzmann as KB, h, hbar, proton_mass, physical_constants
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
M_H = proton_mass
M_D = physical_constants["deuteron mass"][0]

def read(name):
    with (ROOT / "data" / name).open(newline="") as f:
        return list(csv.DictReader(f))

def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def radiative_gain(y, gain):
    """One effective decay channel with fixed competing nonradiative rate."""
    if not 0 < y < 1 or gain <= 0:
        raise ValueError("Require 0<yield<1 and gain>0.")
    return gain*y/(1-y+gain*y)

def odds(y):
    return y/(1-y)

def transmission(v_ev, w_ang, mass, temp):
    """Boltzmann-averaged rectangular WKB, same convention as manuscript.
    Dimensionless energy integral. Above-barrier transmission is set to 1.
    Stable small-probability quadrature also used at low measured rates.
    """
    if min(v_ev,w_ang,mass,temp) <= 0:
        raise ValueError("Positive parameters required")
    beta = EC/(KB*temp)
    xmax = beta*v_ev
    def f(x):
        return math.exp(-x-2*w_ang*1e-10*math.sqrt(2*mass*EC*max(v_ev-x/beta,0))/hbar)
    q, error = quad(f,0,xmax,epsabs=1e-25,epsrel=1e-10,limit=300)
    c = math.exp(-xmax)
    assert 0 < c <= c+q <= 1.00000000001
    assert error <= max(1e-23,1e-7*(q+c))
    return c, c+q

def wkb_rate(v,w,m,T):
    return KB*T/h * transmission(v,w,m,T)[1]

def mixture_rate(v,w,T,x):
    return (1-x)*wkb_rate(v,w,M_H,T)+x*wkb_rate(v,w,M_D,T)

def fit_height(w,T,x,k):
    # Effective Eyring prefactor fixed by temperature; bracket independent of test data.
    return brentq(lambda v: mixture_rate(v,w,T,x)-k, .001,8,xtol=1e-12)

def fit_dna_calibration(k_rich,k_d,T,x):
    def resid(w):
        return wkb_rate(fit_height(w,T,x,k_rich),w,M_D,T)-k_d
    w = brentq(resid,.4,1.5,xtol=1e-11)
    v = fit_height(w,T,x,k_rich)
    assert abs(mixture_rate(v,w,T,x)-k_rich) < 1e-4
    assert abs(wkb_rate(v,w,M_D,T)-k_d) < 1e-4
    return v,w

def isotope_mass_baseline(k_rich,x):
    ratio=math.sqrt(M_H/M_D)
    return k_rich*ratio/((1-x)+x*ratio)

def inventory(n,end_ratio,m):
    """Factorized equal-contribution Gross–Butler-like inventory.
    Not a tunneling diagnostic; an endpoint-calibrated effective model.
    """
    if m == "infinity":
        return end_ratio**n
    return (1-n+n*end_ratio**(1/m))**m

def add(rows,domain,target,model,observed,prediction,unit,role,reported_scale=None):
    err=prediction-observed
    rows.append(dict(domain=domain,target=target,model=model,role=role,observed=observed,
        predicted=prediction,unit=unit,signed_error=err,absolute_error=abs(err),
        relative_error_pct=100*abs(err)/abs(observed) if observed else "",
        reported_plusminus=reported_scale if reported_scale is not None else ""))

def run(output):
    output.mkdir(parents=True,exist_ok=True)
    rows=[]; params={}; sens=[]; model_diagnostics=[]
    optical=read("optical.csv")
    lookup={(int(r['wavelength_nm']),r['sample']):r for r in optical}
    def y(w,s):return float(lookup[w,s]["yield_fraction"])
    def u(w,s):return float(lookup[w,s]["reported_plusminus_fraction"])
    # Fixed Dicke-like bright factor is from the original idealized two-site model.
    # Transfer uses 280 MT target only; 295 MT is never used in gain fit.
    gain=odds(y(280,"MT"))/odds(y(280,"TuD"))
    params["optical"]={"calibration_wavelength_nm":280,"effective_gain":gain,
        "fixed_ideal_bright_gain":2,"assumption":"unchanged nonradiative rate; effective scalar gain"}
    for wav in [280,295]:
        for model,g in [("no_change",1),("ideal_bright_gain_2",2),("calibrated_gain",gain)]:
            role="calibration_reconstruction" if wav==280 and model=="calibrated_gain" else ("fixed_gain_check" if wav==280 else "heldout_condition")
            add(rows,"proteome",str(wav)+" nm MT yield",model,y(wav,"MT"),radiative_gain(y(wav,"TuD"),g),"fraction",role,u(wav,"MT"))
    # Range over stated +/- inputs, not a statistical CI (shared errors unknown).
    for a,b,c in itertools.product([-1,0,1],repeat=3):
        gc=odds(y(280,"MT")+a*u(280,"MT"))/odds(y(280,"TuD")+b*u(280,"TuD"))
        sens.append(dict(domain="proteome",case=f"bounds_{a}_{b}_{c}",predicted=radiative_gain(y(295,"TuD")+c*u(295,"TuD"),gc),unit="fraction"))
    # DNA: directly test k_ex, not an erroneously identified elementary forward rate.
    dna=read("dna.csv")
    d={(r["context"],float(r["d2o_fraction"])):r for r in dna}
    def dk(ctx,x):return float(d[ctx,x]["k_ex_s_inv"])
    def dp(ctx,x):return float(d[ctx,x]["p_excited_fraction"])
    T=float(d["CGC",.1]["temperature_K"]); x=.1
    v,w=fit_dna_calibration(dk("CGC",x),dk("CGC",1),T,x)
    v2=fit_height(w,T,x,dk("GGC",x))
    params["dna"]={"temperature_K":T,"calibration_context":"CGC","shared_width_angstrom":w,
        "CGC_effective_barrier_eV":v,"GGC_effective_barrier_eV":v2,"prefactor_s_inv":KB*T/h,
        "fit_to":"CGC H-rich and D rates; GGC H-rich rate only",
        "caveat":"k_ex effective barrier, not microscopic transition-state geometry"}
    for ctx,vc in [("CGC",v),("GGC",v2)]:
        observed=dk(ctx,1); inp=dk(ctx,x); role="calibration_reconstruction" if ctx=="CGC" else "heldout_condition"
        for model,p in [("WKB_shared_width",wkb_rate(vc,w,M_D,T)),("isotope_invariant",inp),
                         ("classical_mass_prefactor",isotope_mass_baseline(inp,x)),
                         ("empirical_shared_isotope_ratio",inp*dk("CGC",1)/dk("CGC",x))]:
            add(rows,"genome",ctx+" D2O k_ex",model,observed,p,"s^-1",role,float(d[ctx,1]["k_ex_reported_plusminus"]))
        # Population test at unchanged splitting; no fit to D-rich population.
        add(rows,"genome",ctx+" D2O p_ES","matched_free_energy",dp(ctx,1),dp(ctx,x),"fraction","heldout_population_graph_approx")
        kh=inp; kd=wkb_rate(vc,w,M_D,T)
        for label,kex,p in [("H_rich_input",kh,dp(ctx,x)),("D2O_prediction",kd,dp(ctx,x))]:
            kf=p*kex; kr=(1-p)*kex
            model_diagnostics.append(dict(context=ctx,condition=label,k_ex_s_inv=kex,p_equilibrium=p,k_forward_s_inv=kf,k_reverse_s_inv=kr,
                lifetime_s=1/kr,free_energy_eV=(KB*T/EC)*math.log((1-p)/p),p_after_100ps=p*(-math.expm1(-kex*1e-10))))
    for a,b,c in itertools.product([-1,0,1],repeat=3):
        kv=dk("CGC",x)+a*float(d["CGC",x]["k_ex_plot_read_tolerance"])
        kd=dk("CGC",1)+b*float(d["CGC",1]["k_ex_reported_plusminus"])
        kg=dk("GGC",x)+c*float(d["GGC",x]["k_ex_plot_read_tolerance"])
        _,ww=fit_dna_calibration(kv,kd,T,x)
        vv=fit_height(ww,T,x,kg)
        sens.append(dict(domain="genome",case=f"bounds_{a}_{b}_{c}",predicted=wkb_rate(vv,ww,M_D,T),unit="s^-1"))
    # Ribosome: condition D2O is held out for WKB; use the two original widths,
    # calibrating each height ONLY to the H2O rate. Do not select the better width.
    rib=read("ribosome.csv"); rr={float(r["d2o_fraction"]):r for r in rib}
    kH=float(rr[0.]["absolute_rate_s_inv"]); kD=float(rr[1.]["absolute_rate_s_inv"]); Tr=310.15
    end=kD/kH
    params["ribosome"]={"temperature_K":Tr,"H_rate_rounded":kH,
        "WKB_widths_A":[.5,.8],"inventory_endpoint_ratio":end,"WKB_height_eV":{}}
    for width in [.5,.8]:
        vr=fit_height(width,Tr,0,kH); pred=wkb_rate(vr,width,M_D,Tr)
        params["ribosome"]["WKB_height_eV"][str(width)]=vr
        add(rows,"ribosome","pure D2O rate",f"WKB_width_{width}",kD,pred,"s^-1","heldout_condition")
    add(rows,"ribosome","pure D2O rate","isotope_invariant",kD,kH,"s^-1","heldout_condition")
    add(rows,"ribosome","pure D2O rate","classical_mass_prefactor",kD,kH*math.sqrt(M_H/M_D),"s^-1","heldout_condition")
    # Independent exercise: fit only rounded endpoints, compare interior graphical points.
    for n in [.25,.5,.75]:
        obs=float(rr[n]["normalized_rate"])
        for m in [1,2,3,4,"infinity"]:
            add(rows,"ribosome_inventory",f"n={n}",f"inventory_m={m}",obs,inventory(n,end,m),"fraction","heldout_graph_approx")
        for a,b in itertools.product([-.05,0,.05],[-.02,0,.02]):
            # Explicit endpoint rounding sensitivity (not experimental +/-).
            sens.append(dict(domain="ribosome_inventory",case=f"n={n};H_delta={a};D_delta={b}",
                             predicted=inventory(n,(kD+b)/(kH+a),3),unit="fraction"))
    write_csv(output/"predictions.csv",rows); write_csv(output/"sensitivity.csv",sens)
    write_csv(output/"dna_kinetic_readouts.csv",model_diagnostics)
    summary=[]
    for domain,model in sorted({(r["domain"],r["model"]) for r in rows}):
        test=[r for r in rows if r["domain"]==domain and r["model"]==model and r["role"].startswith("heldout")]
        if not test:continue
        err=np.array([r["signed_error"] for r in test])
        summary.append(dict(domain=domain,model=model,n_targets=len(err),unit=test[0]["unit"],MAE=float(np.abs(err).mean()),RMSE=float(np.sqrt((err**2).mean())),mean_relative_error_pct=float(np.mean([r["relative_error_pct"] for r in test]))))
    write_csv(output/"metrics.csv",summary)
    (output/"parameters.json").write_text(json.dumps(params,indent=2)+"\n")
    (output/"environment.json").write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),indent=2)+"\n")
    plot(output,rows,lookup,rr,kH,kD)
    for row in summary:
        print(f"{row['domain']:20s} {row['model']:29s} n={row['n_targets']} MAE={row['MAE']:.5g} {row['unit']}  MRE={row['mean_relative_error_pct']:.2f}%")
    return rows,params

def plot(out,rows,opt,rr,kH,kD):
    plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(2,2,figsize=(10.2,7.4),layout="constrained")
    colors={"no_change":"#777777","ideal_bright_gain_2":"#287794","calibrated_gain":"#b05b36"}
    names={"no_change":"No change","ideal_bright_gain_2":"Ideal gain 2","calibrated_gain":"280 nm calibration"}
    a=ax[0,0]
    for j,model in enumerate(colors):
        r=[x for x in rows if x["domain"]=="proteome" and x["model"]==model]
        a.scatter(np.array([280,295])+[-.6+j*.6]*2,[x["predicted"]*100 for x in r],marker=["s","^","D"][j],color=colors[model],label=names[model],s=50)
    a.errorbar([280,295],[float(opt[i,"MT"]["yield_fraction"])*100 for i in [280,295]],yerr=[float(opt[i,"MT"]["reported_plusminus_fraction"])*100 for i in [280,295]],fmt="ko",capsize=3,label="Reported MT")
    a.set(xticks=[280,295],xlabel="Excitation (nm)",ylabel="Fluorescence quantum yield (%)",title="(a) Proteome: 295 nm held out"); a.legend(fontsize=8)
    a=ax[0,1]; r=[x for x in rows if x["domain"]=="genome" and x["target"]=="GGC D2O k_ex"]
    labels=["WKB\nshared width","No isotope\neffect","Mass\nprefactor","Shared\nisotope ratio"]
    a.bar(np.arange(4),[x["predicted"] for x in r],color=["#287794","#888888","#aaaaaa","#b05b36"])
    a.axhspan(r[0]["observed"]-r[0]["reported_plusminus"],r[0]["observed"]+r[0]["reported_plusminus"],color="#333333",alpha=.12,label="Reported ±")
    a.axhline(r[0]["observed"],color="black",label="Reported GGC")
    a.set(xticks=np.arange(4),xticklabels=labels,ylabel="Exchange rate (s$^{-1}$)",title="(b) Genome: GGC D$_2$O held out"); a.legend(fontsize=8)
    a=ax[1,0]; r=[x for x in rows if x["domain"]=="ribosome"]
    a.bar(range(4),[x["predicted"] for x in r],color=["#287794","#287794","#888888","#aaaaaa"])
    a.axhline(kD,color="black",label="Reported D$_2$O (rounded)")
    a.set(yscale="log",xticks=range(4),xticklabels=["WKB\n0.5 Å","WKB\n0.8 Å","No isotope\neffect","Mass\nprefactor"],ylabel="Rate (s$^{-1}$)",title="(c) Ribosome: pure D$_2$O held out"); a.legend(fontsize=8)
    a=ax[1,1]; ns=np.linspace(0,1,101); end=kD/kH
    for m,style in [(1,":"),(2,"--"),(3,"-"),(4,"-."),("infinity",":")]:
        a.plot(ns,[inventory(n,end,m) for n in ns],style,label=f"m={m}",lw=2 if m==3 else 1)
    xx=[.25,.5,.75]
    a.errorbar(xx,[float(rr[n]["normalized_rate"]) for n in xx],yerr=[float(rr[n]["plot_read_tolerance"]) for n in xx],fmt="ko",capsize=2,label="Graph read ± tolerance")
    a.scatter([0,1],[1,end],facecolors="none",edgecolors="k",label="Rounded endpoint inputs")
    a.set(xlabel="D$_2$O mole fraction",ylabel="Normalized rate",title="(d) Ribosome: mixed-solvent targets"); a.legend(fontsize=7,ncol=2)
    for a in ax.flat:a.grid(axis="y",alpha=.18)
    fig.savefig(out/"empirical_validation.pdf",bbox_inches="tight");fig.savefig(out/"empirical_validation.png",dpi=180,bbox_inches="tight");plt.close(fig)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"results")
    args=parser.parse_args();run(args.output)
