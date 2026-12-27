"""Test the achromatic-offset model against published GJ 1214 b fit summaries."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from scipy.optimize import brentq
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "miri_phasecurve_spectral_results.txt"
OUT = ROOT / "research" / "phase-offset"
EXPECTED_HASH = "ae1a9e4e72f91929b4ec907fd0dda3a526d0ff2c95fc9e6ea32d4e6c86fa09b3"
RHOS = (-.25, 0., .35, .7)


def load_table():
    raw = DATA.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_HASH:
        raise ValueError("Unexpected source digest")
    lo, hi, angle, lower, upper = np.loadtxt(
        DATA, usecols=(0, 1, 5, 6, 7), ndmin=2
    ).T
    if len(lo) != 14 or not np.isfinite([lo, hi, angle, lower, upper]).all():
        raise ValueError("Expected 14 finite published wavelength bins")
    if np.any(hi <= lo) or np.any(lo[1:] < hi[:-1]) or np.any(lower <= 0) or np.any(upper <= 0):
        raise ValueError("Invalid bin edges or uncertainties")
    if np.ptp(angle) >= 180 or np.min(angle - lower) <= -180 or np.max(angle + upper) >= 180:
        raise ValueError("All phases must occupy one unwrapped branch")
    return lo, hi, angle, lower, upper


def covariance(sigma, rho, floor):
    lag = np.abs(np.arange(len(sigma))[:,None]-np.arange(len(sigma))[None,:])
    return sigma[:,None]*sigma[None,:]*rho**lag + np.eye(len(sigma))*floor**2


def fit(phase, design, cov):
    chol = np.linalg.cholesky(cov)
    x = np.linalg.solve(chol, design)
    y = np.linalg.solve(chol, phase)
    q, r = np.linalg.qr(x, mode="reduced")
    coefficient = np.linalg.solve(r, q.T@y)
    inv = np.linalg.solve(r, np.eye(r.shape[0]))
    ss = float(np.sum((y-x@coefficient)**2))
    return coefficient, np.sqrt(np.diag(inv@inv.T)), ss


def p_value(phase, cov):
    return float(chi2.sf(fit(phase, np.ones((len(phase),1)), cov)[2], len(phase)-1))


def compare_pairs(phase, sigmas, wavelength):
    i, j = np.triu_indices(len(phase), k=1)
    delta = phase[i]-phase[j]
    se = np.hypot(sigmas[i],sigmas[j])
    statistic = np.abs(delta / se)
    rng = np.random.default_rng(20261227)
    maxima = []
    for _ in range(10):
        sample = rng.standard_normal((5000,len(phase))) * sigmas
        maxima.append(np.max(np.abs((sample[:,i]-sample[:,j])/se),axis=1))
    sample_max = np.concatenate(maxima)
    critical = float(np.quantile(sample_max, .95))
    return [{
        "lambda_1_um": float(wavelength[a]), "lambda_2_um": float(wavelength[b]),
        "phase_1_minus_2_deg": float(d), "conditional_se_deg": float(e),
        "max_t_adjusted_p_mc": float((1+np.count_nonzero(sample_max>=s))/(1+len(sample_max))),
        "simultaneous_95_low_deg": float(d-critical*e),
        "simultaneous_95_high_deg": float(d+critical*e),
        "abs_standardised_contrast": float(s),
    } for a,b,d,e,s in zip(i,j,delta,se,statistic,strict=True)], critical, len(sample_max)


def calculate():
    lo,hi,phase,lower,upper=load_table()
    wavelength=(lo+hi)/2
    sigmas=(lower+upper)/2
    rows=[]
    ones=np.ones((len(phase),1))
    lin=np.column_stack([ones,wavelength-8])
    for rho in RHOS:
        def p_at_floor(floor, phase=phase, sigmas=sigmas, rho=rho):
            return p_value(phase,covariance(sigmas,rho,floor))
        if p_at_floor(0)>=.05:
            crossing=0.
        else:
            crossing=brentq(lambda value:p_at_floor(value)-.05,0.,100.)
        for floor in range(0,31):
            cov=covariance(sigmas,rho,floor)
            mean,mean_se,ss=fit(phase,ones,cov)
            beta,err,slope_ss=fit(phase,lin,cov)
            rows.append({
                "rho_adjacent":rho, "floor_deg":floor, "constant_offset_deg":float(mean[0]),
                "constant_conditional_se_deg":float(mean_se[0]),"constant_chi2":ss,
                "constant_p":float(chi2.sf(ss,13)), "slope_deg_per_um":float(beta[1]),
                "slope_conditional_se_deg_per_um":float(err[1]), "linear_chi2":slope_ss,
                "linear_p":float(chi2.sf(slope_ss,12)),
                "constant_p05_crossing_deg":crossing,
            })
    primary=next(row for row in rows if row["rho_adjacent"]==row["floor_deg"]==0)
    diagonal=np.diag(sigmas**2)
    loo=[]
    for k in range(len(phase)):
        keep=np.arange(len(phase))!=k
        sub=diagonal[np.ix_(keep,keep)]
        _,_,ss=fit(phase[keep],ones[keep],sub)
        _,_,slope_ss=fit(phase[keep],lin[keep],sub)
        loo.append({"omitted_center_um":float(wavelength[k]),
                    "constant_p":float(chi2.sf(ss,12)), "linear_p":float(chi2.sf(slope_ss,11))})
    pairs,critical,trials=compare_pairs(phase,sigmas,wavelength)
    payload={
        "data_doi":"10.5281/zenodo.7703086", "input_sha256":EXPECTED_HASH,
        "n_bins":len(phase), "source_observation":"JWST MIRI/LRS, GO 1803",
        "primary":primary,
        "maximum_leave_one_out_constant_p":max(row["constant_p"] for row in loo),
        "max_t_trials":trials,"max_t_seed":20261227,"max_t_critical_95":critical,
        "strongest_standardised_pair":max(pairs,key=lambda row:row["abs_standardised_contrast"]),
        "pair_intervals_excluding_zero":sum(row["simultaneous_95_low_deg"]>0 or
                                           row["simultaneous_95_high_deg"]<0 for row in pairs),
        "p05_floor_by_rho":[{"rho_adjacent":rho,"floor_deg":next(
            r["constant_p05_crossing_deg"] for r in rows if r["rho_adjacent"]==rho
        )} for rho in RHOS],
    }
    return payload, rows, loo, pairs, (lo, hi, phase, lower, upper)


def plot(payload, rows, measurement):
    plt.switch_backend("Agg")
    plt.rcParams.update({"svg.hashsalt":"gj1214b-chromatic-phase","pdf.fonttype":42,
                         "svg.fonttype":"none"})
    lo,hi,phase,lower,upper=measurement
    w=(lo+hi)/2
    p=payload["primary"]
    fig,(a,b)=plt.subplots(2,1,figsize=(7.8,6.2),layout="constrained")
    a.axhline(0,color=".6",lw=.8)
    a.axhline(p["constant_offset_deg"],color="#D55E00",lw=1.2,ls="--",
              label="Constant fit, diagonal errors")
    a.errorbar(w,phase,xerr=(hi-lo)/2,yerr=[lower,upper],fmt="o",ms=4,lw=.9,
               capsize=2,color="#0072B2",label="Published phase offsets")
    a.set(xlabel="Wavelength (µm)",ylabel="Peak offset (degrees)",
          title="(a) GJ 1214 b MIRI/LRS phase offsets")
    a.legend(loc="upper left",frameon=False)
    for rho,color in zip(RHOS,["#7B3294","#0072B2","#009E73","#D55E00"],strict=True):
        cut=[r for r in rows if r["rho_adjacent"]==rho]
        b.plot([r["floor_deg"] for r in cut],[r["constant_p"] for r in cut],
               color=color,label=f"ρ = {rho:g}",lw=1.4)
    b.axhline(.05,color=".4",ls="--",lw=.8)
    b.set(yscale="log",xlabel="Additional independent phase error (degrees)",
          ylabel="Constant-model p-value",title="(b) Sensitivity to assumed error model")
    b.set_ylim(top=1.0)
    b.set_yticks([1e-28, 1e-21, 1e-14, 1e-7, .05, 1.0],
                 ["10⁻²⁸", "10⁻²¹", "10⁻¹⁴", "10⁻⁷", "0.05", "1"])
    b.legend(frameon=False,ncol=2,loc="lower right",fontsize=8)
    fig.savefig(OUT/"phase_offset.svg", metadata={"Date":None,"Title":"GJ 1214 b phase offsets"})
    fig.savefig(OUT/"phase_offset.pdf", metadata={"CreationDate":None,"Title":"GJ 1214 b phase offsets"})
    fig.savefig(OUT/"phase_offset.png", dpi=300)
    plt.close(fig)


def main():
    payload, rows, loo, pairs, measurement=calculate()
    OUT.mkdir(parents=True,exist_ok=True)
    for name,records in (("covariance_sensitivity",rows),("leave_one_bin_out",loo),("pair_contrasts",pairs)):
        with (OUT/f"{name}.csv").open("w",encoding="utf-8",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    (OUT/"summary.json").write_text(json.dumps(payload,indent=2)+"\n",encoding="utf-8")
    plot(payload,rows,measurement)
    print(json.dumps(payload,indent=2))


if __name__=="__main__":
    main()
