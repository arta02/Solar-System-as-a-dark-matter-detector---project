#!/usr/bin/env python3
"""Paired comparison of five 100 Myr flyby removal runs."""
import argparse
import csv
from itertools import zip_longest
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUNS = [
    ('Reference (30k AU)', '61887714', '1_reference', 18718, 'asterix207'),
    ('20k AU', '61887714', '2_remove20k', 7909, 'asterix248'),
    ('15k AU', '61887732', '3_remove15k', 7405, 'asterix219'),
    ('10k AU', '61887732', '4_remove10k', 7015, 'asterix219'),
    ('Adaptive', '61887790', '5_adaptive', 8400, 'asterix219'),
]
T = 'time_yr'; D = 'signed_delta_a_over_a0'; N = 'active_stars'
DT = 10.0; END = 100000000.0; EARLY = 1000000.0
CHUNK = 500000; BIN = 1000  # 10 kyr per bin; exact extrema kept
THRESHOLD = 1e-3


def extrema(t, y):
    
    n = len(y) // BIN * BIN
    ix = []
    if n:
        v = y[:n].reshape(-1, BIN)
        starts = np.arange(0, n, BIN)
        idx = np.stack((starts, starts + v.argmin(1), starts + v.argmax(1), starts + BIN - 1), axis=1)
        ix.append(np.unique(idx.ravel()))
    if n < len(y):
        a = y[n:]; ix.append(np.unique([n, n + a.argmin(), n + a.argmax(), len(y)-1]))
    i = np.concatenate(ix).astype(int)
    return t[i], y[i]


def join(parts):
    return tuple(np.concatenate(x) for x in zip(*parts))


def first(t, mask):
    i = np.flatnonzero(mask)
    return int(i[0]) if i.size else None


def stats():
    return dict(n=0, sum_active=0, max_active=0, peak=0., sq_error=0., sum_error=0., max_error=0., early_max_error=0., crossing=None, crossing_value=None, negative_a=None, first_diff_1e_3=None, last=None)


def save(fig, ax, out, name, xlabel, ylabel, title, legend=True):
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    ax.grid(True, alpha=.25)
    if legend: ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(out / (name + '.png'), dpi=180)
    fig.savefig(out / (name + '.pdf'))
    plt.close(fig)


def line_plot(series, out, name, title, ylabel, xlog=False, ylog=False, scale=1e6, xlabel='Time (Myr)', threshold=False):
    fig, ax = plt.subplots(figsize=(10, 5.5))
    for label, (t, y) in series.items():
        good = np.isfinite(y) & np.isfinite(t)
        if xlog: good &= t > 0
        if ylog: good &= y > 0
    
        yp = np.where(good, y, np.nan)
        ax.plot(t / scale, yp, label=label, lw=0.85, alpha=.9)
    if xlog: ax.set_xscale('log')
    if ylog: ax.set_yscale('log')
    if threshold: ax.axhline(THRESHOLD, color='black', ls='--', lw=1, label='Critical perturbation')
    save(fig, ax, out, name, xlabel, ylabel, title)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, default=Path('.'))
    ap.add_argument('--output', type=Path, default=Path('analysis_100Myr'))
    args = ap.parse_args(); root = args.root; out = args.output
    out.mkdir(parents=True, exist_ok=True)
    readers=[]; labels=[]
    for label, job, run, elapsed, node in RUNS:
        f = root / 'results' / job / ('run_' + run) / 'history.csv'
        if not f.is_file(): raise SystemExit(f'Missing history: {f}')
        print(f'{label}: {f}', flush=True)
        readers.append(pd.read_csv(f, usecols=[T,D,N], dtype={T:'float64',D:'float64',N:'int64'}, chunksize=CHUNK, float_precision='round_trip'))
        labels.append(label)
    s={label:stats() for label in labels}
    groups={key:{label:[] for label in labels} for key in ('signed','absolute','early','error','active')}
    seen=0
    for frames in zip_longest(*readers):
        if any(f is None for f in frames): raise ValueError('History files have different lengths')
        t=frames[0][T].to_numpy(); ref=frames[0][D].to_numpy()
        if not np.array_equal(t, DT*np.arange(seen, seen+len(t))): raise ValueError('Missing/duplicate/nonuniform reference times')
        early=t<=EARLY
        for label, frame in zip(labels,frames):
            if not np.array_equal(t,frame[T].to_numpy()): raise ValueError(f'Time grids differ: {label}')
            y=frame[D].to_numpy(); n=frame[N].to_numpy(); err=np.abs(y-ref); a=np.abs(y)
            if not np.all(np.isfinite(y)) or np.any(n<0): raise ValueError(f'Invalid data: {label}')
            q=s[label]; q['n']+=len(t); q['sum_active']+=int(n.sum()); q['max_active']=max(q['max_active'],int(n.max()))
            q['peak']=max(q['peak'],float(a.max())); q['sq_error']+=float(np.dot(err,err)); q['sum_error']+=float(err.sum()); q['max_error']=max(q['max_error'],float(err.max())); q['last']=float(y[-1]); q['final_active']=int(n[-1])
            if early.any(): q['early_max_error']=max(q['early_max_error'],float(err[early].max())); groups['early'][label].append((t[early].copy(),a[early].copy()))
            for k,mask in [('crossing',a>THRESHOLD),('negative_a',y < -1),('first_diff_1e_3',err>THRESHOLD)]:
                if q[k] is None:
                    j=first(t,mask)
                    if j is not None:
                        q[k]=float(t[j])
                        if k=='crossing': q['crossing_value']=float(y[j])
            for key, v in [('signed',y),('absolute',a),('error',err)]: groups[key][label].append(extrema(t,v))
    
            k=len(n)//BIN*BIN
            if k: groups['active'][label].append((t[:k].reshape(-1,BIN).mean(1),n[:k].reshape(-1,BIN).mean(1)))
            if k<len(n): groups['active'][label].append((np.array([t[k:].mean()]),np.array([n[k:].mean()])))
        seen+=len(t)
        print(f'Processed through {t[-1]/1e6:.3f} Myr',flush=True)
    expected=int(END/DT)+1
    if seen!=expected: raise ValueError(f'Expected {expected} samples, got {seen}')
    rows=[]
    for label,job,run,elapsed,node in RUNS:
        q=s[label]
        rows.append(dict(method=label,job_id=f'{job}_{run.split("_")[0]}',node=node,slurm_elapsed_s=elapsed,observed_speedup=RUNS[0][3]/elapsed,samples=q['n'],final_delta=q['last'],peak_abs_delta=q['peak'],first_crossing_yr=q['crossing'],delta_at_crossing=q['crossing_value'],first_negative_a_yr=q['negative_a'],mean_active_sampled=q['sum_active']/q['n'],max_active_sampled=q['max_active'],final_active=q['final_active'],mae_vs_ref=q['sum_error']/q['n'],rmse_vs_ref=np.sqrt(q['sq_error']/q['n']),max_abs_error_vs_ref=q['max_error'],max_abs_error_first_1Myr=q['early_max_error'],first_abs_difference_gt_1e_3_yr=q['first_diff_1e_3']))
    df=pd.DataFrame(rows); df.to_csv(out/'summary.csv',index=False)
    print(df.to_string(index=False),flush=True)
    curves={key:{label:join(parts) for label,parts in values.items()} for key,values in groups.items()}
    line_plot(curves['signed'],out,'01_signed_evolution','Orbital evolution over 100 Myr',r'$\Delta a/a_0$')
    line_plot(curves['absolute'],out,'02_absolute_loglog','Absolute perturbation over 100 Myr',r'$|\Delta a/a_0|$',xlog=True,ylog=True,scale=1,xlabel='Time (yr)',threshold=True)
    line_plot(curves['early'],out,'03_first_million_years','First million years',r'$|\Delta a/a_0|$',ylog=True,threshold=True)
    line_plot({k:v for k,v in curves['error'].items() if k!=labels[0]},out,'04_deviation_from_reference','Absolute trajectory difference from 30k AU reference',r'$|\delta_i-\delta_{\rm ref}|$',ylog=True,threshold=True)
    line_plot(curves['active'],out,'05_active_stars','Mean active stars per 10 kyr output bin','Active stars')
    fig,ax=plt.subplots(figsize=(9,5)); ax.bar(labels,df.slurm_elapsed_s/3600); ax.tick_params(axis='x',rotation=15)
    save(fig,ax,out,'06_runtime','Removal criterion','Elapsed wall time (hours)','Observed Slurm runtime (different nodes)',legend=False)
    # Orbital diagnostics are in .err, not history.csv; sample every 10 kyr.
    diag={k:{} for k in ['e','r_AU','specific_energy']}
    pattern=re.compile(r'^Year (\S+) \| stars added: \d+ \| active: \d+ \| a: (\S+) \| e: (\S+) \| r_AU: (\S+) \| specific_energy: (\S+)')
    for label,job,run,_,_ in RUNS:
        logfile=root/'logs'/f'{job}_{run.split("_")[0]}.err'; records=[]
        if logfile.exists():
            with logfile.open() as f:
                for line in f:
                    m=pattern.match(line)
                    if m: records.append(tuple(map(float,m.groups())))
        if not records:
            print(f'WARNING: orbital diagnostics not found for {label} ({logfile})',flush=True); continue
        arr=np.array(records); pd.DataFrame(arr,columns=[T,'a_AU','e','r_AU','specific_energy']).to_csv(out/f'diagnostics_{run}.csv',index=False)
        for col,k in enumerate(['e','r_AU','specific_energy'],start=2): diag[k][label]=(arr[:,0],arr[:,col])
    for k,name,title,ylabel in [('e','07_eccentricity','Neptune osculating eccentricity','Eccentricity'),('r_AU','08_distance','Neptune heliocentric distance','Distance (AU)'),('specific_energy','09_energy','Neptune heliocentric two-body specific orbital energy',r'Specific energy (AU$^2$/yr$^2$)')]:
        if diag[k]: line_plot(diag[k],out,name,title,ylabel)
    print(f'Finished. Results: {out.resolve()}',flush=True)

if __name__=='__main__': main()
