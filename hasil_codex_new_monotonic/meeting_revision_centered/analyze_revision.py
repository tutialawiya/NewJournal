"""Meeting follow-up: centered means, temperature spaghetti, pilot arccot fits,
parameter-by-parameter comparisons, and a full-month case-4 grouping audit.
No annual catalog or original detector is modified.
"""
from pathlib import Path
import sys, json, hashlib
import numpy as np
import pandas as pd
import netCDF4
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FuncFormatter

OUT=Path(__file__).resolve().parent
P=OUT.parent; ROOT=P.parent
sys.path.insert(0,str(P));sys.path.insert(0,str(P/'eight_unmatched_events'))
import coldpool_flexible as detector
from build_comparison import diagnostics

(OUT/'plots').mkdir(exist_ok=True)
CACHE={}

def temperature(station,month,resolution):
    key=(station,month,resolution)
    if key not in CACHE:
        path=ROOT/station/f'{station.lower()}_AWS_Level2monthly_{month}.nc'
        with netCDF4.Dataset(path) as ds:
            CACHE[key]=pd.Series(np.ma.filled(ds[f'air_temperature_{resolution}min'][:].astype(float),np.nan),
                index=pd.to_datetime(detector.read_time(ds[f'time_{resolution}min']),unit='s'))
    return CACHE[key]

def trace(station,anchor,resolution,minutes):
    grid=anchor+pd.to_timedelta(minutes,unit='min')
    pieces=[]
    for month in sorted(set(grid.strftime('%Y%m'))):
        path=ROOT/station/f'{station.lower()}_AWS_Level2monthly_{month}.nc'
        if path.exists():pieces.append(temperature(station,month,resolution))
    s=pd.concat(pieces) if pieces else pd.Series(dtype=float)
    return s.reindex(grid).to_numpy()

def traces(station,t,minutes=np.arange(-120,121)):
    raw=trace(station,t,1,minutes)
    support=trace(station,t,1,np.arange(int(min(minutes))-2,int(max(minutes))+3))
    mean=pd.Series(support).rolling(5,center=True,min_periods=5).mean().to_numpy()[2:-2]
    m5=np.arange(int(min(minutes)),int(max(minutes))+1,5)
    return raw,mean,m5,trace(station,t,5,m5)

def focus_ticks(ax):
    ax.xaxis.set_major_locator(MultipleLocator(5));ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{int(v)}' if int(round(v))%15==0 else ''))
    ax.tick_params(axis='x',which='major',length=5,labelsize=7)
    ax.tick_params(axis='x',which='minor',length=2)

def save(fig,name):
    fig.savefig(OUT/'plots'/name,dpi=175);plt.close(fig)

def arccot_model(t,A,B,tc,s):
    """A = lower asymptote; B = total drop; tc = midpoint; s > 0 in minutes."""
    return A+B*(.5-np.arctan((np.asarray(t)-tc)/s)/np.pi)

def fit_arccot(t,y,left,right):
    use=(t>=left)&(t<=right)&np.isfinite(y);x=t[use];v=y[use]
    if len(x)<10 or np.ptp(v)<.2:return None
    low=[float(v.min()-5),.01,-45.,.25];high=[float(v.max()+2),15.,60.,90.]
    best=None
    for initial_s in [2.,8.,20.]:
        initial=[v.min(),min(np.ptp(v),14),0.,initial_s]
        r=least_squares(lambda p:arccot_model(x,*p)-v,np.clip(initial,np.array(low)+1e-7,np.array(high)-1e-7),
                        bounds=(low,high),max_nfev=2500)
        if best is None or np.sum(r.fun**2)<np.sum(best.fun**2):best=r
    A,B,tc,s=best.x
    width=2*s*np.tan(.4*np.pi);t90=tc-width/2;t10=tc+width/2
    singular=np.linalg.svd(best.jac,compute_uv=False)
    rank=int(np.sum(singular>singular[0]*1e-7));bound=bool(np.any(best.active_mask))
    return dict(A_C=A,B_drop_C=B,midpoint_min=tc,s_minutes=s,alpha_per_min=1/s,
                duration_90to10_min=width,t90_min=t90,t10_min=t10,
                rmse_C=float(np.sqrt(np.mean(best.fun**2))),n=len(x),success=bool(best.success),
                bound_active=bound,jacobian_rank=rank,
                transition_bracketed=bool(t90>=left and t10<=right and not bound and rank==4),
                fit_left_min=left,fit_right_min=right)

def main():
    protected=[P/'catalogs/1min/all_events.csv',P/'catalogs/5min/all_events.csv',P/'coldpool_flexible.py',P/'reference_old_detector.py']
    hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    catalogs={r:pd.read_csv(P/f'catalogs/{r}min/all_events.csv',parse_dates=['t0']) for r in [1,5]}
    cp={r:d.loc[d.cp_type.eq('coldpool')] for r,d in catalogs.items()}
    assert len(cp[5])==197 and len(cp[1])==310
    pairs=pd.read_csv(P/'overlap_same_category_20min.csv',parse_dates=['t0_5min','t0_1min'])
    pairs=pairs.loc[pairs.category_5min.eq('coldpool')];assert len(pairs)==189
    cases=pd.read_csv(P/'eight_unmatched_events/eight_original_5min_events.csv',parse_dates=['t0'])
    plotdata=pd.read_csv(P/'eight_unmatched_events/plot_data_and_criterion_flags.csv',parse_dates=['time_UTC'])
    example=json.loads((P/'statistics.json').read_text())['monotonic_example']
    anchor=pd.Timestamp(example['t0']);station=example['station']
    minutes=np.arange(-120,121); raw,mean,m5,five=traces(station,anchor,minutes)
    center=np.array([-5,0,5,10,15]);center_values=mean[center+120]
    for extent,name in [(60,'centered_example_1hour.png'),(120,'extended_temperature_context.png')]:
        fig,ax=plt.subplots(figsize=(12,5.5))
        ax.axvspan(-7,17,color='purple',alpha=.07,label='Complete mean support: −7..+17 min')
        if extent==120:ax.axvspan(-90,-60,color='gray',alpha=.13,label='Operational baseline: −90..−60 min')
        ax.plot(minutes,raw,color='#2878b5',lw=1,label='Raw 1-min temperature')
        ax.plot(m5,five,'s--',color='orange',ms=3,lw=1,label='Original 5-min temperature')
        ax.plot(minutes,mean,color='purple',lw=1.7,label='Centered 5-min mean at every 1-min timestamp')
        ax.plot(center,center_values,'D',color='purple',ms=7,label='Five values actually tested')
        ax.axvline(0,color='black',ls=':',lw=1)
        ax.set(xlim=(-extent,extent),xlabel='Minutes from original 5-min onset',ylabel='Temperature (°C)',title=f'{station} | {anchor:%Y-%m-%d %H:%M} UTC')
        focus_ticks(ax) if extent==60 else ax.xaxis.set_major_locator(MultipleLocator(30))
        ax.grid(alpha=.15);ax.legend(fontsize=8);fig.tight_layout();save(fig,name)

    # Matched spaghetti uses the SAME 189 stations/onsets in all three panels.
    matrices={k:[] for k in ['raw1','centered','original5']}
    for e in pairs.itertuples():
        a,b,_,c=traces(e.station_id,e.t0_5min,minutes)
        for k,v in zip(matrices,[a,b,c]):matrices[k].append(v)
    coverage=[];fig,axes=plt.subplots(2,3,figsize=(14,8),sharex=True)
    colors=['#2878b5','purple','darkorange'];titles=['Raw 1-min','Centered 5-min mean of 1-min','Original 5-min']
    for col,(key,color,title) in enumerate(zip(matrices,colors,titles)):
        matrix=np.array(matrices[key]);time=minutes if key!='original5' else m5
        base=(time>=-90)&(time<=-60);minimum=int(np.ceil(.8*base.sum()))
        valid_count=np.isfinite(matrix[:,base]).sum(axis=1)
        baseline=np.array([np.nanmean(a) if n>=minimum else np.nan for a,n in zip(matrix[:,base],valid_count)])
        for row,values in enumerate([matrix,matrix-baseline[:,None]]):
            ax=axes[row,col]
            for line in values:ax.plot(time,line,color=color,alpha=.10,lw=.5)
            avg=np.nanmean(values,axis=0);sd=np.nanstd(values,axis=0);n=np.isfinite(values).sum(axis=0)
            ax.fill_between(time,avg-sd,avg+sd,color='gray',alpha=.25);ax.plot(time,avg,color='black',lw=2)
            ax.axvspan(-90,-60,color='gray',alpha=.08);ax.axvline(0,color='black',ls=':',lw=.8)
            ax.set(title=f'{title}\n189 matched profiles; n(t)={n.min()}–{n.max()}',xlim=(-120,120))
            ax.grid(alpha=.15)
            coverage.extend(dict(series=key,mode='absolute' if row==0 else 'baseline_anomaly',minute=int(t),n=int(k),mean_C=float(v),sd_C=float(s)) for t,k,v,s in zip(time,n,avg,sd))
        axes[0,col].set_ylabel('Temperature (°C)');axes[1,col].set_ylabel('T − baseline mean (°C)');axes[1,col].set_xlabel('Minutes from SAME original 5-min onset')
        matrices[key]=matrix
    fig.suptitle('Matched temperature spaghetti: same 189 pairs, same reference onset; black mean, gray ±1 population SD',fontsize=12)
    fig.tight_layout(rect=[0,0,1,.96]);save(fig,'matched_temperature_spaghetti.png')
    pd.DataFrame(coverage).to_csv(OUT/'spaghetti_mean_sd_coverage.csv',index=False)
    np.savez_compressed(OUT/'matched_temperature_profiles.npz',minutes_1min=minutes,minutes_5min=m5,**matrices)
    pairs.to_csv(OUT/'matched_189_profile_index.csv',index=False)
    # Independent all-catalog ensembles are provided separately, not confused with matched samples.
    fig,axes=plt.subplots(1,2,figsize=(13,4.8));all_coverage=[]
    for ax,r,color in zip(axes,[5,1],['darkorange','#2878b5']):
        time=np.arange(-120,121,r);matrix=np.array([trace(e.station_id,e.t0,r,time) for e in cp[r].itertuples()])
        base=(time>=-90)&(time<=-60);counts=np.isfinite(matrix[:,base]).sum(axis=1)
        baseline=np.array([np.nanmean(a) if n>=np.ceil(.8*base.sum()) else np.nan for a,n in zip(matrix[:,base],counts)])
        values=matrix-baseline[:,None]
        for v in values:ax.plot(time,v,color=color,alpha=.09,lw=.5)
        avg=np.nanmean(values,axis=0);sd=np.nanstd(values,axis=0);n=np.isfinite(values).sum(axis=0)
        ax.plot(time,avg,color='black',lw=2);ax.fill_between(time,avg-sd,avg+sd,color='gray',alpha=.25)
        ax.axvline(0,color='black',ls=':');ax.set(title=f'{r}-min catalog: {len(matrix)} profiles; n(t)={n.min()}–{n.max()}',xlabel='Minutes from each catalog onset',ylabel='T − baseline mean (°C)',xlim=(-120,120));ax.grid(alpha=.15)
        all_coverage.extend(dict(resolution=r,minute=int(t),n=int(k),mean_C=float(v),sd_C=float(s)) for t,k,v,s in zip(time,n,avg,sd))
    fig.suptitle('Separate catalog populations: differences include event selection AND onset alignment',fontsize=12)
    fig.tight_layout();save(fig,'all_catalog_temperature_spaghetti.png')
    pd.DataFrame(all_coverage).to_csv(OUT/'all_catalog_spaghetti_coverage.csv',index=False)
    print('Temperature spaghetti complete',flush=True)

    # Pilot only: original example + four named comparison cases, not the whole catalog.
    pilot=[('EXAMPLE',station,anchor)]+[(f'CASE{n}',cases.loc[cases.case_id.eq(n)].iloc[0].station_id,cases.loc[cases.case_id.eq(n)].iloc[0].t0) for n in [4,2,6,7]]
    fitrows=[];sensitivity=[];fitdata=[];pilot_windows=[]
    for pid,st,t in pilot:
        a,b,x5,c=traces(st,t,minutes)
        # A reproducible exploratory cutoff: first minimum of complete smoothed data in +10..+90.
        eligible=(minutes>=10)&(minutes<=90)&np.isfinite(b)
        if not eligible.any():continue
        right=int(minutes[np.flatnonzero(eligible)[np.argmin(b[eligible])]])
        pilot_windows.append(dict(pilot_id=pid,station_id=st,anchor_UTC=t,left_min=-90,right_min=right,search_limit_reached=right==90))
        for name,time,y in [('raw1',minutes,a),('centered',minutes,b),('original5',x5,c)]:
            for left in [-120,-90,-60]:
                result=fit_arccot(time,y,left,right)
                if result is None:continue
                record=dict(pilot_id=pid,station_id=st,anchor_UTC=t,series=name,**result)
                sensitivity.append(record)
                if left==-90:
                    fitrows.append(record)
                    fitdata.extend(dict(pilot_id=pid,series=name,minute=int(x),observed_C=float(v),fitted_C=float(arccot_model(x,result['A_C'],result['B_drop_C'],result['midpoint_min'],result['s_minutes'])),inside_fit=bool(left<=x<=right)) for x,v in zip(time,y))
    fits=pd.DataFrame(fitrows);sens=pd.DataFrame(sensitivity);points=pd.DataFrame(fitdata)
    fits.to_csv(OUT/'arccot_pilot_parameters.csv',index=False);sens.to_csv(OUT/'arccot_window_sensitivity.csv',index=False)
    points.to_csv(OUT/'arccot_pilot_fit_values.csv',index=False);pd.DataFrame(pilot_windows).to_csv(OUT/'arccot_pilot_windows.csv',index=False)
    def draw_fit(ax,pid,normalized=False):
        for name,color in zip(['raw1','centered','original5'],colors):
            d=points.loc[points.pilot_id.eq(pid)&points.series.eq(name)];r=fits.loc[fits.pilot_id.eq(pid)&fits.series.eq(name)].iloc[0]
            values=d.observed_C if not normalized else (d.observed_C-r.A_C)/r.B_drop_C
            prediction=d.fitted_C if not normalized else (d.fitted_C-r.A_C)/r.B_drop_C
            ax.plot(d.minute,values,color=color,alpha=.65,lw=.8,label=name+' observations')
            ax.plot(d.loc[d.inside_fit,'minute'],prediction.loc[d.inside_fit],color=color,ls='--',lw=1.5,label=name+' fit')
        right=fits.loc[fits.pilot_id.eq(pid),'fit_right_min'].iloc[0]
        ax.axvspan(right,120,color='gray',alpha=.12);ax.axvline(0,color='black',ls=':',lw=.8)
        ax.set(xlim=(-90,90),ylabel='(T−A)/B' if normalized else 'Temperature (°C)',xlabel='Minutes from original 5-min onset');ax.grid(alpha=.15)
    fig,axes=plt.subplots(2,1,figsize=(12,7.5));draw_fit(axes[0],'EXAMPLE');draw_fit(axes[1],'EXAMPLE',True)
    axes[0].legend(fontsize=7,ncol=3);axes[0].set_title('Pilot 1: raw 1-min, centered mean, original 5-min — same fitting window')
    axes[1].set_title('Normalization for fitting only: (T−lower asymptote)/drop; shaded recovery excluded')
    fig.tight_layout();save(fig,'arccot_main_example.png')
    fig,axes=plt.subplots(2,2,figsize=(13,8))
    for ax,pid in zip(axes.flat,['CASE4','CASE2','CASE6','CASE7']):draw_fit(ax,pid);ax.set_title(pid)
    axes[0,0].legend(fontsize=6,ncol=2);fig.suptitle('Four additional pilots; gray area is excluded from the decreasing fit',fontsize=13)
    fig.tight_layout();save(fig,'arccot_four_additional_pilots.png')
    fig,axes=plt.subplots(1,3,figsize=(13,4.2))
    for ax,column,label in zip(axes,['B_drop_C','midpoint_min','duration_90to10_min'],['Asymptotic drop B (°C)','Midpoint offset (min)','90–10% duration (min)']):
        for name,color in zip(['raw1','centered','original5'],colors):
            d=sens.loc[sens.pilot_id.eq('EXAMPLE')&sens.series.eq(name)].sort_values('fit_left_min');ax.plot(d.fit_left_min,d[column],'o-',color=color,label=name)
        ax.set(xlabel='Fit start (min); end held fixed',ylabel=label,xticks=[-120,-90,-60]);ax.grid(alpha=.2)
    axes[0].legend(fontsize=8);fig.tight_layout();save(fig,'arccot_window_sensitivity.png')
    print('Five pilot profiles fitted; window sensitivity complete',flush=True)

    # Eight focused parameter-by-parameter comparisons; 1-min and 5-min share each axis.
    for e in cases.itertuples():
        fig,axes=plt.subplots(4,2,figsize=(14,10),sharex=True)
        fields=[('temperature','Temperature (°C)'),('dew_C','Dew point (°C)'),('speed_ms','Wind speed: stored mean (m/s)'),('gust','Gust: raw bin maximum (m/s)'),('rain_rate_mm_s','Rainfall rate (mm/h)'),('RH_percent','Relative humidity (%)'),('direction_deg','Wind direction (°)')]
        for ax,(field,label) in zip(axes.flat,fields):
            for r,color in [(1,'#2878b5'),(5,'darkorange')]:
                d=plotdata.loc[plotdata.case_id.eq(e.case_id)&plotdata.resolution_minutes.eq(r)&plotdata.relative_minute.between(-60,60)]
                y=d[field].copy()
                if field=='rain_rate_mm_s':y*=3600
                if field=='direction_deg':y.loc[y.diff().abs()>180]=np.nan
                ax.plot(d.relative_minute,y,color=color,lw=1,label=f'{r}-min')
            if field=='temperature':
                _,smooth,_,_=traces(e.station_id,e.t0,np.arange(-60,61));ax.plot(np.arange(-60,61),smooth,color='purple',lw=1,label='Centered mean')
            ax.set(title=label,xlim=(-60,60));ax.axvline(0,color='black',ls=':',lw=.8);focus_ticks(ax);ax.grid(alpha=.13)
        ax=axes.flat[-1]
        for r,offset,color in [(1,0,'#2878b5'),(5,2,'darkorange')]:
            d=plotdata.loc[plotdata.case_id.eq(e.case_id)&plotdata.resolution_minutes.eq(r)&plotdata.relative_minute.between(-60,60)]
            for j,flag in enumerate(['thermal_pass','wind_pass']):
                x=d.loc[d[flag].eq(True),'relative_minute'];ax.plot(x,np.full(len(x),offset+j),'|',ms=7,color=color)
        ax.set(yticks=[0,1,2,3],yticklabels=['1-min T','1-min W','5-min T','5-min W'],ylim=(-.6,3.6),title='Actual passing candidate anchors')
        for a in axes.flat:focus_ticks(a)
        axes[0,0].legend(fontsize=7,ncol=3)
        for a in axes[-1]:a.set_xlabel('Minutes from original 5-min onset (UTC reference)')
        fig.suptitle(f'Case {e.case_id}: {e.station_id} | {e.t0:%Y-%m-%d %H:%M} UTC | parameter-by-parameter, ±60 min',fontsize=13)
        fig.tight_layout(rect=[0,0,1,.96]);save(fig,f'case_{e.case_id:02d}_same_axis_comparison.png')

    # Case 4 full monthly context; no inference from plotted curves alone.
    start=pd.Timestamp('2025-03-01');path=ROOT/'BAMNET02/bamnet02_AWS_Level2monthly_202503.nc';ref=pd.Timestamp('2025-03-12 06:15')
    full={};group_rows=[];audit=[];alternatives=[]
    for r in [1,5]:
        module=detector
        if r==5:
            import reference_old_detector as module
        timing=module.Timing(r);f=module.load_month(path,start,pd.Timestamp('2025-04-01'),timing)
        events,_,masks=module.classify_frame(f,timing,'legacy');d=diagnostics(f,r,masks)
        expected=catalogs[r].loc[catalogs[r].station_id.eq('BAMNET02')&catalogs[r].t0.between(start,pd.Timestamp('2025-04-01'),inclusive='left')]
        for typ,onsets in zip(['coldpool','temperature_only','wind_only'],events):assert set(pd.to_datetime(onsets))==set(expected.loc[expected.cp_type.eq(typ),'t0'])
        full[r]=(f,d,masks)
        for typ,mask in zip(['thermal','wind'],masks[:2]):
            for g in module.event_groups(mask,timing,'legacy'):
                a,b=f.index[g]
                if a<=ref+pd.Timedelta('60min') and b>=ref-pd.Timedelta('60min'):
                    group_rows.append(dict(resolution=r,kind=typ,start_UTC=a,end_UTC=b,span_min=(b-a).total_seconds()/60))
        local=d.loc[ref-pd.Timedelta('90min'):ref+pd.Timedelta('90min')].copy()
        local['temperature_C']=f.temperature.reindex(local.index);local['gust_ms']=f.gust.reindex(local.index)
        local['time_UTC']=local.index;local['relative_minute']=(local.index-ref).total_seconds()/60;local['resolution']=r;audit.append(local)
        # Alternative B: joint qualifying anchors, then the same gap-chain consolidation.
        joint=masks[0].fillna(False).astype(bool)&masks[1]
        for label,groups in [('joint_first_gap_chain',module.event_groups(joint,timing,'exclude'))]:
            for g in groups:
                stamp=f.index[g[0]]
                if abs((stamp-ref).total_seconds()/60)<=90:alternatives.append(dict(resolution=r,method=label,onset_UTC=stamp))
        # Alternative C (experiment): maximal contiguous joint runs, then 20-min lockout from retained onset.
        idx=np.flatnonzero(joint.values);runs=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1) if len(idx) else []
        retained=[]
        for run in runs:
            stamp=f.index[run[0]]
            if not retained or stamp-retained[-1]>=pd.Timedelta('20min'):retained.append(stamp)
        for stamp in retained:
            if abs((stamp-ref).total_seconds()/60)<=90:alternatives.append(dict(resolution=r,method='EXPERIMENT_contiguous_then_onset_lockout',onset_UTC=stamp))
    pd.concat(audit).to_csv(OUT/'case4_candidate_steps.csv',index=False);pd.DataFrame(group_rows).to_csv(OUT/'case4_group_intervals.csv',index=False)
    pd.DataFrame(alternatives).to_csv(OUT/'case4_experimental_consolidation.csv',index=False)
    f,d,masks=full[1];local=d.loc['2025-03-12 05:40':'2025-03-12 06:45']
    pos=np.flatnonzero(local.thermal_pass.to_numpy());runs=np.split(pos,np.flatnonzero(np.diff(pos)>1)+1)
    bursts=pd.DataFrame([dict(start_UTC=local.index[g[0]],end_UTC=local.index[g[-1]],n_anchors=len(g),all_wind_pass=bool(local.wind_pass.iloc[g].all())) for g in runs])
    bursts['gap_from_previous_last_anchor_min']=(bursts.start_UTC-pd.to_datetime(bursts.end_UTC).shift()).dt.total_seconds()/60
    bursts.to_csv(OUT/'case4_contiguous_thermal_bursts.csv',index=False)
    assert list(bursts.n_anchors)==[4,3,7] and d.loc[pd.Timestamp('2025-03-12 05:52'),'eq2_pass']
    fig,axes=plt.subplots(4,1,figsize=(12,8),sharex=True)
    for r,color in [(1,'#2878b5'),(5,'darkorange')]:
        frame,di,_=full[r];q=di.loc[ref-pd.Timedelta('60min'):ref+pd.Timedelta('60min')];x=(q.index-ref).total_seconds()/60
        axes[0].plot(x,frame.temperature.reindex(q.index),color=color,label=f'{r}-min T')
        axes[1].plot(x,q.T20_C,color=color,label=f'{r}-min ΔT20');axes[1].plot(x,q.T5_C,color=color,ls='--',label=f'{r}-min ΔT5')
        for j,flag in enumerate(['drop20_pass','drop5_pass','monotonic_pass','thermal_pass','eq2_pass','eq3_pass']):
            axes[2].plot(x[q[flag]],np.full(q[flag].sum(),j+(0 if r==1 else .25)),'|',color=color,ms=6)
    q=d.loc[ref-pd.Timedelta('60min'):ref+pd.Timedelta('60min')];x=(q.index-ref).total_seconds()/60
    axes[3].plot(x,f.gust.reindex(q.index),color='sienna',label='Actual 1-min gust')
    axes[3].plot(x,q.max_gust_window_ms,color='gray',ls=':',label='Max gust in t−20..t+40')
    early=pd.Timestamp('2025-03-12 05:52');axes[3].axvspan(-43,17,color='orange',alpha=.12,label='Wind window for 05:52 candidate: 05:32–06:32')
    for a in axes:
        a.axvline(-23,color='purple',ls='--',label='New grouped onset 05:52' if a==axes[0] else None);a.axvline(0,color='black',ls=':',label='Original onset 06:15' if a==axes[0] else None)
        a.set_xlim(-60,60);focus_ticks(a);a.grid(alpha=.15)
    axes[0].set_ylabel('T (°C)');axes[0].legend(fontsize=7,ncol=4)
    axes[1].axhline(-2,color='gray',ls=':');axes[1].axhline(-.5,color='gray',ls=':');axes[1].legend(fontsize=7,ncol=4);axes[1].set_ylabel('Drop (°C)')
    axes[2].set(yticks=range(6),yticklabels=['20-min drop','5-min drop','Monotonic','Thermal','Eq. 2','Eq. 3'],ylabel='Actual pass flags')
    axes[3].legend(fontsize=7,ncol=2);axes[3].set(ylabel='Gust (m/s)',xlabel='Minutes from 06:15 UTC, 12 March 2025')
    fig.tight_layout();save(fig,'case4_intermediate_steps.png')
    print('Case 4 full-month masks and consolidation alternatives audited',flush=True)

    # Verify mean versus maximum directly against raw samples in this case, not from labels.
    with netCDF4.Dataset(path) as ds:
        secs=detector.read_time(ds['time_1sec']);lo,hi=np.searchsorted(secs,[int((ref-pd.Timedelta('2h')).timestamp()),int((ref+pd.Timedelta('2h')).timestamp())])
        times=pd.to_datetime(secs[lo:hi],unit='s')
        rawwind=pd.DataFrame({k:np.ma.filled(ds[v][lo:hi].astype(float),np.nan) for k,v in [('raw_speed','wind_speed'),('u','u_wind'),('v','v_wind')]},index=times)
        agg=[]
        for r in [1,5]:
            group=rawwind.resample(f'{r}min');g=group.agg({'raw_speed':['mean','max','count'],'u':'mean','v':'mean'})
            index=pd.to_datetime(detector.read_time(ds[f'time_{r}min']),unit='s')
            stored=pd.Series(np.ma.filled(ds[f'wind_speed_{r}min'][:].astype(float),np.nan),index=index)
            for stamp,row in g.iterrows():
                agg.append(dict(resolution=r,time_UTC=stamp,stored_speed_ms=stored.get(stamp,np.nan),scalar_mean_raw_ms=row[('raw_speed','mean')],
                                raw_maximum_ms=row[('raw_speed','max')],raw_count=row[('raw_speed','count')],vector_mean_magnitude_ms=np.hypot(row[('u','mean')],row[('v','mean')])))
    aggregation=pd.DataFrame(agg);aggregation.to_csv(OUT/'case4_raw_wind_aggregation.csv',index=False)
    aggregation_stats=[]
    for r,g in aggregation.groupby('resolution'):
        usable=g.dropna(subset=['stored_speed_ms','scalar_mean_raw_ms','raw_maximum_ms'])
        aggregation_stats.append(dict(resolution=int(r),bins=len(usable),scalar_mean_vs_stored_mae_ms=float((usable.scalar_mean_raw_ms-usable.stored_speed_ms).abs().mean()),
            vector_mean_vs_stored_mae_ms=float((usable.vector_mean_magnitude_ms-usable.stored_speed_ms).abs().mean()),max_gust_minus_stored_mean_ms=float((usable.raw_maximum_ms-usable.stored_speed_ms).max()),
            raw_valid_count_min=int(usable.raw_count.min()),raw_valid_count_max=int(usable.raw_count.max())))
        assert (usable.raw_maximum_ms>=usable.scalar_mean_raw_ms-1e-9).all()
    pd.DataFrame(aggregation_stats).to_csv(OUT/'case4_wind_aggregation_summary.csv',index=False)
    # Fit implementation check on a known synthetic sigmoid; no annual fitting is performed.
    test_t=np.arange(-90,61,dtype=float);test_y=arccot_model(test_t,24.,5.,3.,4.)
    test=fit_arccot(test_t,test_y,-90,60)
    np.testing.assert_allclose([test['A_C'],test['B_drop_C'],test['midpoint_min'],test['s_minutes']],[24,5,3,4],atol=1e-4)
    assert hashes=={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    summary=dict(coldpools_5min=197,coldpools_1min_centered=310,matched_within20=189,unmatched_original5=8,unmatched_new1=121,
                 fit_pilot_profiles=len(pilot),fit_main_rows=len(fits),fit_sensitivity_rows=len(sens),
                 mean_alignment='centered; centers t−5,t,t+5,t+10,t+15; complete source t−7..t+17',
                 baseline_minutes=[-90,-60],baseline_minimum_coverage=.8,comparison_minutes=[-60,60],spaghetti_minutes=[-120,120],
                 case4_early_anchor_wind_pass=True,case4_gap_chain_joins_min=[19,12],original_hashes=hashes,
                 main_fit_bound_count=int(fits.bound_active.sum()),main_fit_transition_bracketed_count=int(fits.transition_bracketed.sum()),wind_aggregation=aggregation_stats)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with pd.ExcelWriter(OUT/'Meeting_Centered_Revision_Results.xlsx',engine='openpyxl') as writer:
        fits.to_excel(writer,sheet_name='ARCCOT_15_FITS',index=False);sens.to_excel(writer,sheet_name='FIT_WINDOW_SENSITIVITY',index=False)
        pd.DataFrame(pilot_windows).to_excel(writer,sheet_name='PILOT_WINDOWS',index=False)
        pd.concat(audit).to_excel(writer,sheet_name='CASE4_CANDIDATE_STEPS',index=False)
        pd.DataFrame(group_rows).to_excel(writer,sheet_name='CASE4_GROUP_INTERVALS',index=False)
        bursts.to_excel(writer,sheet_name='CASE4_THERMAL_BURSTS',index=False)
        pd.DataFrame(alternatives).to_excel(writer,sheet_name='CASE4_EXPERIMENTS',index=False)
        aggregation.to_excel(writer,sheet_name='RAW_WIND_CHECK',index=False)
        pd.DataFrame(aggregation_stats).to_excel(writer,sheet_name='WIND_AGGREGATION_SUMMARY',index=False)
        cases.to_excel(writer,sheet_name='EIGHT_UNMATCHED_ORIGINAL',index=False)
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
