"""One case per slide, two multi-axis overlay graphs; no separated variable panels.

Reuses the verified full-month diagnostics from build_comparison.py. This script
changes presentation only and does not rerun or modify the detection catalogs.
"""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import tempfile
import numpy as np
import pandas as pd
import netCDF4
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import sys

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
sys.path.insert(0, str(RESULTS))
from coldpool_flexible import read_time

COLORS = {'coldpool': 'black', 'temperature_only': 'blue', 'wind_only': 'darkorange'}
LABELS = {'coldpool': 'Cold pool', 'temperature_only': 'Temperature only', 'wind_only': 'Wind only'}


def limits(arrays, zero=False):
    values = np.concatenate([np.asarray(a, dtype=float) for a in arrays])
    values = values[np.isfinite(values)]
    if not len(values): return (0., 1.)
    lo, hi = values.min(), values.max()
    padding = max(.12*(hi-lo), .2)
    return (0. if zero else lo-padding, max(hi+padding, .5))


def draw_overlay(fig, bottom, case, resolution, data, temp, catalog, scales):
    d = data.sort_values('relative_minute')
    x = d.relative_minute.to_numpy()
    anchor = case.t0
    assert len(d) == (241 if resolution == 1 else 49)
    assert x[0] == -120 and x[-1] == 120
    ax = fig.add_axes([.055, bottom, .605, .26])
    axes = [ax]
    for offset, label, color, scale in [
        (1., 'Dew point (°C)', 'red', scales['dew']),
        (1.12, 'Rain rate (mm/h)', 'green', scales['rain']),
        (1.24, 'Wind / anomaly (m/s)', 'darkorange', scales['wind']),
        (1.36, 'Wind direction (°)', 'purple', (0, 360)),
        (1.48, 'RH (%)', 'darkturquoise', (0, 105)),
    ]:
        twin = ax.twinx()
        twin.spines['right'].set_position(('axes', offset))
        twin.set_ylabel(label, color=color, fontsize=8.5, labelpad=7)
        twin.tick_params(axis='y', colors=color, labelsize=8)
        twin.set_ylim(scale)
        twin.patch.set_visible(False)
        axes.append(twin)
    dew, rain, wind, direction, rh = axes[1:]
    ax.plot(x, d.temperature, color='blue', lw=1.4, zorder=5)
    dew.plot(x, d.dew_C, color='red', lw=1.05)
    rain.plot(x, d.rain_rate_mm_s*3600, color='green', lw=.75)
    wind.plot(x, d.speed_ms, color='orange', lw=1.05)
    wind.plot(x, d.gust, color='sienna', lw=.7, alpha=.65)
    wind.plot(x, d.max_gust_window_ms, color='gray', lw=.9, ls=':')
    wind.plot(x, d.eq3_threshold_ms, color='darkorange', lw=1, ls='-.')
    wind.plot(x, d.max_anomaly_ms, color='saddlebrown', lw=1, ls=':')
    wind.plot(x, d.eq2_threshold_ms, color='olive', lw=1, ls='--')
    theta = d.direction_deg.copy()
    theta.loc[theta.diff().abs()>180] = np.nan
    direction.plot(x, theta, color='purple', lw=.8)
    direction.set_yticks([0, 90, 180, 270, 360])
    rh.plot(x, d.RH_percent, color='darkturquoise', lw=.9)
    rh.axhline(90, color='darkturquoise', lw=.8, ls='--')
    times = pd.DatetimeIndex(d.time_UTC)
    # Endpoint-aligned curves: compare actual T(s) to T(s-20)-2 or T(s-5)-0.5.
    # The first is the original 20-min drop test with candidate anchor t=s-15.
    threshold20 = temp.reindex(times-pd.Timedelta('20min')).to_numpy()-2
    threshold5 = temp.reindex(times-pd.Timedelta('5min')).to_numpy()-.5
    ax.plot(x, threshold20, color='cornflowerblue', ls='--', lw=.95)
    ax.plot(x, threshold5, color='lightcoral', ls='--', lw=.95)
    ax.fill_between(x, 0, 1, where=d.monotonic_pass.eq(True), transform=ax.get_xaxis_transform(),
                    step='mid', color='limegreen', alpha=.13)
    nearby = catalog.loc[catalog.station_id.eq(case.station_id) & catalog.t0.between(times[0], times[-1])]
    ax.axvline(0, color='gray', lw=1.1, ls=':')
    for e in nearby.itertuples():
        ax.axvline((e.t0-anchor).total_seconds()/60, color=COLORS[e.cp_type], lw=1.3, ls='--')
    ax.set(xlim=(-120, 120), ylim=scales['temperature'], ylabel='Temperature (°C)')
    ax.yaxis.label.set_color('blue'); ax.tick_params(axis='y', colors='blue', labelsize=8)
    ticks = np.arange(-120, 121, 30)
    ax.set_xticks(ticks, [(anchor+pd.Timedelta(minutes=int(t))).strftime('%H:%M') for t in ticks], fontsize=8)
    ax.set_xlabel('Time (UTC) — dotted gray line: original 5-minute onset', fontsize=8, labelpad=3)
    ax.grid(alpha=.18)
    label = 'Original 5-minute detection' if resolution == 5 else 'New 1-minute detection — new mean-based monotonicity'
    fig.text(.055, bottom+.278, label, fontsize=12, weight='bold')
    at_zero = d.loc[d.relative_minute.eq(0)].iloc[0]
    status = lambda field: 'PASS' if at_zero[field] == True else 'FAIL'
    fig.text(.055, bottom-.061,
             f'At original onset: ΔT20 = {at_zero.T20_C:.2f}°C [{status("drop20_pass")}]; '
             f'ΔT5 = {at_zero.T5_C:.2f}°C [{status("drop5_pass")}]; '
             f'monotonicity [{status("monotonic_pass")}]; wind [{status("wind_pass")}]', fontsize=8.5)
    assert len(axes) == 6 and ax.get_xlim() == (-120., 120.)
    return {'resolution_minutes': resolution, 'data_points': len(d), 'y_limits': scales}


def run(root):
    output_dir = HERE/'overlay_slides'
    output_dir.mkdir(exist_ok=True)
    cases = pd.read_csv(HERE/'eight_original_5min_events.csv', parse_dates=['t0'])
    data = pd.read_csv(HERE/'plot_data_and_criterion_flags.csv', parse_dates=['time_UTC'])
    summaries = pd.read_csv(HERE/'anchor_diagnostics.csv')
    catalogs = {r: pd.read_csv(RESULTS/f'catalogs/{r}min/all_events.csv', parse_dates=['t0']) for r in [1,5]}
    hashes_before = {r: hashlib.sha256((RESULTS/f'catalogs/{r}min/all_events.csv').read_bytes()).hexdigest() for r in [1,5]}
    legend = [
        Line2D([],[],color='blue',label='Temperature'),
        Line2D([],[],color='red',label='Dew point'),
        Line2D([],[],color='green',label='Rainfall rate'),
        Line2D([],[],color='orange',label='Wind speed'),
        Line2D([],[],color='purple',label='Wind direction'),
        Line2D([],[],color='darkturquoise',label='Relative humidity'),
        Line2D([],[],color='cornflowerblue',ls='--',label='2°C threshold: T(s−20)−2'),
        Line2D([],[],color='lightcoral',ls='--',label='0.5°C threshold: T(s−5)−0.5'),
        Line2D([],[],color='sienna',alpha=.65,label='Gust (raw bin maximum)'),
        Line2D([],[],color='gray',ls=':',label='Max gust: t−20..t+40'),
        Line2D([],[],color='darkorange',ls='-.',label='Eq. 3 gust threshold (conditional)'),
        Line2D([],[],color='saddlebrown',ls=':',label='Max wind anomaly: t−20..t+40'),
        Line2D([],[],color='olive',ls='--',label='Eq. 2 anomaly threshold'),
        Line2D([],[],color='darkturquoise',ls='--',label='RH 90% (context only)'),
        Patch(facecolor='limegreen',alpha=.2,label='Monotonicity passes at candidate t'),
        *[Line2D([],[],color=c,ls='--',label=LABELS[k]+' onset') for k,c in COLORS.items()],
    ]
    checks = []
    with PdfPages(output_dir/'Table_and_8_Overlay_Cases_EN.pdf') as pdf:
        fig = plt.figure(figsize=(16,11.3))
        fig.text(.045,.94,'Eight original 5-minute events without a new cold-pool match within ±20 minutes',fontsize=19,weight='bold')
        ax=fig.add_axes([.045,.27,.91,.56]); ax.axis('off')
        rows=[]
        for c in cases.itertuples():
            label=summaries.loc[summaries.case_id.eq(c.case_id)&summaries.resolution_minutes.eq(1),'new_events_within20_UTC'].iloc[0]
            rows.append([c.case_id,c.station_id,f'{c.t0:%Y-%m-%d %H:%M}',label])
        table=ax.table(cellText=rows,colLabels=['Case','Station','Original 5-min onset (UTC)','New 1-min events within ±20 min'],colWidths=[.055,.13,.25,.565],cellLoc='left',bbox=[0,0,1,1])
        table.auto_set_font_size(False);table.set_fontsize(12)
        for (r,c),cell in table.get_celld().items():
            cell.set_edgecolor('#d3d9df')
            if r==0:cell.set_facecolor('#dce9f2');cell.set_text_props(weight='bold')
            elif r%2:cell.set_facecolor('#f5f8fa')
        fig.text(.045,.87,'Same station, same cold-pool category, one-to-one onset matching. UTC throughout; WIB = UTC +7 hours.',fontsize=12)
        fig.text(.045,.20,'After the explanation slide: ONE CASE PER SLIDE, TWO OVERLAY GRAPHS.\nTop = original 5-minute; bottom = new 1-minute. Every graph spans ±2 hours from the original 5-minute onset.\nAll six meteorological variables share one time plot, using separate colored vertical axes.',fontsize=12,linespacing=1.5)
        fig.text(.045,.08,'Identical vertical scales within each case. The archived detection results and full-month diagnostics are unchanged.\nCase 4 is still detected, but its new catalog onset is 23 minutes earlier and therefore outside the matching limit.',fontsize=11,linespacing=1.4)
        pdf.savefig(fig);plt.close(fig)
        for case in cases.itertuples():
            pair = {r:data.loc[data.case_id.eq(case.case_id)&data.resolution_minutes.eq(r)].copy() for r in [5,1]}
            temperature = {}
            path=root/case.station_id/f'{case.station_id.lower()}_AWS_Level2monthly_{case.t0:%Y%m}.nc'
            with netCDF4.Dataset(path) as ds:
                for r in [5,1]:
                    temperature[r]=pd.Series(np.ma.filled(ds[f'air_temperature_{r}min'][:].astype(float),np.nan),
                                             index=pd.to_datetime(read_time(ds[f'time_{r}min']),unit='s'))
            temp_curves=[]
            for r,d in pair.items():
                times=pd.DatetimeIndex(d.time_UTC)
                temp_curves.extend([d.temperature,temperature[r].reindex(times-pd.Timedelta('20min')).to_numpy()-2,
                                    temperature[r].reindex(times-pd.Timedelta('5min')).to_numpy()-.5])
            scales={'temperature':limits(temp_curves),'dew':limits([d.dew_C for d in pair.values()]),
                    'rain':limits([d.rain_rate_mm_s*3600 for d in pair.values()],True),
                    'wind':limits([d[c] for d in pair.values() for c in ['speed_ms','gust','max_gust_window_ms','max_anomaly_ms','eq2_threshold_ms','eq3_threshold_ms']])}
            fig=plt.figure(figsize=(16,11.3))
            fig.text(.055,.98,f'Case {case.case_id} — {case.station_id} | Original onset: {case.t0:%Y-%m-%d %H:%M} UTC | ±2 hours',fontsize=15,weight='bold')
            fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.5,.96),ncol=4,fontsize=8.5,frameon=True,columnspacing=2.1,handlelength=2.5)
            for r,bottom in [(5,.55),(1,.15)]:
                result=draw_overlay(fig,bottom,case,r,pair[r],temperature[r],catalogs[r],scales)
                result.update(case_id=int(case.case_id),display_minutes=[-120,120]);checks.append(result)
            fig.text(.055,.033,'Temperature thresholds are aligned to the plotted endpoint s: the 2°C comparison corresponds to candidate t=s−15 min. Green shading is at candidate t.\nWind: compare max anomaly to Eq. 2; only if max anomaly is missing, compare max gust to Eq. 3. Rain is a rate, RH 90% is context only. No interpolation.',fontsize=8.5,linespacing=1.4)
            name=f'case_{case.case_id:02d}_{case.station_id}_{case.t0:%Y%m%d_%H%M}_paired_overlay.png'
            fig.savefig(output_dir/name,dpi=180)
            pdf.savefig(fig);plt.close(fig)
            print(name,flush=True)
    # Insert table, existing verified explanation page, and eight paired cases.
    output=RESULTS/'Meeting_New_Monotonic_EN_Overlay_8Cases.pdf'
    with tempfile.TemporaryDirectory(prefix='bamnet_overlay_') as temp:
        tmp=Path(temp)
        subprocess.run(['pdfseparate',str(RESULTS/'Meeting_New_Monotonic_EN_Revised.pdf'),str(tmp/'base-%02d.pdf')],check=True)
        subprocess.run(['pdfseparate','-f','6','-l','6',str(RESULTS/'Meeting_New_Monotonic_EN_8Events.pdf'),str(tmp/'reason-%02d.pdf')],check=True)
        subprocess.run(['pdfseparate',str(output_dir/'Table_and_8_Overlay_Cases_EN.pdf'),str(tmp/'overlay-%02d.pdf')],check=True)
        base=sorted(tmp.glob('base-*.pdf')); overlay=sorted(tmp.glob('overlay-*.pdf'))
        assert len(base)==11 and len(overlay)==9
        inserted=[overlay[0],tmp/'reason-06.pdf',*overlay[1:]]
        subprocess.run(['pdfunite',*map(str,inserted),str(output_dir/'Comparison_Overlay_EN.pdf')],check=True)
        subprocess.run(['pdfunite',*map(str,[*base[:4],*inserted,*base[4:]]),str(output)],check=True)
    assert all(hashlib.sha256((RESULTS/f'catalogs/{r}min/all_events.csv').read_bytes()).hexdigest()==hashes_before[r] for r in [1,5])
    validation={'status':'passed','case_slides':8,'graphs_per_case_slide':2,'graphs':16,'axes_per_graph':6,
                'pdf_pages':21,'display_minutes':[-120,120],'same_scales_within_each_pair':True,
                'detection_catalog_hashes_unchanged':hashes_before,'plots':checks}
    (output_dir/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(output,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root',type=Path,default=Path('/workspace/NewJournal'))
    run(parser.parse_args().data_root)
