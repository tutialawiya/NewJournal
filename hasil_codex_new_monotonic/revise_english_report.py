"""Presentation-only revision: ±1-hour example and original-5-minute retention.

Detection catalogs, criteria, matching pairs, and physical analyses are unchanged.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import netCDF4
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image
from coldpool_flexible import read_time

P=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--data-root',type=Path,default=Path('/workspace/NewJournal'))
ROOT=parser.parse_args().data_root
s=json.loads((P/'statistics.json').read_text())
example=s['monotonic_example'];anchor=pd.Timestamp(example['t0'])
source=ROOT/example['station']/f"{example['station'].lower()}_AWS_Level2monthly_{anchor:%Y%m}.nc"
with netCDF4.Dataset(source) as ds:
    one=pd.Series(np.ma.filled(ds['air_temperature_1min'][:].astype(float),np.nan),index=pd.to_datetime(read_time(ds['time_1min']),unit='s'))
    five=pd.Series(np.ma.filled(ds['air_temperature_5min'][:].astype(float),np.nan),index=pd.to_datetime(read_time(ds['time_5min']),unit='s'))
minutes=np.arange(-60,61)
raw=one.reindex(anchor+pd.to_timedelta(minutes,unit='min'))
five_minutes=np.arange(-60,61,5)
reference=five.reindex(anchor+pd.to_timedelta(five_minutes,unit='min'))
centers=np.array([-5,0,5,10,15])
means=np.array([one.reindex(pd.date_range(anchor+pd.Timedelta(minutes=int(c)-2),anchor+pd.Timedelta(minutes=int(c)+2),freq='1min')).mean(skipna=False) for c in centers])
assert len(raw)==121 and len(reference)==25 and np.isfinite(means).all()
fig,ax=plt.subplots(figsize=(12,5.7))
ax.axvspan(-7,17,color='purple',alpha=.055,label='Source support of tested means: −7 to +17 min')
ax.plot(minutes,raw,'o-',ms=2.8,lw=1.1,color='#1f77b4',label='Raw 1-min temperature')
ax.plot(five_minutes,reference,'s--',ms=4,lw=1.2,color='orange',label='Original 5-min aggregated temperature')
ax.plot(centers,means,'D-',ms=6,lw=2.3,color='purple',label='Five centered means used by the new monotonicity test')
ax.axvline(0,color='black',ls=':',lw=1)
ax.set(xlim=(-60,60),xticks=np.arange(-60,61,15),xlabel='Minutes from the original 5-min onset anchor',ylabel='Temperature (°C)',
       title=f"One-hour context on each side | {example['station']} | {anchor:%Y-%m-%d %H:%M} UTC")
ax.grid(alpha=.18);ax.legend(fontsize=8,loc='best')
fig.tight_layout();fig.savefig(P/'plots/monotonic_actual_example_1hour.png',dpi=190)
assert tuple(ax.get_xlim())==(-60.,60.)
plt.close(fig)
pd.DataFrame({'relative_minute':minutes,'time_UTC':raw.index,'raw_temperature_1min_C':raw.to_numpy()}).to_csv(P/'monotonic_example_1hour_values.csv',index=False)

ov=pd.read_csv(P/'overlap_sensitivity.csv')
selected=ov.loc[ov['sample']=='QA_excluded']
cp=selected.loc[selected.category=='coldpool'].sort_values('tolerance_minutes')
cp20=cp.loc[cp.tolerance_minutes==20].iloc[0]
assert int(cp20.n_5min)==197 and int(cp20.n_1min)==310 and int(cp20.matched)==189
assert np.isclose(cp20.percent_5min_matched,189/197*100)
fig,ax=plt.subplots(figsize=(10.5,5.5))
for category,label,color in [('coldpool','Cold-pool candidates','#235c83'),('temperature_only','Temperature-only, QA excluded','#c4812a'),('wind_only','Wind-only','#258465')]:
    d=selected.loc[selected.category==category].sort_values('tolerance_minutes')
    assert d.n_5min.nunique()==1
    percent=100*d.matched/d.n_5min
    np.testing.assert_allclose(percent,d.percent_5min_matched)
    ax.plot(d.tolerance_minutes,percent,'o-',lw=2.6 if category=='coldpool' else 1.5,color=color,label=f'{label}: original n={int(d.n_5min.iloc[0]):,}')
ax.annotate('189 / 197 = 95.9%\nat ±20 minutes',xy=(20,cp20.percent_5min_matched),xytext=(7,78),fontsize=11,
            bbox={'boxstyle':'round,pad=.4','fc':'white','ec':'#235c83'},arrowprops={'arrowstyle':'->','color':'#235c83'})
ax.set(xlim=(-.8,31),ylim=(0,105),xticks=[0,5,10,20,30],xlabel='Allowed onset separation (minutes)',
       ylabel='Original 5-min events with a new 1-min same-category match (%)',
       title='How many original 5-minute events are retained in the new 1-minute catalog?')
ax.legend(fontsize=9,loc='lower right');ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(P/'plots/overlap_original5min_retention.png',dpi=190);plt.close(fig)
selected.assign(recomputed_percent_of_original_5min=100*selected.matched/selected.n_5min).to_csv(P/'overlap_original5min_retention.csv',index=False)

old_overlap=pd.read_csv(P/'old_new_overlap_sensitivity.csv')
oldcp=int(old_overlap.loc[(old_overlap.category=='coldpool')&(old_overlap.tolerance_minutes==20),'matches'].iloc[0])
perf=s['speed_vs_gust'][0]

def textpage(pdf,title,paragraphs):
    fig=plt.figure(figsize=(11.7,8.3))
    fig.text(.05,.94,title,fontsize=20,weight='bold')
    y=.85
    for text in paragraphs:
        fig.text(.06,y,text,fontsize=12,va='top',linespacing=1.45)
        y-=.07+.04*len(text.split('\n'))
    pdf.savefig(fig);plt.close(fig)

def imagepage(pdf,title,name,caption):
    fig=plt.figure(figsize=(11.7,8.3))
    fig.text(.04,.95,title,fontsize=17,weight='bold')
    ax=fig.add_axes([.04,.15,.92,.74]);ax.imshow(Image.open(P/'plots'/name));ax.axis('off')
    fig.text(.04,.085,caption,fontsize=10,va='top')
    pdf.savefig(fig);plt.close(fig)

output=P/'Meeting_New_Monotonic_EN_Revised.pdf'
with PdfPages(output,metadata={'Title':'BAMNET 2025: New Monotonicity — Revised English Report','Subject':'One-hour temperature context and retention of original five-minute detections'}) as pdf:
    textpage(pdf,'New monotonicity experiment: BAMNET 2025',[
        '1-minute input retained. Only the monotonicity test uses five 5-minute means.',
        'New: 310 cold-pool candidates; 4,000 wind-only; 205 temperature-only.',
        'Previous 1-minute result: 187 / 4,117 / 148. Original 5-minute: 197 / 2,294 / 178.',
        '205 thermal-only entries = 148 valid episodes +57 legacy missing-mask QA entries.',
        'All 57 available files were processed. Satellite verification has not been performed.'
    ])
    imagepage(pdf,'Exact new monotonicity definition','new_monotonic_definition_EN.png',
        'Monotonicity uses four increments between five centered means; raw temperature-drop tests remain unchanged.')
    imagepage(pdf,'A real temperature example: −60 to +60 minutes','monotonic_actual_example_1hour.png',
        'The reference is the original 5-min onset, not necessarily the new 1-min onset. Purple marks only the five means tested.\nThe wider view is context; criterion windows are unchanged. Passing monotonicity alone does not confirm a cold pool.')
    imagepage(pdf,'Retention of original 5-minute events in the new 1-minute catalog','overlap_original5min_retention.png',
        'At ±20 min: 189 of 197 original 5-min cold-pool candidates have a new 1-min cold-pool match = 95.9%; 8 have no such match.\nDenominator: original 5-min events. Same station, same category, one-to-one matching; thermal QA artifacts excluded.')
    textpage(pdf,'Changes relative to the previous 1-minute algorithm',[
        f'Cold-pool pairs within ±20 minutes: {oldcp} (old 1-minute 187 versus new 1-minute 310).',
        'More candidates are not automatically more accurate detections.\nThe modified constraint is an explicit sensitivity experiment.',
        'Five centered means span 25 source minutes (t−7..t+17).\nIt is impossible to form five disjoint 5-minute blocks from only 21 samples.',
        'Raw drop tests still use t−5..t+15 and t−5..t.\nWind equations and event grouping are unchanged.'
    ])
    imagepage(pdf,'Thermal-only wind response and baseline','temperature_only_wind_analysis.png',
        '148 valid thermal-only episodes: speed increases in 81, decreases in 61, unchanged in 1; 5 have insufficient data.\nBackground −40..−20 min; event 0..20 min; each mean requires at least 17 of 21 samples.')
    textpage(pdf,'Direction and baseline results',[
        f'Median speed change: {s["delta_speed_distribution"]["50%"]:.3f} m/s; n=143.',
        f'Reliable vector-mean directions: {s["direction_reliable_count"]}; median absolute rotation {s["absolute_direction_change_reliable"]["50%"]:.1f}°.',
        f'Baseline vs mean-speed change: rho={s["baseline_delta_speed_spearman"]["rho"]:.3f}.\nBaseline vs peak change: rho={s["baseline_peak_change_spearman"]["rho"]:.3f}.',
        'These are descriptive associations. Subtracting baseline creates\nmathematical coupling; local wind direction is not propagation direction.'
    ])
    imagepage(pdf,'Vector geometry: interpretation limits','vector_geometry.png','Schematic only; the added vector is not an independently measured cold-pool propagation direction.')
    imagepage(pdf,'Six-panel composite: 310 selected events','composite_6panel_310.png',
        'Thin event traces; thick black mean; shading ±1 population SD. Left absolute; right X(t)−X(0).\nThe composite window remains −40..+120 min. Missing values are not interpolated.')
    imagepage(pdf,'Viewing zoom, not data exclusion','composite_6panel_310_zoom.png','All data remain in the means and standard deviations; only the displayed axis range is restricted.')
    textpage(pdf,'Speed versus gust and next decisions',[
        f'Paired eligible events: {perf["n_paired"]}. Median peak increase:\nspeed {perf["median_peak_speed_change"]:.3f} m/s; gust {perf["median_peak_gust_change"]:.3f} m/s.',
        'Gust-selected samples cannot establish that gust has higher detection accuracy.\nUse independent labels and the same thermal candidates for a fair comparison.',
        'Normalization: subtract each event onset value, then calculate ensemble mean/SD.\nUnits remain m/s; not division, percentage change, or z-score.',
        'Next meeting: confirm the averaging convention, assess QA artifacts,\nvalidate sensitivity against independent evidence, and investigate direction.'
    ])

validation={'status':'passed','presentation_only':True,'temperature_plot_range_minutes':[-60,60],
    'one_minute_points_in_context':len(raw),'original_five_minute_points_in_context':len(reference),
    'monotonic_centers_minutes':centers.tolist(),'monotonic_mean_source_support_minutes':[-7,17],
    'overlap_denominator':'original five-minute catalog, same category',
    'coldpool_original_count':int(cp20.n_5min),'coldpool_new_count':int(cp20.n_1min),'matched_at_20min':int(cp20.matched),
    'percent_original_retained_at_20min':float(cp20.percent_5min_matched),'pdf_pages':11,
    'detection_and_matching_not_recomputed':True}
(P/'revised_english_report_validation.json').write_text(json.dumps(validation,indent=2))
print(output)
print(json.dumps(validation,indent=2))
