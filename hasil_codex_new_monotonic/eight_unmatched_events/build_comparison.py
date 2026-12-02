"""Compare the eight unmatched original 5-minute cold pools using full-month context.

Reuses both archived detectors, verifies catalog onsets and mask calculations, and
inserts a table plus 16 diagnostic plots after page 4 of the revised English PDF.
Requires the project's requirements and Poppler pdfseparate/pdfunite binaries.
"""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import tempfile
import textwrap
import numpy as np
import pandas as pd
import netCDF4
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
sys.path.insert(0, str(RESULTS))
import coldpool_flexible as new
import reference_old_detector as old


def diagnostics(frame, resolution, masks):
    """Criterion quantities at candidate t, not at the future window endpoint."""
    t, u = frame.temperature, frame.gust
    k = lambda minutes: minutes // resolution
    before = t.shift(k(5))
    d20 = t.shift(-k(15)) - before
    d5 = t - before
    smooth = t.rolling(5, center=True).mean() if resolution == 1 else t
    points = pd.concat([smooth.shift(-k(c)) for c in [-5, 0, 5, 10, 15]], axis=1)
    increments = points.diff(axis=1).iloc[:, 1:]
    mono = points.notna().all(axis=1) & increments.le(0).all(axis=1)
    mean = u.rolling(k(120) + 1, center=True).mean()
    sd = u.rolling(k(120) + 1, center=True).std(ddof=0)
    anomaly = u - mean
    threshold2 = anomaly.rolling(k(1440), center=True).mean() + 3 * anomaly.rolling(k(1440), center=True).std(ddof=0)
    windows_a = pd.concat([anomaly.shift(-k(c)) for c in range(-20, 41, resolution)], axis=1)
    windows_u = pd.concat([u.shift(-k(c)) for c in range(-20, 41, resolution)], axis=1)
    maximum_a = windows_a.max(axis=1, skipna=False)
    maximum_u = windows_u.max(axis=1, skipna=True)
    # Archived rolling(...).construct(...).max(...).shift(-40 min) discards
    # the final 40 minutes even for skipna=True; do not invent partial windows.
    maximum_u.iloc[-k(40):] = np.nan
    threshold3 = mean.shift(k(80)) + 2 * sd.shift(k(80))
    eq2 = maximum_a.ge(threshold2)
    eq3 = maximum_a.isna() & maximum_u.ge(threshold3)
    thermal = d20.le(-2) & d5.le(-.5) & mono
    finite = pd.notna(masks[0].values)
    np.testing.assert_array_equal(thermal.to_numpy()[finite], masks[0].values[finite].astype(bool))
    np.testing.assert_array_equal(eq2.to_numpy(), masks[2].values)
    np.testing.assert_array_equal(eq3.to_numpy(), masks[3].values)
    return pd.DataFrame({
        'T20_C': d20, 'T5_C': d5, 'max_monotonic_increment_C': increments.max(axis=1, skipna=False),
        'drop20_pass': d20.le(-2), 'drop5_pass': d5.le(-.5), 'monotonic_pass': mono,
        'thermal_pass': thermal, 'thermal_mask_missing': ~finite,
        'max_anomaly_ms': maximum_a, 'eq2_threshold_ms': threshold2,
        'max_gust_window_ms': maximum_u, 'eq3_threshold_ms': threshold3,
        'eq2_pass': eq2, 'eq3_pass': eq3, 'wind_pass': eq2 | eq3,
    }, index=frame.index)


def weather(path, resolution, index):
    with netCDF4.Dataset(path) as ds:
        source_index = pd.to_datetime(new.read_time(ds[f'time_{resolution}min']), unit='s')
        return pd.DataFrame({
            label: np.ma.filled(ds[f'{variable}_{resolution}min'][:].astype(float), np.nan)
            for label, variable in [('dew_C', 'dew_point_temperature'), ('speed_ms', 'wind_speed'),
                                    ('direction_deg', 'wind_from_direction'), ('RH_percent', 'relative_humidity'),
                                    ('rain_rate_mm_s', 'rainfall_rate')]
        }, index=source_index).reindex(index)


COLORS = {'coldpool': 'black', 'temperature_only': 'royalblue', 'wind_only': 'darkorange'}
LABELS = {'coldpool': 'Cold pool', 'temperature_only': 'Temperature only', 'wind_only': 'Wind only'}


def make_plot(case, resolution, frame, diag, met, catalog, limits):
    anchor = case.t0
    grid = pd.date_range(anchor - pd.Timedelta('2h'), anchor + pd.Timedelta('2h'), freq=f'{resolution}min')
    f, d, w = frame.reindex(grid), diag.reindex(grid), met.reindex(grid)
    x = (grid - anchor).total_seconds() / 60
    title = 'Original 5-minute detector' if resolution == 5 else 'New 1-minute detector: five centered means'
    fig, axes = plt.subplots(5, 1, figsize=(13.8, 9), sharex=True, gridspec_kw={'height_ratios': [1.15, 1.2, 1, 1, 1.2]})
    fig.subplots_adjust(left=.075, right=.91, top=.885, bottom=.145, hspace=.35)
    fig.suptitle(f'Case {case.case_id}: {case.station_id} | {anchor:%Y-%m-%d %H:%M} UTC\n{title}', fontsize=12, weight='bold', y=.995)
    fig.text(.075, .903, 'Same reference onset and axis limits in both versions. Dotted gray = original 5-min onset; green bands = monotonicity passes.', fontsize=9)
    at_zero = diag.loc[anchor]
    status = lambda value: 'PASS' if bool(value) else 'FAIL'
    fig.text(.075, .925, f'At reference t=0: 20-min drop {at_zero.T20_C:.2f}°C [{status(at_zero.drop20_pass)}]; '
             f'5-min drop {at_zero.T5_C:.2f}°C [{status(at_zero.drop5_pass)}]; '
             f'monotonicity [{status(at_zero.monotonic_pass)}]; wind [{status(at_zero.wind_pass)}]', fontsize=9)
    a = axes[0]
    a.plot(x, f.temperature, color='blue', lw=1.5, label='Temperature')
    a.plot(x, w.dew_C, color='red', lw=1, label='Dew point')
    a.fill_between(x, 0, 1, where=d.monotonic_pass.fillna(False).astype(bool), transform=a.get_xaxis_transform(), step='mid', color='limegreen', alpha=.15)
    a.set(ylabel='Temperature (°C)', ylim=limits['temperature'])
    a.legend(loc='upper right', fontsize=8, ncol=2)
    a = axes[1]
    a.plot(x, w.speed_ms, color='orange', lw=1.1, label='Wind speed')
    a.plot(x, f.gust, color='saddlebrown', lw=1, label='Gust: bin maximum of raw wind')
    a.plot(x, d.max_gust_window_ms, color='gray', lw=.9, ls=':', label='Max gust, t−20..t+40')
    a.plot(x, d.eq3_threshold_ms, color='darkorange', lw=1, ls='--', label='Eq. 3 threshold: mean + 2 SD at t−80')
    a.set(ylabel='Wind (m/s)', ylim=limits['wind'])
    rain = a.twinx()
    rain.plot(x, w.rain_rate_mm_s * 3600, color='green', lw=.8)
    rain.set(ylabel='Rain rate (mm/h)', ylim=limits['rain'])
    rain.tick_params(axis='y', colors='green'); rain.yaxis.label.set_color('green')
    a.legend(loc='upper right', fontsize=7, ncol=2)
    a = axes[2]
    # Direction is circular: break connections across the 0/360-degree seam.
    direction = w.direction_deg.copy()
    direction.loc[direction.diff().abs() > 180] = np.nan
    a.plot(x, direction, color='purple', lw=.8, marker='.', ms=2)
    a.set(ylabel='Direction (°)', ylim=(0, 360), yticks=[0, 90, 180, 270, 360])
    rh = a.twinx(); rh.plot(x, w.RH_percent, color='darkturquoise', lw=1)
    rh.axhline(90, color='darkturquoise', ls='--', lw=.8)
    rh.set(ylabel='RH (%)', ylim=(0, 105)); rh.tick_params(axis='y', colors='darkturquoise')
    rh.yaxis.label.set_color('darkturquoise')
    a.text(.01, .92, 'Purple: wind direction | Cyan: RH; dashed 90% is context, not a detector criterion', transform=a.transAxes, fontsize=8, va='top')
    a = axes[3]
    a.plot(x, d.T20_C, color='blue', label='T(t+15) − T(t−5)')
    a.plot(x, d.T5_C, color='crimson', label='T(t) − T(t−5)')
    a.axhline(-2, color='blue', ls='--', lw=.8); a.axhline(-.5, color='crimson', ls='--', lw=.8)
    a.set(ylabel='Drop (°C)', ylim=limits['drop'])
    a.legend(loc='upper right', fontsize=8, ncol=2)
    a.text(.01, .05, 'Pass: blue ≤ −2°C; red ≤ −0.5°C; all four monotonic increments ≤ 0', transform=a.transAxes, fontsize=8)
    a = axes[4]
    a.plot(x, d.max_anomaly_ms, color='saddlebrown', label='Max wind anomaly, t−20..t+40')
    a.plot(x, d.eq2_threshold_ms, color='darkorange', ls='--', label='Eq. 2: anomaly mean + 3 SD (24h)')
    a.set(ylabel='Anomaly (m/s)', ylim=limits['anomaly'], xlabel='Minutes relative to original 5-minute onset (UTC reference above)')
    a.legend(loc='upper right', fontsize=8, ncol=2)
    for flag, color, height in [('thermal_pass', 'royalblue', .02), ('eq2_pass', 'orange', .08), ('eq3_pass', 'magenta', .14)]:
        passing = d[flag].fillna(False).astype(bool).to_numpy()
        a.plot(x[passing], np.full(passing.sum(), height), '|', color=color, ms=5, transform=a.get_xaxis_transform())
    events = catalog.loc[catalog.station_id.eq(case.station_id) & catalog.t0.between(grid[0], grid[-1])]
    for ax in axes:
        ax.axvline(0, color='gray', ls=':', lw=1)
        ax.set(xlim=(-120, 120), xticks=np.arange(-120, 121, 30)); ax.grid(alpha=.17)
        for e in events.itertuples():
            ax.axvline((e.t0-anchor).total_seconds()/60, color=COLORS[e.cp_type], ls='--', lw=1.25, alpha=.8)
    legend = [Line2D([0], [0], color=c, ls='--', label=LABELS[k] + ' onset') for k, c in COLORS.items()]
    fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(.5, .055), ncol=3, fontsize=9)
    fig.text(.075, .018, 'Bottom ticks: blue = thermal pass; orange = Eq. 2 pass; magenta = conditional Eq. 3 pass. Eq. 3 applies only when max anomaly is missing.\nCatalog events require overlap of grouped thermal/wind episodes (gap ≤20 min); onset need not itself pass both. Missing data are not interpolated.', fontsize=8)
    for ax in axes: assert ax.get_xlim() == (-120., 120.)
    return fig, pd.concat([f, w, d], axis=1).assign(time_UTC=grid, relative_minute=x, resolution_minutes=resolution, case_id=case.case_id)


def bounds(series, bottom_zero=False):
    values = np.concatenate([np.asarray(s, dtype=float) for s in series])
    values = values[np.isfinite(values)]
    if not len(values): return (0, 1)
    lo, hi = values.min(), values.max()
    pad = max((hi-lo)*.15, .3)
    return (0 if bottom_zero else lo-pad, max(hi+pad, .5))


def run(root):
    (HERE/'plots').mkdir(exist_ok=True, parents=True)
    cats = {r: pd.read_csv(RESULTS/f'catalogs/{r}min/all_events.csv', parse_dates=['t0']) for r in [1, 5]}
    matches = pd.read_csv(RESULTS/'overlap_same_category_20min.csv', parse_dates=['t0_5min'])
    cp_pairs = matches.loc[matches.category_5min.eq('coldpool')]
    keys = set(zip(cp_pairs.station_id, cp_pairs.t0_5min))
    all5 = cats[5].loc[cats[5].cp_type.eq('coldpool')]
    cases = all5.loc[[(e.station_id, e.t0) not in keys for e in all5.itertuples()]].copy().sort_values('t0')
    cases['case_id'] = np.arange(1, 9)
    assert len(all5) == 197 and len(cp_pairs) == 189 and len(cases) == 8
    plots = []; records = []; windows = []; verified = []
    for case in cases.itertuples():
        start = case.t0.replace(day=1, hour=0, minute=0); end = start + pd.offsets.MonthBegin(1)
        path = root/case.station_id/f'{case.station_id.lower()}_AWS_Level2monthly_{case.t0:%Y%m}.nc'
        data = {}; thermal_groups = {}
        for resolution, detector in [(5, old), (1, new)]:
            timing = detector.Timing(resolution)
            frame = detector.load_month(path, start, end, timing)
            events, _, masks = detector.classify_frame(frame, timing, 'legacy')
            expected = cats[resolution].loc[cats[resolution].station_id.eq(case.station_id) & cats[resolution].t0.between(start, end, inclusive='left')]
            for category, onsets in zip(['coldpool', 'temperature_only', 'wind_only'], events):
                assert set(pd.to_datetime(onsets)) == set(expected.loc[expected.cp_type.eq(category), 't0']), (case.case_id, resolution, category)
            diag = diagnostics(frame, resolution, masks)
            met = weather(path, resolution, frame.index)
            data[resolution] = (frame, diag, met)
            thermal_groups[resolution] = detector.event_groups(masks[0], timing, 'legacy')
            verified.append({'case_id': case.case_id, 'resolution': resolution, 'full_month_catalog_onsets_identical': True, 'independent_masks_identical': True})
        context = slice(case.t0-pd.Timedelta('2h'), case.t0+pd.Timedelta('2h'))
        limits = {
            'temperature': bounds([d[0].temperature.loc[context] for d in data.values()] + [d[2].dew_C.loc[context] for d in data.values()]),
            'wind': bounds([d[0].gust.loc[context] for d in data.values()] + [d[1].max_gust_window_ms.loc[context] for d in data.values()] + [d[1].eq3_threshold_ms.loc[context] for d in data.values()], True),
            'rain': bounds([d[2].rain_rate_mm_s.loc[context]*3600 for d in data.values()], True),
            'drop': bounds([d[1][c].loc[context] for d in data.values() for c in ['T20_C', 'T5_C']] + [np.array([-2, -.5])]),
            'anomaly': bounds([d[1][c].loc[context] for d in data.values() for c in ['max_anomaly_ms', 'eq2_threshold_ms']]),
        }
        near = cats[1].loc[cats[1].station_id.eq(case.station_id) & cats[1].t0.between(case.t0-pd.Timedelta('20min'), case.t0+pd.Timedelta('20min'))]
        nearby = '; '.join(f'{LABELS[e.cp_type]} {e.t0:%H:%M}' for e in near.itertuples()) or 'No catalog event within ±20 min'
        for resolution in [5, 1]:
            frame, diag, met = data[resolution]
            fig, window = make_plot(case, resolution, frame, diag, met, cats[resolution], limits)
            name = f'case_{case.case_id:02d}_{case.station_id}_{case.t0:%Y%m%d_%H%M}_{resolution}min.png'
            fig.savefig(HERE/'plots'/name, dpi=175); plt.close(fig)
            plots.append((case.case_id, resolution, name))
            windows.append(window)
            anchor_values = diag.loc[case.t0]
            row = {'case_id': case.case_id, 'station_id': case.station_id, 'original_onset_UTC': case.t0,
                   'original_onset_WIB': case.t0+pd.Timedelta('7h'), 'resolution_minutes': resolution,
                   'new_events_within20_UTC': nearby}
            row.update(anchor_values.to_dict())
            for g in thermal_groups[resolution]:
                group_start, group_end = frame.index[g]
                if group_start <= case.t0 <= group_end:
                    row.update(thermal_episode_covering_reference_start_UTC=group_start,
                               thermal_episode_covering_reference_end_UTC=group_end)
                    break
            cp_context = cats[resolution].loc[cats[resolution].station_id.eq(case.station_id) & cats[resolution].cp_type.eq('coldpool')].copy()
            cp_context['offset_min'] = (cp_context.t0-case.t0).dt.total_seconds()/60
            nearest = cp_context.loc[cp_context.offset_min.abs().idxmin()]
            row.update(nearest_coldpool_context_UTC=nearest.t0, nearest_coldpool_context_offset_minutes=nearest.offset_min)
            local = diag.loc[case.t0-pd.Timedelta('20min'):case.t0+pd.Timedelta('20min')]
            row['thermal_pass_anchors_within20'] = int(local.thermal_pass.sum())
            row['wind_pass_anchors_within20'] = int(local.wind_pass.sum())
            row['joint_pass_anchors_within20'] = int((local.thermal_pass & local.wind_pass).sum())
            records.append(row)
        print(f'Case {case.case_id}: {case.station_id} {case.t0} verified; both plots saved', flush=True)
    diagnostics_out = pd.DataFrame(records)
    diagnostics_out.to_csv(HERE/'anchor_diagnostics.csv', index=False)
    pd.concat(windows).to_csv(HERE/'plot_data_and_criterion_flags.csv', index=False)
    cases.to_csv(HERE/'eight_original_5min_events.csv', index=False)
    with PdfPages(HERE/'Eight_Unmatched_Events_Comparison_EN.pdf') as pdf:
        fig = plt.figure(figsize=(13.8, 9))
        fig.text(.045, .94, 'The 8 original 5-minute cold pools without a new 1-minute cold-pool match', fontsize=17, weight='bold')
        fig.text(.045, .89, 'Matching: same station, cold-pool category, one-to-one, onset separation ≤20 minutes. All times below are UTC.', fontsize=11)
        table = []
        for case in cases.itertuples():
            text = diagnostics_out.loc[(diagnostics_out.case_id==case.case_id) & (diagnostics_out.resolution_minutes==1), 'new_events_within20_UTC'].iloc[0]
            table.append([str(case.case_id), case.station_id, f'{case.t0:%Y-%m-%d %H:%M}', '\n'.join(textwrap.wrap(text, 47))])
        ax = fig.add_axes([.045, .27, .91, .56]); ax.axis('off')
        tab = ax.table(cellText=table, colLabels=['Case', 'Station', 'Original 5-min onset UTC', 'New 1-min catalog events within ±20 min'], colWidths=[.055,.13,.255,.56], cellLoc='left', loc='center', bbox=[0,0,1,1])
        tab.auto_set_font_size(False); tab.set_fontsize(11)
        for (r,c),cell in tab.get_celld().items():
            cell.set_edgecolor('#d3d9df')
            if r==0: cell.set_facecolor('#dce9f2'); cell.set_text_props(weight='bold')
            elif r%2: cell.set_facecolor('#f5f8fa')
        fig.text(.045, .21, 'Next: two pages per case, original 5-minute first, new 1-minute second. Each plot spans −120 to +120 minutes.\nBoth versions share the original 5-minute onset reference and the same vertical scales.', fontsize=11, linespacing=1.5)
        fig.text(.045, .11, 'The sample’s meteorological variables are separated into panels for readability. Exact thermal and wind diagnostics are added.\nRH = 90% is shown only as context; it is not a criterion in these archived detectors.\nCriteria are recomputed from the full monthly series, not from the cropped four-hour display.', fontsize=10, linespacing=1.5)
        pdf.savefig(fig); plt.close(fig)
        fig = plt.figure(figsize=(13.8, 9))
        fig.text(.045, .94, 'Where the detections differ: exact tests versus episode timing', fontsize=18, weight='bold')
        explanations = [
            ('1 — BAMNET03, Jan 30', 'At the reference: initial drop is −0.36°C in 1-min data, failing ≤−0.5°C (5-min: −0.73°C).\nNo 1-min thermal pass within ±20 min. Wind passes; monotonicity passes at reference.'),
            ('2 — BAMNET02, Feb 20', 'Thermal tests pass at reference, but wind fails there. Thermal and wind episodes do not overlap.\nThe new catalog contains a temperature-only event at 07:15 UTC.'),
            ('3 — BAMNET04, Feb 22', 'Thermal tests pass at reference; wind fails at every candidate anchor within ±20 min.\nThe new temperature-only onset is 05:09 UTC, one minute earlier.'),
            ('4 — BAMNET02, Mar 12', 'Not a lost cold pool: all tests pass at 06:15 UTC in the new version. Its thermal episode starts\nat 05:52 and ends at 06:34. The catalog onset is −23 min, outside the ±20-min matching limit.'),
            ('5 — BAMNET01, Jun 17', 'At reference, the 1-min initial drop is −0.16°C and wind fails. Thermal onset shifts to 06:41.\nNo wind pass occurs within ±20 min; the new event is temperature-only.'),
            ('6 — BAMNET04, Jun 22', 'At reference, total drop is −1.98°C, failing ≤−2°C (5-min: −2.04°C); wind also fails.\nNew thermal onset 10:01 and wind onset 10:08 belong to non-overlapping grouped episodes.'),
            ('7 — BAMNET03, Dec 22', 'At reference, initial drop −0.21°C and mean-monotonicity fail; wind passes.\nNo thermal pass within ±20 min. A separate catalog cold-pool onset exists 55 min earlier (context only).'),
            ('8 — BAMNET02, Dec 22', 'Thermal tests pass at reference; no wind pass occurs within ±20 min.\nThe new catalog contains a temperature-only event at 08:10 UTC.'),
        ]
        for i,(label,explanation) in enumerate(explanations):
            y = .865-i*.097
            fig.text(.045, y, label, fontsize=11, weight='bold', va='top')
            fig.text(.265, y, explanation, fontsize=10, va='top', linespacing=1.35)
        fig.text(.045, .055, 'These are diagnostics of the archived algorithms, not independent validation of physical cold pools.\nA failed test at the original onset does not imply failure at all nearby times. See candidate curves and episode/catalog timing.', fontsize=10)
        pdf.savefig(fig); plt.close(fig)
        for _, _, name in plots:
            fig = plt.figure(figsize=(13.8, 9)); ax=fig.add_axes([0,0,1,1]); ax.imshow(plt.imread(HERE/'plots'/name)); ax.axis('off')
            pdf.savefig(fig); plt.close(fig)
    # Preserve the original report pages exactly; insert immediately after overlap page 4.
    output = RESULTS/'Meeting_New_Monotonic_EN_8Events.pdf'
    with tempfile.TemporaryDirectory(prefix='bamnet_pdf_') as tmp:
        pattern = str(Path(tmp)/'page-%02d.pdf')
        subprocess.run(['pdfseparate', str(RESULTS/'Meeting_New_Monotonic_EN_Revised.pdf'), pattern], check=True)
        pages = sorted(Path(tmp).glob('page-*.pdf'))
        assert len(pages) == 11
        subprocess.run(['pdfunite', *map(str,pages[:4]), str(HERE/'Eight_Unmatched_Events_Comparison_EN.pdf'), *map(str,pages[4:]), str(output)], check=True)
    validation = {'status': 'passed', 'cases': 8, 'plots': 16, 'display_minutes': [-120, 120],
                  'reference': 'original five-minute onset, UTC', 'pdf_pages': 29,
                  'insert_after_original_page': 4, 'original_detection_catalogs_unchanged': True,
                  'full_month_recomputations': verified}
    (HERE/'validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    print(output, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=Path('/workspace/NewJournal'))
    run(parser.parse_args().data_root)
