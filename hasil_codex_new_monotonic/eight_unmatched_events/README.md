# Eight unmatched original 5-minute cold pools

**Latest requested layout:** [21-page full English PDF](../Meeting_New_Monotonic_EN_Overlay_8Cases.pdf), with **one case per slide and two multi-axis overlay graphs**. [Paired images and interpretation](overlay_slides). The separated-variable plots below are preserved as the earlier version.

[Full English meeting report](../Meeting_New_Monotonic_EN_8Events.pdf) — 29 pages. The existing report is preserved, with the following additions immediately after its overlap graph:

- Page 5: the eight original 5-minute cold pools without a new 1-minute cold-pool match at the same station within ±20 minutes.
- Page 6: explanations of criterion and episode-timing differences.
- Pages 7–22: two plots per case, original 5-minute first and new 1-minute second. Each spans exactly **−120 to +120 minutes relative to the original 5-minute onset**, with identical vertical scales within each pair. All times are UTC; WIB = UTC + 7 hours.

[Comparison-only PDF](Eight_Unmatched_Events_Comparison_EN.pdf) contains just the 18 added pages. [Individual plots](plots) are provided as 16 PNGs.

## What the plots show

1. Temperature (blue), dew point (red), and green shading wherever the monotonicity criterion passes.
2. Wind speed (orange), gust (brown; maximum raw wind in the selected interval), the maximum gust in t−20..t+40, and the conditional Eq. 3 threshold. Rainfall is displayed as a **rate in mm/h**, converted from the supplied mm/s; it is not accumulated rainfall.
3. Wind direction (purple) and relative humidity (cyan). The 90% RH line is context only; it is not used by these archived detectors. Direction connections are broken at the circular 0°/360° seam rather than interpolated.
4. Actual raw-temperature differences at each candidate anchor: T(t+15)−T(t−5) and T(t)−T(t−5), with the −2°C and −0.5°C thresholds.
5. Maximum wind anomaly versus the Eq. 2 threshold. Colored bottom ticks indicate thermal, Eq. 2, and conditional Eq. 3 passes. Eq. 3 is considered **only when maximum anomaly is missing**; its threshold is the shifted two-hour mean plus **2 SD**, not the Eq. 2 threshold of anomaly mean plus **3 SD**.

Vertical dashed lines mark catalog event onsets: black cold pool, blue temperature-only, orange wind-only. The gray dotted line is the original reference onset, even if no event exists there in the new detector. Missing data are not filled.

## Important interpretation

“Unmatched within ±20 minutes” does not necessarily mean a cold pool disappeared. Case 4 (BAMNET02, March 12) has a new cold-pool onset at **05:52 UTC**, 23 minutes before the original **06:15 UTC**. Its grouped thermal episode runs from 05:52 to 06:34 and includes the original onset. Thus it falls outside the matching window even though the new detector passes the criteria there. The earlier onset in case 7 is provided as context only, without asserting physical event identity.

An event onset is the start of a grouped thermal episode; it need not itself pass both thermal and wind tests. The archived code groups qualifying anchors separated by no more than 20 minutes, then checks overlap of the grouped thermal/wind intervals. Passing a test at one time and having a catalog onset nearby are different questions.

## Reproduction and checks

```bash
python hasil_codex_new_monotonic/eight_unmatched_events/build_comparison.py --data-root /path/to/NewJournal
```

Use the parent folder's pinned Python requirements, plus Poppler's `pdfseparate` and `pdfunite` commands. The script uses `reference_old_detector.py` at 5-minute resolution and `coldpool_flexible.py` at 1-minute resolution, preserving legacy behavior and monthly processing. It recomputes **full months before cropping** so the 2-hour/24-hour reference windows are retained. It asserts that all three categories' recomputed monthly catalog onsets match the archived results, and independently checks thermal and both wind-equation flags against the detectors. Original catalogs and previous PDFs are not overwritten.

- `eight_original_5min_events.csv`: the eight original catalog records.
- `anchor_diagnostics.csv`: 16 diagnostic rows, one per case and resolution; includes the nearby event labels, local pass counts, containing thermal episode, and nearest cold-pool onset as context.
- `plot_data_and_criterion_flags.csv`: all plotted source values and candidate flags (241 timestamps per 1-minute plot; 49 per 5-minute plot).
- `validation.json`: verification summary.

These are algorithm diagnostics, not independent meteorological validation.
