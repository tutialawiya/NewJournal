# Paired overlay slides — latest requested layout

**Latest shortened meeting report:** [18-page English PDF](../../Meeting_New_Monotonic_EN_Composite_Focus.pdf). The thermal-only/baseline and direction section is removed; the composite begins on page 16. The eight paired case slides are unchanged. Reproduce with `../assemble_composite_focus.py`. The 21-page version below is preserved as the prior version.

[Full English meeting PDF](../../Meeting_New_Monotonic_EN_Overlay_8Cases.pdf) — **21 pages**.

- Page 5: table of the eight unmatched original 5-minute events, immediately after the overlap graph.
- Page 6: explanation of criterion and episode-timing differences.
- **Pages 7–14: one case per slide, two overlay graphs per slide.** Top: original 5-minute detection. Bottom: new 1-minute detection. All variables are drawn together within each graph, with six colored vertical axes, following the supplied example.
- Pages 15–21: the remaining original meeting-report pages, preserved.

[Comparison-only PDF](Comparison_Overlay_EN.pdf) contains the table, explanation, and eight case slides. The eight `*_paired_overlay.png` images each contain a complete case slide with both graphs. These replace the earlier separated-variable layout for presentation.

Every graph spans **−2 to +2 hours from the original 5-minute onset**. The horizontal labels are UTC clock times. Both graphs of a case use the same vertical scales for every variable. The reference onset is gray dotted; catalog onsets are black dashed for cold pools, blue dashed for temperature-only, and orange dashed for wind-only. Green shading shows monotonicity passes at candidate anchors.

## Accurate threshold interpretation

The detection results are unchanged. Temperature threshold curves are aligned to the time of the displayed temperature value: compare **T(s)** with **T(s−20)−2°C** and **T(s−5)−0.5°C**. The 20-minute comparison corresponds to the detector candidate **t=s−15 minutes**; the 5-minute comparison corresponds to **t=s**. Thus these visual threshold crossings and candidate-time shading are intentionally not the same time coordinate. The printed status below each graph reports the exact tests at the original candidate onset.

The wind axis contains speed, gust, maximum gust over t−20..t+40, maximum anomaly over that window, and both archived wind thresholds. Compare **maximum anomaly** to the **Eq. 2 anomaly threshold** (24-hour anomaly mean +3 SD). **Only when maximum anomaly is missing**, compare maximum gust with **Eq. 3** (two-hour gust mean +2 SD, shifted by 80 minutes). Blank curves indicate missing support, not a zero threshold. The Eq. 3 line is drawn for context even when its fallback condition is false.

Rainfall is a **rate in mm/h**, converted from the supplied mm/s, not accumulated rainfall. RH 90% is context only and is not a detection criterion. Direction connections are broken across 0°/360°. Missing observations are not interpolated.

The graphs reuse the full-month computations and validation in the parent folder; the four-hour display does not truncate the threshold reference windows. Original catalog SHA-256 hashes are checked unchanged. Case 4 remains detected at a new onset 23 minutes earlier, outside the ±20-minute matching limit.

Reproduce with the project Python requirements and Poppler tools:

```bash
python hasil_codex_new_monotonic/eight_unmatched_events/build_overlay_slides.py --data-root /path/to/NewJournal
```

`Table_and_8_Overlay_Cases_EN.pdf` is the intermediate table + eight case slides. `validation.json` records display ranges, graph counts, shared limits, and preserved catalog hashes.
