"""Bilingual meeting revision using only original 5-min and centered-new 1-min.
Run analyze_revision.py first. Figures and tables are read from this folder.
"""
from pathlib import Path
import ast,json,textwrap,subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from analyze_revision import temperature, arccot_model, focus_ticks, save, OUT, P


def text(fig,content,y=.84,size=11):
    content='\n'.join(textwrap.fill(line,105) for line in content.split('\n'))
    fig.text(.055,y,content,fontsize=size,va='top',linespacing=1.4)
    return y-.028*len(content.splitlines())-.035

def base(title):
    fig=plt.figure(figsize=(11.7,8.3));fig.text(.045,.92,title,fontsize=17 if len(title)<87 else 15,weight='bold')
    return fig

def finish(pdf,fig,page_number):
    fig.text(.95,.025,str(page_number),ha='right',fontsize=8,color='gray');pdf.savefig(fig);plt.close(fig)

def imagepage(pdf,title,name,caption,page_number):
    fig=base(title);ax=fig.add_axes([.035,.15,.93,.73]);ax.imshow(plt.imread(OUT/'plots'/name));ax.axis('off')
    text(fig,caption,.105,9);finish(pdf,fig,page_number)

def table(fig,rows,columns,bbox=(.05,.23,.9,.59),size=9,widths=None):
    # Rasterize only the table to avoid PDF-backend graphics-state leakage into
    # subsequent figure text; headings and explanatory paragraphs remain native.
    tf=plt.figure(figsize=(11.7*bbox[2],8.3*bbox[3]),dpi=180)
    ta=tf.add_axes([0,0,1,1]);ta.axis('off')
    tab=ta.table(cellText=rows,colLabels=columns,cellLoc='left',bbox=[0,0,1,1],colWidths=widths)
    tab.auto_set_font_size(False);tab.set_fontsize(size)
    for (r,c),cell in tab.get_celld().items():
        cell.set_edgecolor('#d7dfe5')
        if r==0:cell.set_facecolor('#dceaf3');cell.set_text_props(weight='bold')
        elif r%2:cell.set_facecolor('#f4f7f9')
    tf.canvas.draw();pixels=np.asarray(tf.canvas.buffer_rgba()).copy();plt.close(tf)
    ax=fig.add_axes(bbox);ax.imshow(pixels,aspect='auto');ax.axis('off')

def code(fig,filename,lines,y,size=8.5):
    fig.text(.055,y,filename,fontsize=10,weight='bold',color='#235c83');y-=.035
    output=[]
    for number,line in lines:
        parts=textwrap.wrap(line,112,replace_whitespace=False,drop_whitespace=False) or ['']
        output.extend([f'{number:3d} '+parts[0],*['    '+v for v in parts[1:]]])
    fig.text(.055,y,'\n'.join(output),fontsize=size,fontfamily='DejaVu Sans Mono',va='top',linespacing=1.2)
    return y-len(output)*size*1.2/597.6-.04

def function_source(name):
    s=(P/'coldpool_flexible.py').read_text();node=next(n for n in ast.parse(s).body if isinstance(n,ast.FunctionDef) and n.name==name)
    return [(i,s.splitlines()[i-1]) for i in range(node.lineno,node.end_lineno+1)]

def main():
    summary=json.loads((OUT/'summary.json').read_text());fits=pd.read_csv(OUT/'arccot_pilot_parameters.csv')
    windows=pd.read_csv(OUT/'arccot_pilot_windows.csv',parse_dates=['anchor_UTC'])
    cases=pd.read_csv(P/'eight_unmatched_events/eight_original_5min_events.csv',parse_dates=['t0'])
    rawagg=pd.read_csv(OUT/'case4_raw_wind_aggregation.csv',parse_dates=['time_UTC'])
    ref=pd.Timestamp('2025-03-12 06:15')
    # Empirical alignment check: compare left/center/trailing 5-minute block means to stored 5-min.
    alignment=[]
    for e in windows.itertuples():
        source=temperature(e.station_id,e.anchor_UTC.strftime('%Y%m'),1)
        five=temperature(e.station_id,e.anchor_UTC.strftime('%Y%m'),5)
        stamps=pd.date_range(e.anchor_UTC-pd.Timedelta('120min'),e.anchor_UTC+pd.Timedelta('120min'),freq='5min')
        for label,offsets in [('left_0to4',range(0,5)),('centered_minus2to2',range(-2,3)),('trailing_minus4to0',range(-4,1))]:
            values=np.array([source.reindex(stamp+pd.to_timedelta(list(offsets),unit='min')).mean(skipna=False) for stamp in stamps])
            stored=five.reindex(stamps).to_numpy();valid=np.isfinite(values)&np.isfinite(stored)
            alignment.append(dict(pilot_id=e.pilot_id,alignment=label,n=int(valid.sum()),mae_C=float(np.mean(abs(values[valid]-stored[valid])))))
    alignment=pd.DataFrame(alignment);alignment.to_csv(OUT/'five_minute_timestamp_alignment_check.csv',index=False)
    with pd.ExcelWriter(OUT/'Meeting_Centered_Revision_Results.xlsx',engine='openpyxl',mode='a',if_sheet_exists='replace') as writer:
        alignment.to_excel(writer,sheet_name='TEMPERATURE_LABEL_ALIGNMENT',index=False)
    fig,axes=plt.subplots(2,1,figsize=(12,6.7),sharex=True)
    for r,color in [(1,'#2878b5'),(5,'darkorange')]:
        d=rawagg.loc[rawagg.resolution.eq(r)];x=(d.time_UTC-ref).dt.total_seconds()/60
        axes[0].plot(x,d.stored_speed_ms,color=color,lw=1,label=f'{r}-min stored speed')
        axes[0].plot(x,d.raw_maximum_ms,color=color,ls='--',lw=1,label=f'{r}-min raw maximum (gust)')
        axes[1].plot(x,d.stored_speed_ms-d.scalar_mean_raw_ms,color=color,label=f'{r}-min stored − raw scalar mean')
    axes[0].set(ylabel='Wind (m/s)',title='Case 4: stored mean wind speed versus maximum raw sample in each bin')
    axes[1].set(ylabel='Difference (m/s)',xlabel='Minutes from 06:15 UTC',title='Direct check of the averaging operation (not a claim from the label alone)')
    for ax in axes:ax.set_xlim(-60,60);focus_ticks(ax);ax.axvline(0,color='black',ls=':');ax.grid(alpha=.15);ax.legend(fontsize=8,ncol=2)
    fig.tight_layout();save(fig,'wind_mean_vs_maximum_check.png')
    overlap=pd.read_csv(P/'overlap_sensitivity.csv');overlap=overlap.loc[overlap['sample'].eq('QA_excluded')&overlap.category.eq('coldpool')]
    fig,ax=plt.subplots(figsize=(10,4.7));ax.plot(overlap.tolerance_minutes,100*overlap.matched/197,'o-',color='#235c83')
    for e in overlap.itertuples():ax.annotate(f'{e.matched}/197',(e.tolerance_minutes,100*e.matched/197),xytext=(0,9),textcoords='offset points',ha='center',fontsize=9)
    ax.set(xticks=[0,5,10,20,30],ylim=(0,107),xlabel='Allowed absolute onset difference (minutes)',ylabel='Original 5-min cold pools matched (%)',title='Denominator = 197 original 5-minute events');ax.grid(alpha=.15)
    fig.tight_layout();save(fig,'coldpool_overlap_only.png')
    for en in [True,False]:
        lang='EN' if en else 'ID';tr=lambda a,b:a if en else b;n=0
        output=OUT/f'Meeting_New_Monotonic_Centered_Revision_{lang}.pdf'
        with PdfPages(output) as pdf:
            def end(fig):
                nonlocal n;n+=1;finish(pdf,fig,n)
            def img(title,name,caption):
                nonlocal n;n+=1;imagepage(pdf,title,name,caption,n)
            fig=base(tr('Meeting revision — original 5-minute vs centered-new 1-minute','Revisi meeting — 5 menit original vs 1 menit baru centered'))
            y=text(fig,tr('Only TWO detection versions are compared: original 5-minute, 197 cold pools; new 1-minute with centered-mean monotonicity, 310 cold pools. The previous 1-minute catalog is omitted.',
                           'Hanya DUA versi deteksi yang dibandingkan: 5 menit original, 197 cold pool; 1 menit baru dengan monotonicity mean centered, 310 cold pool. Versi 1 menit sebelumnya tidak ditampilkan.'))
            y=text(fig,tr('Same-station, same-category, one-to-one matching within ±20 min: 189 pairs; 8 original 5-min onsets unmatched; 121 new 1-min onsets unmatched. Unmatched is not proof of a missing or additional physical cold pool.',
                           'Pencocokan satu-ke-satu pada stasiun/kategori sama, toleransi ±20 menit: 189 pasangan; 8 onset original tidak berpasangan; 121 onset baru tidak berpasangan. Ini bukan bukti event fisik hilang atau baru.'),y)
            y=text(fig,tr('Added: temperature spaghetti, a wider context plot, five pilot arccot fits (three series each), common-axis meteorological comparisons, raw wind aggregation checks, and a step-by-step case-4 audit.',
                           'Tambahan: spaghetti suhu, konteks waktu lebih panjang, fit arccot untuk lima profil (masing-masing tiga seri), perbandingan meteorologi pada sumbu sama, cek agregasi angin mentah, dan audit case 4 per langkah.'),y)
            text(fig,tr('Centered means are retained as instructed. Alternative consolidation is a labeled LOCAL experiment; neither annual detector nor the original catalogs has been changed. No propagation model is included.',
                        'Mean centered dipertahankan sesuai instruksi. Penggabungan alternatif adalah eksperimen LOKAL berlabel; detektor tahunan dan katalog asli tidak diubah. Tidak ada model propagasi di laporan ini.'),y);end(fig)

            fig=base(tr('Centered means: what is averaged, and what is tested?','Mean centered: apa yang dirata-rata dan apa yang diuji?'))
            y=text(fig,tr('For every 1-minute candidate t, the test uses five means at t−5, t, t+5, t+10, t+15. Each mean requires all five temperatures from its center−2 through center+2 minutes.',
                           'Untuk setiap kandidat t pada grid 1 menit, tes memakai lima mean pada t−5, t, t+5, t+10, t+15. Setiap mean memerlukan lima suhu lengkap dari pusat−2 sampai pusat+2 menit.'))
            fig.text(.07,y,r'$M(s)=\frac{1}{5}\sum_{j=-2}^{2}T(s+j),\quad M(s+5)-M(s)\leq0$',fontsize=19,va='top');y-=.12
            y=text(fig,tr('The four increments must all be nonpositive. Complete source blocks are −7..−3, −2..+2, +3..+7, +8..+12, +13..+17: 25 one-minute observations. The shading −7..+17 is source support, not a 24-minute raw-drop test.',
                           'Keempat selisih harus tidak positif. Blok sumber lengkap: −7..−3, −2..+2, +3..+7, +8..+12, +13..+17: 25 observasi 1 menit. Shading −7..+17 adalah dukungan data mean, bukan tes penurunan mentah selama 24 menit.'),y)
            y=text(fig,tr('Raw tests remain ΔT20=T(t+15)−T(t−5)≤−2°C and ΔT5=T(t)−T(t−5)≤−0.5°C. Wind Eq. (2), conditional Eq. (3), and archived grouping remain unchanged.',
                           'Tes mentah tetap ΔT20=T(t+15)−T(t−5)≤−2°C dan ΔT5=T(t)−T(t−5)≤−0,5°C. Eq. (2), Eq. (3) bersyarat, dan penggabungan katalog tetap.'),y)
            text(fig,tr('Focused plots: major ticks every 5 min, minor every 1 min; labels every 15 min to avoid crowding. A wider overview is retained for baseline, cooling tail, and recovery inspection.',
                        'Plot fokus: tick utama tiap 5 menit, minor tiap 1 menit; label tiap 15 menit agar terbaca. Overview lebih panjang dipakai untuk melihat baseline, ekor pendinginan, dan pemulihan.'),y);end(fig)

            img(tr('Single example — full centered mean through ±1 hour','Satu contoh — mean centered lengkap sepanjang ±1 jam'),'centered_example_1hour.png',tr('Purple is drawn at every 1-min timestamp. Diamonds mark only the five values used by the candidate test. Source support for those five means is shaded.', 'Ungu digambar pada setiap timestamp 1 menit. Wajik hanya menandai lima nilai yang diuji. Shading menunjukkan sumber data kelima mean.'))
            img(tr('Wider context: baseline, cooling, and recovery','Konteks lebih panjang: baseline, pendinginan, pemulihan'),'extended_temperature_context.png',tr('Baseline −90..−60 min is an operational choice, not a verified undisturbed air mass. The −120..+120 view reveals why a single ±1-hour plot can miss context.', 'Baseline −90..−60 menit adalah pilihan operasional, bukan bukti udara belum terganggu. Rentang ±120 menit memperlihatkan konteks yang dapat terlewat pada ±1 jam.'))
            img(tr('Temperature spaghetti: exactly the same 189 matched profiles','Spaghetti suhu: tepat 189 profil berpasangan yang sama'),'matched_temperature_spaghetti.png',tr('All columns use the original 5-min onset as t=0. Bottom: subtract each profile’s −90..−60 mean, requiring ≥80% baseline coverage. Thin individual traces, black mean, gray ±1 population SD; n(t) is shown. Missing values are not interpolated.', 'Semua kolom memakai onset original sebagai t=0. Bawah: kurangi mean −90..−60 tiap profil, cakupan baseline ≥80%. Garis tipis per event, hitam mean, abu ±1 SD populasi; n(t) ditampilkan. Tanpa interpolasi.'))
            img(tr('Full-catalog spaghetti: populations differ','Spaghetti seluruh katalog: populasinya berbeda'),'all_catalog_temperature_spaghetti.png',tr('197 versus 310 profiles, each aligned to its own catalog onset. This figure mixes selection and alignment effects; the matched figure on the previous page is the controlled comparison. Baseline anomaly retains °C.', '197 versus 310 profil, masing-masing pada onset katalognya. Gambar ini mencampur efek seleksi dan alignment; perbandingan pasangan pada halaman sebelumnya lebih terkontrol. Anomali baseline tetap bersatuan °C.'))

            fig=base(tr('Pilot analytical fit: decreasing arccotangent, four parameters','Fit analitik awal: arccotangent menurun, empat parameter'))
            fig.text(.065,.84,r'$T_{\rm fit}(t)=A+B\left[\frac{1}{2}-\frac{1}{\pi}\arctan\left(\frac{t-t_c}{s}\right)\right],\quad B>0,\ s>0$',fontsize=20,va='top')
            y=text(fig,tr('A: lower asymptote (°C); A+B: upper asymptote; B: asymptotic temperature drop (°C), not the detector’s ΔT20. tc: midpoint relative to the original onset (min); s: transition time scale (min). alpha=1/s has units min⁻¹; larger alpha means a faster transition.',
                           'A: asimtot bawah (°C); A+B: asimtot atas; B: amplitudo penurunan asimtotik (°C), bukan ΔT20 detektor. tc: titik tengah relatif onset original (menit); s: skala waktu transisi (menit). alpha=1/s bersatuan menit⁻¹; alpha lebih besar berarti transisi lebih cepat.'),.70)
            fig.text(.07,y,r'$g=(T-A)/B,\quad D_{90\to10}=2s\tan(0.4\pi)\simeq6.155s,\quad T(t_c)=A+B/2$',fontsize=17,va='top');y-=.105
            y=text(fig,tr('Fit only the decreasing branch. Shared primary window starts at −90 min and ends at the lowest complete centered value in +10..+90 min (earliest tie). Recovery is excluded. This is an exploratory, reproducible cutoff, not a universal physical onset rule.',
                           'Fit hanya cabang menurun. Jendela utama bersama dimulai −90 menit dan berakhir pada nilai centered lengkap terendah dalam +10..+90 menit (waktu pertama jika nilainya sama). Recovery dikeluarkan. Ini cutoff eksploratif yang dapat diulang, bukan aturan onset fisik universal.'),y)
            text(fig,tr('Only five selected profiles × three series are fitted (15 fits), not all events. Unweighted bounded least squares, four parameters, three starts. Fit-start sensitivity −120/−90/−60 gives 45 fits. Centered values are correlated; no formal confidence interval is claimed.',
                        'Hanya lima profil terpilih × tiga seri (15 fit), bukan semua event. Least squares berbatas tanpa bobot, empat parameter, tiga tebakan awal. Sensitivitas awal −120/−90/−60 menghasilkan 45 fit. Nilai centered berkorelasi; tidak diklaim interval kepercayaan formal.'),y);end(fig)
            img(tr('Start with one event: observations and analytical fits','Mulai satu event: observasi dan fit analitik'),'arccot_main_example.png',tr('Top: °C. Bottom: fitted-asymptote normalization (T−A)/B, not the spaghetti baseline anomaly. Colored dashed curves are fits; gray recovery is excluded. tc is a midpoint diagnostic, not automatically a better physical onset.', 'Atas: °C. Bawah: normalisasi asimtot hasil fit (T−A)/B, berbeda dari anomali baseline spaghetti. Garis putus berwarna adalah fit; recovery abu dikeluarkan. tc adalah diagnostik titik tengah, bukan otomatis onset fisik lebih baik.'))
            img(tr('Four additional pilots, including suspect/non-CP outcomes','Empat pilot tambahan, termasuk hasil yang bukan cold pool'),'arccot_four_additional_pilots.png',tr('Cases 2 and 6 are temperature-only in the new catalog; case 7 has no new onset within ±20 min. These are intentionally still fitted. Case 6 has an incompletely bracketed transition; a smooth fit is not proof of a cold pool.', 'Case 2 dan 6 temperature-only pada katalog baru; case 7 tidak punya onset baru dalam ±20 menit. Profil ini tetap diuji fit. Transisi case 6 tidak terkurung lengkap; fit halus bukan bukti cold pool.'))
            fig=base(tr('Pilot fit parameters — numerical results','Parameter fit awal — hasil numerik'))
            rows=[[e.pilot_id,e.series,f'{e.B_drop_C:.2f}',f'{e.midpoint_min:.2f}',f'{e.s_minutes:.2f}',f'{e.duration_90to10_min:.1f}',f'{e.rmse_C:.3f}','yes' if e.transition_bracketed else 'NO'] for e in fits.itertuples()]
            table(fig,rows,['Profile','Series','B °C','tc min','s min','D90–10','RMSE °C','Bracketed'],bbox=(.045,.20,.91,.65),size=8.2)
            text(fig,tr('Bracketed means model 90% and 10% times lie inside the fit window, rank=4, and no active bound. It does not prove observed asymptotes or model validity. Case 6 is flagged in all three series. All 15 fits avoid parameter bounds. Pilot time scales s span about 7–28 min; a universal duration is not established.',
                        'Bracketed: waktu 90% dan 10% model berada dalam jendela, rank=4, tanpa batas aktif. Bukan bukti asimtot teramati atau model valid. Case 6 ditandai pada ketiga seri. Semua 15 fit tidak menyentuh batas parameter. Skala s sekitar 7–28 menit; durasi universal belum dibuktikan.'),.14,9);end(fig)
            img(tr('Fit-window sensitivity: amplitude and timing are conditional','Sensitivitas jendela fit: amplitudo dan waktu bersyarat'),'arccot_window_sensitivity.png',tr('Main example only in this plot; all five profiles and 45 fits are in Excel/CSV. Endpoint stays fixed; only fit start changes. A fitted B is not a direct observed temperature difference when plateaus are not sampled.', 'Plot ini untuk contoh utama; lima profil dan 45 fit ada di Excel/CSV. Akhir jendela tetap; awal saja berubah. B bukan selisih suhu observasi langsung bila plateau tidak teramati.'))

            fig=base(tr('Timestamp alignment: original averages versus centered means','Alignment timestamp: rata-rata original versus mean centered'))
            pivot=alignment.pivot(index='pilot_id',columns='alignment',values='mae_C')
            rows=[[pid,*[f'{row[k]:.4f}' for k in ['left_0to4','centered_minus2to2','trailing_minus4to0']]] for pid,row in pivot.iterrows()]
            table(fig,rows,['Pilot','Left mean t..t+4 MAE °C','Centered t−2..t+2','Trailing t−4..t'],bbox=(.05,.43,.9,.37),size=10)
            y=text(fig,tr('Empirical check against the stored original 5-minute temperature labels, using complete 1-minute blocks in each four-hour pilot context. Small left-block error supports the left-labeled averaging interpretation in these samples; it is not a metadata guarantee for every file.',
                           'Pengecekan empiris terhadap label suhu 5 menit original, memakai blok 1 menit lengkap dalam konteks empat jam tiap pilot. Galat kecil mean blok kiri mendukung interpretasi rata-rata berlabel kiri pada sampel ini; bukan jaminan metadata seluruh file.'),.36)
            text(fig,tr('A roughly two-minute fit-midpoint offset between original 5-min and raw/centered 1-min is consistent with the averaging-label difference. The original data are not shifted; the new monotonic mean stays centered as requested.',
                        'Selisih titik tengah fit sekitar dua menit antara original 5 menit dan 1 menit raw/centered konsisten dengan perbedaan label rata-rata. Data original tidak digeser; mean monotonic baru tetap centered sesuai pilihan.'),y);end(fig)

            img(tr('Case 4 audit: actual intermediate outputs, not just catalog labels','Audit case 4: keluaran tiap langkah, bukan hanya label katalog'),'case4_intermediate_steps.png',tr('At 05:52 UTC both thermal and Eq. 2 already pass. The wind test uses t−20..t+40: for this anchor it includes 05:32–06:32. A weak instantaneous wind at 05:52 does not imply wind-criterion failure. Full-month data were used.', 'Pada 05:52 UTC suhu dan Eq. 2 sudah lolos. Tes angin memakai t−20..t+40: pada anchor ini mencakup 05:32–06:32. Angin sesaat lemah di 05:52 tidak berarti kriteria angin gagal. Perhitungan memakai sebulan penuh.'))
            fig=base(tr('Case 4 consolidation: why the onset becomes 05:52','Penggabungan case 4: mengapa onset menjadi 05:52'))
            rows=[['1','05:52–05:55','4','—','yes'],['2','06:14–06:16','3','19 min','yes'],['3','06:28–06:34','7','12 min','yes']]
            table(fig,rows,['Burst','Contiguous thermal anchors','n','Gap from last pass','All wind pass'],bbox=(.05,.56,.9,.27),size=10,widths=[.08,.32,.08,.27,.25])
            y=text(fig,tr('The archived rule joins runs when consecutive PASSING anchors are at most 20 min apart. It does not compare the starts of already-defined events. Thus 05:55→06:14 is 19 min, even though 05:52→06:14 is 22 min. The thermal group becomes 05:52–06:34; wind group is 03:08–07:23.',
                           'Aturan katalog menggabungkan anchor LOLOS berturutan bila jaraknya ≤20 menit. Yang dibandingkan bukan awal event yang sudah terbentuk. Jadi 05:55→06:14 =19 menit, walaupun 05:52→06:14 =22 menit. Grup suhu menjadi 05:52–06:34; grup angin 03:08–07:23.'),.50)
            y=text(fig,tr('Joining thermal AND wind first, then applying the same gap-chain rule STILL gives 05:52. An experimental alternative (contiguous joint runs, then a 20-min lockout from retained onset) keeps 05:52 AND 06:14. The latter would match 06:15, but may split one physical event; it is not adopted for the annual catalog.',
                           'Menggabungkan suhu DAN angin terlebih dahulu, lalu aturan gap-chain yang sama TETAP menghasilkan 05:52. Eksperimen alternatif (run joint kontigu, lalu lockout 20 menit dari onset tersimpan) mempertahankan 05:52 DAN 06:14. Yang kedua cocok dengan 06:15, tetapi bisa memecah satu event fisik; belum dipakai pada katalog tahunan.'),y)
            text(fig,tr('Conclusion: investigate grouping AND look-ahead semantics, not merely a missing wind signal. Increasing matching tolerance is a comparison choice, not an algorithm fix. Decide physically meaningful consolidation with the supervisor before replacing detections.',
                        'Kesimpulan: periksa grouping DAN makna look-ahead, bukan sekadar angin yang hilang. Memperbesar toleransi matching adalah pilihan perbandingan, bukan perbaikan algoritma. Sepakati konsolidasi fisik dengan dosen sebelum mengganti deteksi.'),y,10);end(fig)

            fig=base(tr('Code audit: the consolidation that actually runs','Audit kode: penggabungan yang benar-benar dijalankan'))
            y=code(fig,'coldpool_flexible.py — original event_groups()',function_source('event_groups'),.85,8.5)
            source=function_source('get_coldpool_event')
            # Show only the operative overlap and classification lines; full function is linked in README.
            first=next(i for i,(num,line) in enumerate(source) if 'start_T =' in line)
            y=code(fig,'coldpool_flexible.py — grouped-interval overlap',source[first:first+10],y,8.2)
            text(fig,tr('The local experiment is implemented in analyze_revision.py. Its output is case4_experimental_consolidation.csv. Candidate flags, group intervals, burst gaps and original onset checks are provided in Excel; no annual count is relabeled by the experiment.',
                        'Eksperimen lokal diimplementasikan dalam analyze_revision.py. Hasilnya case4_experimental_consolidation.csv. Flag kandidat, interval grup, gap antar-burst, dan cek onset ada di Excel; eksperimen tidak mengganti jumlah event tahunan.'),y,9);end(fig)
            img(tr('Why gust exceeds speed: verify the raw aggregation','Mengapa gust lebih tinggi: verifikasi agregasi data mentah'),'wind_mean_vs_maximum_check.png',tr('In this case: raw valid samples/bin are 59–60 (1 min), 295–300 (5 min). Stored speed agrees with scalar raw mean to MAE ≈0.0025/0.0024 m/s; maximum gust−stored mean reaches 3.09/3.21 m/s. These are different statistics, not different units.', 'Pada kasus ini: sampel valid/bin 59–60 (1 menit), 295–300 (5 menit). Speed tersimpan cocok dengan mean skalar raw, MAE ≈0,0025/0,0024 m/s; maksimum gust−mean 3,09/3,21 m/s. Statistiknya berbeda, bukan satuannya.'))
            img(tr('Overlap: retain the original-5-minute denominator','Overlap: pembagi tetap katalog original 5 menit'),'coldpool_overlap_only.png',tr('At ±20 min: 189/197 =95.9%, eight unmatched onsets. At ±30 min: 190/197 =96.4%; case 4 is then paired. This is onset matching, not independent physical event verification. Only two versions are shown.', 'Pada ±20 menit: 189/197 =95,9%, delapan onset tidak berpasangan. Pada ±30 menit: 190/197 =96,4%; case 4 berpasangan. Ini pencocokan onset, bukan verifikasi event fisik independen. Hanya dua versi ditampilkan.'))
            fig=base(tr('Eight unmatched original onsets: focused same-axis comparisons','Delapan onset original tak berpasangan: perbandingan sumbu sama'))
            labels=pd.read_csv(P/'eight_unmatched_events/anchor_diagnostics.csv')
            rows=[]
            for e in cases.itertuples():
                label=labels.loc[labels.case_id.eq(e.case_id)&labels.resolution_minutes.eq(1),'new_events_within20_UTC'].iloc[0]
                rows.append([str(e.case_id),e.station_id,f'{e.t0:%Y-%m-%d %H:%M}',str(label).replace('; ',';\n')])
            table(fig,rows,['Case','Station','Original onset UTC','New catalog within ±20 min'],bbox=(.045,.28,.91,.56),size=9,widths=[.06,.13,.25,.56])
            text(fig,tr('Each following slide compares the same parameter on the same axis: 1-min blue, 5-min orange; centered mean purple on temperature. Focus ±60 min; major ticks 5 min, minor ticks 1 min. Rain is a rate, direction is circular, and final-panel marks are candidate flags, not event onsets.',
                        'Slide berikut membandingkan parameter sama pada sumbu sama: 1 menit biru, 5 menit oranye; mean centered ungu pada suhu. Fokus ±60 menit; tick utama 5 menit, minor 1 menit. Hujan berupa laju, arah angin melingkar, dan tanda panel akhir adalah flag kandidat, bukan onset event.'),.20,10);end(fig)
            for e in cases.itertuples():
                img(tr(f'Case {e.case_id} — {e.station_id}, {e.t0:%d %b %Y %H:%M} UTC',f'Kasus {e.case_id} — {e.station_id}, {e.t0:%d %b %Y %H:%M} UTC'),f'case_{e.case_id:02d}_same_axis_comparison.png',tr('Same-axis, parameter-by-parameter comparison. Missing values are not interpolated; direction connections break at the 0°/360° seam. Candidate tests use the complete monthly reference, not this cropped display.', 'Perbandingan parameter pada sumbu sama. Data hilang tidak diinterpolasi; sambungan arah diputus pada batas 0°/360°. Tes kandidat memakai referensi sebulan penuh, bukan hanya tampilan ini.'))
        assert n==26,n
        print(output,flush=True)
    (OUT/'report_validation.json').write_text(json.dumps(dict(status='passed',pages_per_language=26,languages=['EN','ID'],centered_retained=True,
        detection_versions_shown=['original_5min','new_1min_centered'],fit_profiles=5,main_fit_rows=15,window_sensitivity_rows=45,annual_catalogs_unchanged=True),indent=2)+'\n')

if __name__=='__main__':main()
