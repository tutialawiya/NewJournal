"""Validate meeting artifacts, analytical fits, and preserved detection catalogs."""
from pathlib import Path
import hashlib,json,subprocess,xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from analyze_revision import arccot_model,fit_arccot,OUT,ROOT


def main():
    s=json.loads((OUT/'summary.json').read_text())
    for relative,expected in s['original_hashes'].items():
        assert hashlib.sha256((ROOT/relative).read_bytes()).hexdigest()==expected
    assert [s[k] for k in ['coldpools_5min','coldpools_1min_centered','matched_within20','unmatched_original5','unmatched_new1']]==[197,310,189,8,121]
    p=pd.read_csv(OUT/'arccot_pilot_parameters.csv');w=pd.read_csv(OUT/'arccot_window_sensitivity.csv')
    assert len(p)==15 and len(w)==45 and p.pilot_id.nunique()==5
    assert set(p.series)=={'raw1','centered','original5'}
    np.testing.assert_allclose(p.alpha_per_min,1/p.s_minutes)
    np.testing.assert_allclose(p.duration_90to10_min,2*p.s_minutes*np.tan(.4*np.pi))
    assert p.success.all() and not p.bound_active.any()
    assert (~p.loc[p.pilot_id.eq('CASE6'),'transition_bracketed']).all()
    # Known analytic duration and synthetic parameter recovery, independent of real fits.
    x=np.arange(-90,61,dtype=float);truth=[24,5,3,4]
    r=fit_arccot(x,arccot_model(x,*truth),-90,60)
    np.testing.assert_allclose([r['A_C'],r['B_drop_C'],r['midpoint_min'],r['s_minutes']],truth,atol=1e-4)
    width=2*truth[3]*np.tan(.4*np.pi)
    z=(arccot_model(np.array([truth[2]-width/2,truth[2]+width/2]),*truth)-truth[0])/truth[1]
    np.testing.assert_allclose(z,[.9,.1])
    bursts=pd.read_csv(OUT/'case4_contiguous_thermal_bursts.csv')
    assert list(bursts.n_anchors)==[4,3,7]
    assert list(bursts.gap_from_previous_last_anchor_min.dropna())==[19,12]
    assert bursts.all_wind_pass.all()
    d=pd.read_csv(OUT/'case4_candidate_steps.csv')
    early=d.loc[d.resolution.eq(1)&d.time_UTC.eq('2025-03-12 05:52:00')].iloc[0]
    assert early.thermal_pass and early.eq2_pass and not early.eq3_pass
    alt=pd.read_csv(OUT/'case4_experimental_consolidation.csv')
    assert set(alt.loc[alt.resolution.eq(1)&alt.method.eq('joint_first_gap_chain'),'onset_UTC'])=={'2025-03-12 05:52:00'}
    assert set(alt.loc[alt.resolution.eq(1)&alt.method.str.startswith('EXPERIMENT'),'onset_UTC'])=={'2025-03-12 05:52:00','2025-03-12 06:14:00'}
    align=pd.read_csv(OUT/'five_minute_timestamp_alignment_check.csv')
    assert (align.loc[align.alignment.eq('left_0to4'),'mae_C']<.01).all()
    raw=pd.read_csv(OUT/'case4_wind_aggregation_summary.csv')
    assert (raw.scalar_mean_vs_stored_mae_ms<.01).all()
    profiles=np.load(OUT/'matched_temperature_profiles.npz')
    assert profiles['raw1'].shape==(189,241) and profiles['centered'].shape==(189,241) and profiles['original5'].shape==(189,49)
    wb=load_workbook(OUT/'Meeting_Centered_Revision_Results.xlsx',read_only=True)
    assert wb['ARCCOT_15_FITS'].max_row==16 and wb['FIT_WINDOW_SENSITIVITY'].max_row==46
    assert wb['TEMPERATURE_LABEL_ALIGNMENT'].max_row==16;wb.close()
    pdf_checks={}
    for lang in ['EN','ID']:
        path=OUT/f'Meeting_New_Monotonic_Centered_Revision_{lang}.pdf'
        text=subprocess.check_output(['pdftotext','-layout',str(path),'-'],text=True)
        assert len(text.split('\f'))==27
        root=ET.fromstring(subprocess.check_output(['pdftotext','-bbox',str(path),'-']))
        ns={'x':'http://www.w3.org/1999/xhtml'}
        for page in root.findall('.//x:page',ns):
            width,height=float(page.attrib['width']),float(page.attrib['height'])
            for word in page.findall('x:word',ns):
                assert float(word.attrib['xMin'])>=-1 and float(word.attrib['yMin'])>=-1
                assert float(word.attrib['xMax'])<=width+1 and float(word.attrib['yMax'])<=height+1
        pdf_checks[lang]={'pages':26,'native_text_within_page':True}
    result={'status':'passed','catalog_and_detector_hashes_preserved':True,'counts_verified':True,
            'synthetic_arccot_recovery_and_90to10_duration_verified':True,'case4_actual_flags_and_three_bursts_verified':True,
            'joint_first_and_alternative_consolidation_outputs_verified':True,'matched_profile_arrays_verified':True,
            'raw_wind_and_temperature_label_alignment_checked':True,'workbook_row_counts_verified':True,
            'pdf_checks':pdf_checks,'pilot_profiles':5,'main_fits':15,'window_sensitivity_fits':45,
            'annual_detection_not_replaced':True}
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
