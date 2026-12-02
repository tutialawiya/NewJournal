"""Remove the thermal-only/baseline and direction section before the composite."""
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'Meeting_New_Monotonic_EN_Overlay_8Cases.pdf'
OUTPUT = ROOT/'Meeting_New_Monotonic_EN_Composite_Focus.pdf'
REMOVED = [16, 17, 18]

def extract(path):
    return subprocess.check_output(['pdftotext', '-layout', str(path), '-'], text=True).split('\f')

if __name__ == '__main__':
    original = extract(SOURCE)
    assert len(original) == 22
    for page, title in zip(REMOVED, ['Thermal-only wind response and baseline', 'Direction and baseline results', 'Vector geometry: interpretation limits']):
        assert title in original[page-1]
    retained = [p for p in range(1, 22) if p not in REMOVED]
    with tempfile.TemporaryDirectory(prefix='bamnet_composite_') as temp:
        folder = Path(temp)
        subprocess.run(['pdfseparate', str(SOURCE), str(folder/'page-%02d.pdf')], check=True)
        subprocess.run(['pdfunite', *[str(folder/f'page-{p:02d}.pdf') for p in retained], str(OUTPUT)], check=True)
    revised = extract(OUTPUT)
    assert len(revised) == 19
    assert revised[:-1] == [original[p-1] for p in retained]
    assert 'Six-panel composite' in revised[15]
    print(f'{OUTPUT}: 18 pages; composite on page 16; retained pages unchanged.')
