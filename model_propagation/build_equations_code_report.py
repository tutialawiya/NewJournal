"""Add bilingual equations and actual implementation excerpts to propagation PDFs.

Read-only with respect to all detection inputs, model code, and fitted results.
Requires project Python dependencies and Poppler pdfseparate/pdfunite.
"""
from pathlib import Path
import ast
import hashlib
import json
import subprocess
import tempfile
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from propagation import arrival_times, front_points

P = Path(__file__).resolve().parent
OUT = P/'equations_and_code'
OUT.mkdir(exist_ok=True)


def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def excerpt(filename, first, last):
    lines = (P/filename).read_text().splitlines()
    return [(i, lines[i-1]) for i in range(first, last+1)]


def function_excerpt(name):
    tree = ast.parse((P/'propagation.py').read_text())
    node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    return excerpt('propagation.py', node.lineno, node.end_lineno)


def page(title):
    fig = plt.figure(figsize=(11.7, 8.3))
    fig.text(.045, .94, title, fontsize=18, weight='bold')
    return fig


def body(fig, text, y, fontsize=11):
    wrapped = '\n'.join(textwrap.fill(line, width=110) if line else '' for line in text.split('\n'))
    fig.text(.055, y, wrapped, fontsize=fontsize, va='top', linespacing=1.35)
    return y - (.027 * (fontsize/11) * len(wrapped.splitlines())) - .025


def equation(fig, text, y, size=17):
    fig.text(.075, y, '$'+text+'$', fontsize=size, va='top')
    return y-.092


def code(fig, filename, lines, y, size=9):
    fig.text(.055, y, f'{filename} | lines {lines[0][0]}–{lines[-1][0]}', fontsize=10, color='#235c83', weight='bold', va='top')
    y -= .037
    rendered=[]
    for number,line in lines:
        parts=textwrap.wrap(line,width=112,replace_whitespace=False,drop_whitespace=False) or ['']
        rendered.extend([f'{number:3d} '+parts[0], *['    '+s for s in parts[1:]]])
    height=len(rendered)*size*1.23/(8.3*72)
    fig.text(.055,y,'\n'.join(rendered),fontsize=size,fontfamily='DejaVu Sans Mono',va='top',linespacing=1.23)
    assert y-height>.09, (filename, len(rendered), y-height)
    return y-height-.04


def finish(pdf,fig,en):
    fig.text(.045,.035,'Source excerpts are taken directly from the saved model; long lines wrap visually. Units: km, min, m/s.' if en else
             'Potongan kode diambil langsung dari model tersimpan; baris panjang dibungkus secara visual. Satuan: km, menit, m/s.',fontsize=8,color='#555555')
    pdf.savefig(fig);plt.close(fig)


def chapter(en):
    lang='EN' if en else 'ID'
    t=lambda english,indonesian: english if en else indonesian
    with PdfPages(OUT/f'Equations_and_Actual_Code_{lang}.pdf') as pdf:
        fig=page(t('Symbols, units, and the forward/inverse distinction','Simbol, satuan, dan perbedaan model maju/inversi'))
        y=body(fig,t('The model is horizontal and kinematic: constant growth speed, constant prescribed translation, and fixed ellipse orientation. It predicts a moving boundary, not atmospheric fluid dynamics.',
                     'Model ini horizontal dan kinematik: laju pertumbuhan konstan, adveksi yang ditentukan konstan, dan orientasi elips tetap. Yang dihitung adalah batas yang bergerak, bukan dinamika fluida atmosfer.'),.85)
        y=equation(fig,r'\mathbf{x}_0=(x_0,y_0),\quad \mathbf{x}_i=(x_i,y_i),\quad \tau=t-t_0\geq0',y)
        y=body(fig,t('x0: source at release; xi: station position (km). t0: effective release time; ti: observed station onset (minutes from a chosen reference). c: intrinsic growth speed (m/s); U=(u,v): prescribed background translation (m/s).',
                     'x0: asal saat mulai; xi: posisi stasiun (km). t0: waktu mulai efektif; ti: onset stasiun (menit dari waktu referensi). c: laju pertumbuhan intrinsik (m/s); U=(u,v): adveksi angin latar yang ditentukan (m/s).'),y)
        y=equation(fig,r'\bar{c}=0.06c,\qquad \bar{\mathbf{U}}=0.06\mathbf{U}\quad[\mathrm{km\ min}^{-1}]',y)
        y=body(fig,t('The factor 0.06 = 60/1000 converts m/s to km/min. rho (code: ratio) is major/minor semi-axis ratio, not radius. theta (code: angle) is degrees counterclockwise from east.',
                     'Faktor 0,06 = 60/1000 mengubah m/s menjadi km/menit. rho (di kode: ratio) adalah rasio semi-sumbu mayor/minor, bukan radius. theta (di kode: angle) dalam derajat berlawanan arah jarum jam dari timur.'),y)
        body(fig,t('Forward: choose source/model parameters, predict station arrival times. Inverse: use station arrival times and positions to estimate the source and selected parameters. c is not the measured local wind speed or gust.',
                   'Model maju: tentukan asal/parameter, lalu hitung waktu tiba di stasiun. Inversi: gunakan posisi dan waktu tiba stasiun untuk mencari asal serta parameter terpilih. c bukan wind speed atau gust lokal yang terukur.'),y)
        finish(pdf,fig,en)

        fig=page(t('Model 1 — expanding circle, zero background wind','Model 1 — lingkaran mengembang, tanpa angin latar'))
        y=equation(fig,r'\mathbf{C}(t)=\mathbf{x}_0,\quad R(t)=\bar{c}\tau,\quad \mathbf{U}=\mathbf{0},\quad\rho=1',.85)
        y=equation(fig,r'\|\mathbf{x}_i-\mathbf{x}_0\|=\bar{c}(t_i-t_0)',y)
        y=equation(fig,r'\widehat{t}_i=t_0+\frac{\sqrt{(x_i-x_0)^2+(y_i-y_0)^2}}{\bar{c}}',y)
        y=equation(fig,r'\mathbf{x}(\phi,t)=\mathbf{x}_0+\bar{c}\tau(\cos\phi,\sin\phi),\quad0\leq\phi\leq2\pi',y,16)
        y=body(fig,t('The center is stationary. The front grows equally in every direction. The travel time is distance divided by growth speed; adding t0 gives arrival time. Free parameters: x0, y0, t0, c (four); with c fixed, three remain.',
                     'Pusat tetap. Front membesar sama cepat ke segala arah. Lama perjalanan = jarak dibagi laju pertumbuhan; tambahkan t0 untuk memperoleh waktu tiba. Parameter bebas: x0, y0, t0, c (empat); jika c ditetapkan, tersisa tiga.'),y)
        body(fig,t('Implementation: the same arrival_times() and front_points() functions are called with wind=(0,0), ratio=1. The scenario selection is shown later; there is no separate hidden circle solver.',
                   'Implementasi: fungsi arrival_times() dan front_points() yang sama dipanggil dengan wind=(0,0), ratio=1. Pemilihan skenario ditampilkan di halaman kode; tidak ada solver lingkaran lain yang tersembunyi.'),y)
        finish(pdf,fig,en)

        fig=page(t('Model 2 — expanding circle with prescribed background wind','Model 2 — lingkaran mengembang dengan angin latar'))
        y=equation(fig,r'\mathbf{C}(t)=\mathbf{x}_0+\bar{\mathbf{U}}\tau,\qquad R(t)=\bar{c}\tau',.85)
        y=equation(fig,r'\mathbf{x}(\phi,t)=\mathbf{x}_0+\bar{\mathbf{U}}\tau+\bar{c}\tau(\cos\phi,\sin\phi)',y,16)
        y=equation(fig,r'\|\boldsymbol{\Delta}_i-\bar{\mathbf{U}}\tau_i\|^2=\bar{c}^2\tau_i^2,\quad\boldsymbol{\Delta}_i=\mathbf{x}_i-\mathbf{x}_0',y)
        y=equation(fig,r'(\|\bar{\mathbf{U}}\|^2-\bar{c}^2)\tau_i^2-2(\boldsymbol{\Delta}_i\cdot\bar{\mathbf{U}})\tau_i+\|\boldsymbol{\Delta}_i\|^2=0',y,16)
        y=body(fig,t('Solve this quadratic for the first nonnegative elapsed time, then arrival = t0 + elapsed. Wind translates the entire center; it does not change the circle into an ellipse. Downwind ground-relative advance is faster; upwind advance is slower.',
                     'Selesaikan persamaan kuadrat ini untuk lama perjalanan nonnegatif pertama, lalu waktu tiba = t0 + lama perjalanan. Angin menggeser seluruh pusat; lingkaran tetap lingkaran. Gerak terhadap tanah lebih cepat searah angin dan lebih lambat melawan angin.'),y)
        body(fig,t('U is prescribed, not fitted jointly here. Using pre-event surface wind as U is a proxy assumption. For a circle, c > |U| permits expansion toward every direction; the inverse code rejects fixed-speed supercritical cases.',
                   'U ditentukan, bukan ikut dicari pada studi ini. Memakai angin permukaan sebelum event sebagai U adalah asumsi proxy. Untuk lingkaran, c > |U| memungkinkan front mencapai semua arah; kode inversi menolak skenario fixed-speed yang superkritis.'),y)
        finish(pdf,fig,en)

        fig=page(t('Model 3 — expanding, advected ellipse','Model 3 — elips mengembang dan beradveksi'))
        y=equation(fig,r'a(t)=\bar{c}\sqrt{\rho}\,\tau,\quad b(t)=\frac{\bar{c}}{\sqrt{\rho}}\tau,\quad\frac{a}{b}=\rho\geq1',.85)
        y=equation(fig,r'\mathbf{x}(\phi,t)=\mathbf{x}_0+\bar{\mathbf{U}}\tau+R_\theta(a\cos\phi,b\sin\phi)',y,16)
        y=body(fig,t('R_theta rotates local ellipse coordinates counterclockwise by theta. Its inverse Q_theta rotates global displacements into the major/minor axes:',
                     'R_theta memutar koordinat lokal elips berlawanan arah jarum jam sebesar theta. Inversnya, Q_theta, memutar perpindahan global ke sumbu mayor/minor:'),y)
        y=equation(fig,r'Q_\theta(x,y)=(x\cos\theta+y\sin\theta,\;-x\sin\theta+y\cos\theta)',y,16)
        y=equation(fig,r'(z_{i1}/a)^2+(z_{i2}/b)^2=1,\quad\mathbf{z}_i=Q_\theta(\mathbf{x}_i-\mathbf{x}_0-\bar{\mathbf{U}}\tau_i)',y,16)
        y=body(fig,t('The semi-axis growth rates are c*sqrt(rho) and c/sqrt(rho): c is their geometric mean. Area = pi*(c_bar*tau)^2, equal to the circle at the same c and elapsed time. rho=1 returns the circle exactly, regardless of theta.',
                     'Laju pertumbuhan semi-sumbu adalah c*sqrt(rho) dan c/sqrt(rho): c adalah mean geometriknya. Luas = pi*(c_bar*tau)^2, sama dengan lingkaran pada c dan waktu yang sama. rho=1 tepat kembali menjadi lingkaran, berapa pun theta.'),y)
        body(fig,t('Real BAMNET fits fix rho=1.5 and orientation from the wind proxy (or network axis for weak wind). The synthetic nine-station test uses true rho=1.6, theta=30° and fits them. These are different experiments.',
                   'Fit BAMNET menetapkan rho=1,5 dan orientasi dari proxy angin (atau sumbu jaringan saat angin lemah). Uji sembilan stasiun simulasi memakai rho sejati=1,6, theta=30°, lalu ikut mencari keduanya. Ini dua eksperimen berbeda.'),y)
        finish(pdf,fig,en)

        fig=page(t('One arrival-time quadratic implements all three models','Satu persamaan kuadrat untuk waktu tiba ketiga model'))
        y=equation(fig,r'\boldsymbol{\alpha}=(\bar{c}\sqrt{\rho},\bar{c}/\sqrt{\rho}),\quad \mathbf{d}_i=Q_\theta\boldsymbol{\Delta}_i/\boldsymbol{\alpha},\quad\mathbf{v}=Q_\theta\bar{\mathbf{U}}/\boldsymbol{\alpha}',.85,15)
        y=body(fig,t('Division is component by component. d has units of minutes; v is dimensionless. The ellipse arrival condition becomes:',
                     'Pembagian dilakukan per komponen. d bersatuan menit; v tidak berdimensi. Kondisi kedatangan pada elips menjadi:'),y)
        y=equation(fig,r'\|\mathbf{d}_i-\mathbf{v}\tau_i\|^2=\tau_i^2\;\Longrightarrow\;A\tau_i^2+B_i\tau_i+C_i=0',y,16)
        y=equation(fig,r'A=\mathbf{v}\cdot\mathbf{v}-1,\quad B_i=-2\mathbf{d}_i\cdot\mathbf{v},\quad C_i=\mathbf{d}_i\cdot\mathbf{d}_i',y,16)
        y=equation(fig,r'\tau_i=\frac{2C_i}{-B_i+\sqrt{B_i^2-4AC_i}}\quad(A<0),\qquad\widehat{t}_i=t_0+\tau_i',y,17)
        y=body(fig,t('This algebraically equivalent positive root is the stable form used by the code. A source located exactly at the station has elapsed=0. For A>=0, the code checks the quadratic or linear roots and selects the first real nonnegative one; no reachable root gives NaN.',
                     'Akar positif yang ekuivalen ini adalah bentuk stabil yang dipakai kode. Jika asal tepat di stasiun, elapsed=0. Untuk A>=0, kode memeriksa akar kuadrat atau linear dan memilih akar nyata nonnegatif pertama; jika tidak ada, hasilnya NaN.'),y)
        body(fig,t('Code correspondence: axis = alpha; displacement = Q_theta*Delta; velocity = Q_theta*U_bar; d, v, A, B, C are the symbols above. The two rotation matrices are inverses: arrival_times transforms inward; front_points transforms outward.',
                   'Padanan kode: axis = alpha; displacement = Q_theta*Delta; velocity = Q_theta*U_bar; d, v, A, B, C sama dengan simbol di atas. Dua matriks rotasi saling invers: arrival_times menuju koordinat elips; front_points kembali ke koordinat global.'),y)
        finish(pdf,fig,en)

        fig=page(t('Actual code — generating the moving circle/ellipse boundary','Kode asli — membuat batas lingkaran/elips yang bergerak'))
        y=body(fig,t('This function draws all three shapes. It generates local ellipse points, rotates them, then adds the source and wind translation. elapsed < 0 returns no front.',
                     'Fungsi ini menggambar ketiga bentuk. Titik elips lokal dibuat, diputar, lalu ditambah posisi asal dan perpindahan angin. elapsed < 0 berarti belum ada front.'),.85)
        y=code(fig,'propagation.py',function_excerpt('front_points'),y,10)
        y=body(fig,t('The actual plotting loop below draws fronts at 25, 50, 75, 100, and 125 minutes after release. These are elapsed times, not station detection counts or fitting windows.',
                     'Loop gambar asli di bawah menggambar front pada 25, 50, 75, 100, dan 125 menit setelah mulai. Ini lama waktu propagasi, bukan jumlah deteksi atau jendela fitting.'),y)
        code(fig,'run_study.py',excerpt('run_study.py',139,142),y,9)
        finish(pdf,fig,en)

        fig=page(t('Actual code — predicting station arrival times','Kode asli — menghitung waktu kedatangan di stasiun'))
        y=body(fig,t('Full arrival_times() implementation, shared by all three models. This is the mathematical quadratic from the previous page, not a separate approximation.',
                     'Implementasi arrival_times() lengkap, dipakai bersama oleh ketiga model. Ini persamaan kuadrat dari halaman sebelumnya, bukan pendekatan lain.'),.85)
        code(fig,'propagation.py',function_excerpt('arrival_times'),y,9)
        finish(pdf,fig,en)

        fig=page(t('Inverse problem — infer an origin from point arrivals','Masalah inversi — mencari asal dari waktu tiba di titik stasiun'))
        y=equation(fig,r'\mathbf{p}^*=\underset{\mathbf{p}\in\mathcal{B}}{\arg\min}\;\sum_{i=1}^{N}[\widehat{t}_i(\mathbf{p})-t_i^{\mathrm{obs}}]^2',.85,17)
        y=equation(fig,r'\mathrm{RMSE}=\sqrt{\frac{1}{N}\sum_{i=1}^{N}[\widehat{t}_i-t_i^{\mathrm{obs}}]^2}\quad[\mathrm{min}]',y,17)
        y=body(fig,t('With c, U, ratio, and angle fixed, p=(x0,y0,t0). A free circle speed adds c (four unknowns). A free ellipse with prescribed U adds rho and theta (six unknowns). The fit is unweighted least squares, not a proof of a unique or true origin.',
                     'Jika c, U, ratio, dan angle ditetapkan, p=(x0,y0,t0). Kecepatan lingkaran yang ikut dicari menambah c (empat parameter). Elips bebas dengan U ditentukan menambah rho dan theta (enam parameter). Fit memakai least squares tanpa bobot; hasilnya bukan bukti asal unik atau benar.'),y)
        y=code(fig,'propagation.py',excerpt('propagation.py',61,68),y,10)
        body(fig,t('Residual = predicted minus observed arrival (minutes). Unreachable/invalid predictions receive a large numerical penalty. This is an optimizer safeguard, not a physical observation.',
                   'Residual = waktu tiba prediksi dikurangi observasi (menit). Prediksi tidak tercapai/tidak valid diberi penalti numerik besar. Ini pengaman optimasi, bukan pengamatan fisik.'),y)
        finish(pdf,fig,en)

        fig=page(t('Actual code — scenario selection and the optimizer','Kode asli — pemilihan skenario dan optimizer'))
        y=body(fig,t('The three real-data scenarios differ in prescribed wind and shape. The main speed is 5 m/s; 3 and 8 m/s are sensitivity scenarios. The extra theta+90° ellipse is an orientation check.',
                     'Tiga skenario data nyata berbeda pada angin dan bentuk yang ditetapkan. Kecepatan utama 5 m/s; 3 dan 8 m/s untuk sensitivitas. Elips tambahan theta+90° adalah uji orientasi.'),.85)
        y=code(fig,'run_study.py',excerpt('run_study.py',85,89),y,9)
        y=body(fig,t('Inside invert(), multiple starting guesses are optimized; the smallest RMSE solution is selected. Bounds are assumptions: x/y within ±100 km; start time up to 360 min before first onset; free c up to 30 m/s, rho 1–3, angle ±89.9°.',
                     'Di dalam invert(), beberapa tebakan awal dioptimalkan; solusi dengan RMSE terkecil dipilih. Batas merupakan asumsi: x/y ±100 km; mulai sampai 360 menit sebelum onset pertama; c bebas maksimal 30 m/s, rho 1–3, angle ±89,9°.'),y)
        y=code(fig,'propagation.py',excerpt('propagation.py',77,79),y,9)
        y=body(fig,t('Synthetic model settings (last Boolean: fit ellipse shape). These differ from the fixed-shape real-data scenarios above:',
                     'Pengaturan model simulasi (Boolean terakhir: ikut mencari bentuk elips). Ini berbeda dari skenario bentuk tetap untuk data nyata di atas:'),y)
        code(fig,'run_study.py',excerpt('run_study.py',113,115),y,8.5)
        finish(pdf,fig,en)

        fig=page(t('Worked example: what does the 25-minute front mean?','Contoh hitungan: apa arti garis front 25 menit?'))
        y=body(fig,t('Known synthetic source = (−12,−8) km; release t0=−60 min; c=6 m/s = 0.36 km/min. At elapsed=25 min (time coordinate −35), the circle radius is 9 km.',
                     'Asal simulasi diketahui = (−12,−8) km; mulai t0=−60 menit; c=6 m/s = 0,36 km/menit. Pada elapsed=25 menit (koordinat waktu −35), radius lingkaran = 9 km.'),.85)
        y=body(fig,t('With U=(2,1) m/s, the center shifts by (3,1.5) km to (−9,−6.5) km. With rho=1.6, the ellipse semi-axes are a=11.38 km and b=7.12 km; theta=30°. The blue curve is the modeled boundary after 25 minutes.',
                     'Dengan U=(2,1) m/s, pusat bergeser (3;1,5) km menjadi (−9;−6,5) km. Untuk rho=1,6, semi-sumbu elips a=11,38 km dan b=7,12 km; theta=30°. Kurva biru adalah batas model setelah 25 menit.'),y)
        ax=fig.add_axes([.045,.19,.91,.40]); ax.imshow(plt.imread(OUT/'Three_Models_25min.png'));ax.axis('off')
        body(fig,t('True origin = known synthetic input. Inverted origin = source estimated from arrivals (not an invented location). Their overlap here verifies recovery under exact synthetic assumptions. For BAMNET, there is no observed true-origin marker; estimates remain conditional.',
                   'True origin = asal yang diketahui dalam input simulasi. Inverted origin = asal hasil inversi dari waktu tiba (bukan lokasi yang dikarang). Keduanya berimpit karena uji simulasi eksak berhasil. Untuk BAMNET, titik asal sejati tidak diketahui; estimasi tetap bersyarat.'),.15,10)
        finish(pdf,fig,en)


def main():
    protected=[P/'propagation.py',P/'run_study.py',P/'inputs/coldpool_197_5min.csv',P/'tables/real_conditional_fits.csv',P/'tables/synthetic_recovery.csv']
    before={str(f.relative_to(P)):digest(f) for f in protected}
    recovery=pd.read_csv(P/'tables/synthetic_recovery.csv')
    fig,axes=plt.subplots(1,3,figsize=(12,3.4),sharex=True,sharey=True)
    specs=[('Circle, no wind',(0,0),1.,0.),('Circle + wind',(2,1),1.,0.),('Ellipse + wind',(2,1),1.6,30.)]
    for ax,(label,wind,ratio,angle),fit in zip(axes,specs,recovery.itertuples()):
        front=front_points([-12,-8],-60,-35,6,wind,ratio,angle)
        center=np.array([-12,-8])+np.array(wind)*.06*25
        ax.plot(front[:,0],front[:,1],color='blue',label='Front: 25 min after release')
        ax.scatter(-12,-8,c='red',marker='*',s=110,label='True synthetic origin')
        ax.scatter(fit.x,fit.y,c='blue',marker='x',s=55,label='Inverted origin')
        ax.scatter(*center,c='black',s=20,label='Center at 25 min')
        if np.linalg.norm(wind):ax.annotate('',xy=center,xytext=(-12,-8),arrowprops={'arrowstyle':'->','color':'green'})
        ax.set(title=label,aspect='equal',xlim=(-25,5),ylim=(-21,9),xlabel='East (km)');ax.grid(alpha=.2)
    axes[0].set_ylabel('North (km)');axes[0].legend(fontsize=6,loc='upper left')
    fig.tight_layout();fig.savefig(OUT/'Three_Models_25min.png',dpi=180);plt.close(fig)
    for en in [False,True]:
        lang='EN' if en else 'ID';chapter(en)
        source=P/f'Propagation_Meeting_{lang}.pdf';output=P/f'Propagation_Meeting_With_Equations_Code_{lang}.pdf'
        with tempfile.TemporaryDirectory(prefix='propagation_report_') as temp:
            folder=Path(temp)
            subprocess.run(['pdfseparate',str(source),str(folder/'original-%02d.pdf')],check=True)
            original=sorted(folder.glob('original-*.pdf'));assert len(original)==12
            subprocess.run(['pdfunite',*map(str,original[:2]),str(OUT/f'Equations_and_Actual_Code_{lang}.pdf'),*map(str,original[2:]),str(output)],check=True)
        print(output,flush=True)
    # Independent closed-form and front-condition checks using the existing model.
    sites=np.array([[0.,0.],[12.,4.],[-20.,15.]])
    np.testing.assert_allclose(arrival_times(sites,[-12,-8],-60,6),-60+np.linalg.norm(sites-[-12,-8],axis=1)/.36)
    for _,wind,ratio,angle in specs:
        tau=arrival_times(sites,[-12,-8],-60,6,wind,ratio,angle)+60
        a=np.deg2rad(angle);q=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
        z=(sites-[-12,-8]-np.array(wind)*.06*tau[:,None])@q.T
        np.testing.assert_allclose(np.sum((z/(.36*np.array([np.sqrt(ratio),1/np.sqrt(ratio)])*tau[:,None]))**2,axis=1),1.,atol=1e-9)
    assert before=={str(f.relative_to(P)):digest(f) for f in protected}
    report={'status':'passed','original_model_and_results_unchanged':before,'added_pages_per_language':10,'full_pdf_pages_per_language':22,
            'languages':['ID','EN'],'code_excerpts':'extracted directly from source with original line numbers',
            'code_functions':['front_points','arrival_times','invert: decode/residual/least_squares'],
            'closed_form_circle_and_three_model_front_conditions_verified':True,'input_coldpool_count':197}
    (OUT/'validation.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
