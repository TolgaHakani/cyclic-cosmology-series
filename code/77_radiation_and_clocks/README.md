# H77 · Tolga Hakani · DOI 10.5281/zenodo.25382668

## Türkçe

İki zar arasında iletilen darbelerin aralığı, ideal ışınım ve düşük enerji yaklaşımında incelenir. İki PDF aynı bilimsel metnin farklı dillerdeki sürümleridir. Hızlar aynı birimlerde karşılaştırılır. H, pozitif zarın genişleme hızıdır. H76’nın vakum eğriliği sıfır seçilmiştir. Aktif enerji aktarımı ve serbest kiplerin dinamik kararlılığı çözülmedi.

## English

The calculation concerns the change in pulse spacing between two branes in the low-energy regime with ideal radiation. Both PDFs present the same analysis. Rates are compared in common units. H is the positive-brane expansion rate. The vacuum curvature in Paper 76 is set to zero. Active energy transfer and dynamical stability of free modes remain open problems.

## Hesaplar / Calculations

Python 3.12. Test edilen sürümler requirements.txt dosyasındadır. Betikleri yazılabilir bir kopyada çalıştırın. Python optimizasyonunu kapalı tutun.

The dependencies used are listed in requirements.txt. Work on a writable copy with assertions enabled. Run in the code directory.

    python -m pip install -r requirements.txt
    python denetim77.py > first_check.txt
    python olcek77.py > scales_check.txt
    python cv77.py > appendix_check.txt
    python sekil77.py

- denetim77.py — Ricci bileşenleri, profil ve ışın takibi / Ricci components, profile and ray propagation. Compare with sonuc77.txt.
- olcek77.py — Israel işaretleri, kapalı biçim, üçüncü mertebe, tensör özdeğerleri / junction signs, closed form, cubic term and tensor eigenvalues. Compare with olcek77.txt and olcek77.csv. This script regenerates the CSV.
- cv77.py — Ek A’da iki genişleme hızının karşılaştırması / Appendix A compares squared expansion rates under the stated assumptions. Compare with cv77.txt. The discrepancy with hep-th/0201041v2, Eq. (4.12), remains open. The test does not solve the full second-order perturbation system.
- sekil77.py — Türkçe ve İngilizce Şekil 1 / Figure 1 in Turkish and English, regenerated from olcek77.csv as olcek77.pdf and scale77.pdf.

CSV columns Qpi, Qbound and QT correspond to the three columns in Eq. (13). relative_cubic_pct is defined at H/k = 0.01. signal_ppm_eps01 is a numerical propagation test in the truncated metric. It does not predict fourth-order physics. Last digits may depend on library versions.

## Derleme / Typesetting

Kaynak arşivinde her dili iki kez derleyin. Her iki şekil kaynak arşivinde hazırdır.
The source archive includes both figure files. Use XeLaTeX with fontspec, unicode-math, Liberation Serif, Liberation Sans and Latin Modern Math. Run each command twice.

    xelatex -halt-on-error Makale77_TR_Baski.tex
    xelatex -halt-on-error Makale77_EN_Baski.tex

PDF’ler yeniden derlenince dosya özetleri değişebilir. SHA-256 listesini özgün teslim dosyalarıyla kullanın.
Recompilation can change the PDF bytes. Verify the original distributed files before regenerating any outputs.

## Ek A.4 · İki kaynak / Appendix A.4 · Two sources

Yeni baskı paketi, Makale 77’nin 11 sayfalık Türkçe ve İngilizce sürümlerini içerir. İlk 14 denklem ve A1–A3 korunmuştur. A4 ve A5 iki zarda ışınım bulunan ayrı bir denetimdir. Bu sınamada Hype’ın önerdiği üs değişikliği yalnız baskın terimlerde eşleşir. Dinamik kararlılık ve Cline–Vinet farkının nedeni açık araştırma konularıdır.

The 11-page versions retain Eqs. (1)–(14) and (A1)–(A3). Equations (A4)–(A5) test two radiation sources. The change of exponent proposed by Hype only matches the leading small-w terms. The origin of the Cline–Vinet discrepancy and dynamical stability remain open questions.

cv77.py first integrates the two-source gradient symbolically. It then solves a separate initial-value problem. In the script, Bbar corresponds to U, Pstar to V. The mixed coefficient is the value at (1,1) less the two values at (1,0) and (0,1). Unit inputs here only extract polynomial coefficients. They do not specify physical densities. The two-source branch uses a nonzero initial derivative when V is nonzero.
