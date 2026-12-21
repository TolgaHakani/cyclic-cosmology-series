# Makale 92 • Paper 92
## İlk fizik yasası, seçim ve amaç
### Bir seçim kaynağı hakkında ne söyler?
## The First Physical Law, Choice and Purpose
### What Does a Choice Reveal About Its Source?

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · TH-000
Sürüm 1.0 / Version 1.0 · 21 Aralık 2026 / 21 December 2026 · DOI [10.5281/zenodo.25467588](https://doi.org/10.5281/zenodo.25467588)

### Türkçe

Bu çalışma Makale 91’in tam değiş tokuş koşulunu kaldırır. Önceden var olan bir hazırlama farkı, değişmez ölçümle de okunabilir. İki hedefin kullanım sıklığı ve uygulanma biçimi değiştiğinde seçimlerden kaynağa ne kadar bilgi taşınabildiğini inceler. Yaratıcı irade veya yokluğu için olasılık hesaplanmaz. Veriler yapaydır.

- source dizininde kendi başına derlenebilen Türkçe ve İngilizce LaTeX metinleri yer alır. TeX Live, pdfLaTeX, Latin Modern, TikZ, amsmath, amssymb, titlesec, caption, hyperref, microtype ve booktabs kullanılır. Her dosyayı iki kez derleyin.
- Hesaplar için aşağıdaki komutu paket kökünde çalıştırın. Betik geçici kopyada çalışır ve 15 çıktıyı karşılaştırır. Sayısal kütüphaneler ve donanım değiştiğinde son basamaklar farklılaşabilir. Matematiksel denetimler ayrıca betiklerin içindedir.
- film dizini iki ayrı 30 saniyelik, 1920 × 1080, 30 kare/s Türkçe ve İngilizce özetin üretim kaynaklarını içerir. Müzik örneksiz sayı senteziyle üretilmiştir. Seslendirme yoktur. Kaynaklardan tekrar üretim isteğe bağlıdır.

### English

Paper 92 removes the exact exchange assumption of Paper 91. An invariant measurement may pick up a pre-existing preparation difference. We ask what can be inferred from choices if both goal frequencies and implementation may vary. The paper assigns no probability to creative agency or its absence. All data are synthetic.

- Two standalone LaTeX sources are included. Compile each twice with pdfLaTeX. The document uses Latin Modern, TikZ, amsmath, amssymb, titlesec, caption, hyperref, microtype and booktabs.
- Run the command below from the package root. The script works on a temporary copy and compares 15 outputs. Changes in numerical libraries and hardware can affect last digits. Mathematical checks are embedded in the scripts.
- The film directory includes scripts for both 30-second, 1920 × 1080, 30 fps subtitled motion graphics with original synthesized music and no voice-over. Rendering is optional.

### Reproduction / Yeniden üretim

Python 3.10+ with NumPy and SciPy. The reference numerical run used NumPy 2.3.5 and SciPy 1.17.0.

    sha256sum -c SHA256SUMS

Place the two MP4 files from the Zenodo record under video/ before verifying, or add --ignore-missing. The first line of code/teknik/denetim.txt records the local NumPy/SciPy versions; reproduce.sh compares the remaining lines.
    sh reproduce.sh
    pdflatex source/H92_TR.tex
    pdflatex source/H92_TR.tex
    pdflatex source/H92_EN.tex
    pdflatex source/H92_EN.tex

The published PDFs in papers/ use the series template. Rebuild them from source/ with XeLaTeX, three passes each:

    cd source
    xelatex -no-shell-escape paper_TR.tex
    xelatex -no-shell-escape paper_EN.tex

The optional video renderer requires a Bash shell, a C++17 compiler (g++), Python with pycairo, Pillow and NumPy, ffmpeg with libx264 and AAC, and the fonts DM Sans, DM Mono and Space Grotesk. The two rendered files are separate from the code-only archive. Fonts, build environment and encoders may change the binary digest.

    bash film/build.sh

### Script map / Betik dizini

| Section | Script under code/ | Result |
|---|---|---|
| 2–3 | teknik/ters.py | Finite extension counts, inverse formula, 5000 comparisons, ters.csv |
| 3, 6 | teknik/test.py | 20 SLSQP checks, 5000 state pairs, 218163 report channels, kor20.csv |
| 4–5 | secim/kaynak.py | 11^6 binary cases, 1331 sharp bounds, signed reversal and null control |
| 6 | secim/kopru.py | 5000 matrix pairs for the source identity |
| 6 | secim/kontrol92.py | Video example, 0.53 and 0.50 yield a 0.018 source gap for a 0.60 frequency gap |
| 7.1 | secim/gecis.py | 64 cases per condition and 8064 extra inputs |
| 7.1 | secim/dayaniklilik.py | Exact threshold intervals and allowable errors |
| 7.2 | secim/okur.py | Four reader configurations and independent seven-error check |

No external files, keys or observational datasets are needed for the numerical checks.

- papers/: published PDFs (series typesetting). video/: the two 30-second summaries (also separate files in the Zenodo record).

Text and figures: CC BY 4.0. Code: MIT License. See LICENSE.
