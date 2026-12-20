# Makale 91 · TH-kubit

**İradesizlik anlık fizik yasası oluşturabilir mi?**  
İlk yasanın bağlayıcılığı ve yaratıcı irade

**Can a law of physics arise in an instant without agency?**  
The binding force of the first law and creative agency

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series  
21 Aralık 2026 · Sürüm 1.0 · Yayımlandı  
21 December 2026 · Version 1.0 · Published  
DOI [10.5281/zenodo.25461113](https://doi.org/10.5281/zenodo.25461113)

## Sonuç bölümündeki güncelleme / Conclusion update

Bölüm 20.2, s. 20 (yayımlanan dizgi). Tablo 11, eşit ağırlıkla hazırlanan karşıt yönler için koşullu ve birleşik olasılıkları karşılaştırır. Denklem (34), yön hakkında ek bilgi taşımayan rastgele bir işlemin ayrımı artıramayacağını gösterir. Yönü belirleme ile bir yasaya fiziksel geçerlilik verme arasındaki fark 20.3 içinde tartışılır.

Section 20.2, p. 19 (published typesetting). Table 11 compares conditional and pooled outcome probabilities for equally weighted rotations. Equation (34) bounds the contrast after randomized reporting without side information. The extended th_kubit/check.py verifies 218,163 axis, time and reporting rule combinations. Section 20.3 discusses the limits of the inference.

Müzikli ön izlemeler / Musical previews (Zenodo kaydında ayrı dosyalar / separate files in the Zenodo record)

- video/Makale_91_Anlik_Yasa_TR.mp4
- video/Paper_91_A_Law_in_an_Instant_EN.mp4

## Okuma sırası

Her iki metinde 19. bölüm Curie ilkesinin uygulamasını ve TH-kubit önermesini, 20. bölüm sonuçları ve görüşe yöneltilen temel itirazı içerir. TH-000 ana hipotezdir. TH-kubit, iki hazırlamanın tek kopya ve sabit sonuç etiketleriyle hangi koşullarda ayırt edilebildiğini belirtir.

Kübit sınamaları kuramsaldır. Anlık ve kademeli açılış için en iyi ölçüm sürenin üçte birinde, karşıt dönüşler için yarı yoldadır. Videolar ikinci örneği ve ayrı bir bellek görevini gösterir. Simetri ilkesi ve rastgele erişim kodu literatürden alınmıştır. Özgünlük ifadesi, ele alınan soruların birlikte incelenmesiyle sınırlıdır. Bir yaratıcıya olasılık atanmadı.

- papers/ iki PDF metnini içerir.
- video/ her dil için 30 saniyelik, 1920 × 1080, 30 kare/saniye müzikli ön izlemeyi içerir. Seslendirme yoktur.
- source/ iki LaTeX gövdesini, vektör şekilleri ve bunları üreten betiği içerir. Yayımlanan dizgi için seri şablonu (hakani-dizi.tex), paper_TR.tex ve paper_EN.tex de buradadır.
- code/ hesapları, girdileri ve karşılaştırma için saklanan çıktıları içerir. original/ klasöründeki eski başlık ve tarih ön çalışmaya aittir. Paket kimliği için kökteki CITATION.txt geçerlidir.

## Scientific scope

Sections 19 and 20 give the application of Curie's principle, the TH-kubit proposition, objections and conclusions. TH-000 is the parent hypothesis. TH-kubit quantifies single-copy distinguishability under a restriction on fixed, individually labelled measurement effects. The videos show opposite rotations and a separate delayed memory task. The models neither determine the origin of physical law nor assign probabilities to a creator. No hardware experiment was performed.

## Denetim / Reproduction

Çalışma dizini arşivin köküdür. Run from the unpacked archive root.

    sha256sum -c SHA256SUMS

Place the two MP4 files from the Zenodo record under video/ before verifying, or add --ignore-missing.
    python3 -m pip install -r code/requirements.txt
    sh code/reproduce.sh

12 Python programs compare 27 regenerated outputs with stored files. The reproduction script uses temporary working files. The reference environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. A mismatch should be investigated first for package or numerical precision differences. The original pilot also has a separate checksum list relative to code/original/.

- logic/ checks the propositional implications without priors.
- qubit_onset/ compares instantaneous and continuous profiles at 601 times.
- symmetry/ enumerates relabellings and integrates the two signed Hamiltonians.
- th_kubit/ checks 323 effects at 601 times, five sensitivity values, finite-dimensional examples and the A/B onset pair. The 194,123 checks are calculations, not independent experiments.
- cosmos/ uses 18 populated bins from Tables 3 and 4 of Hurier et al., A&A 561 A143 (2014), https://doi.org/10.1051/0004-6361/201322632 . The first blind example in results.txt is synthetic. The fit to published bin summaries follows it. No sky maps were reprocessed.
- formation/ checks persistence with an explicit rule already supplied.
- original/, extension/ and boundary/ contain synthetic decisions, memory models and power calculations. The low-threshold and crossed tests are exploratory.
- ratios/ checks special constants and misclassification.

The published PDFs in papers/ use the series template; rebuild them from source/ with XeLaTeX (three passes each):

    cd source
    xelatex -no-shell-escape paper_TR.tex
    xelatex -no-shell-escape paper_EN.tex

The original review-copy layout can still be built with pdflatex; run each LaTeX command twice.

    cd source
    pdflatex -interaction=nonstopmode -halt-on-error H91_TR.tex
    pdflatex -interaction=nonstopmode -halt-on-error H91_TR.tex
    pdflatex -interaction=nonstopmode -halt-on-error H91_EN.tex
    pdflatex -interaction=nonstopmode -halt-on-error H91_EN.tex

Optional regeneration of the plots uses Python, ReportLab and DejaVu Sans. Run python3 source/figures.py from the root. The FONT_R and FONT_B environment variables can supply regular and bold TTF files with Turkish and Greek glyphs. The supplied PDF and film hashes refer to the enclosed copies. Metadata can change during rebuilding.

Text and figures: CC BY 4.0. Code: MIT License. See LICENSE.
