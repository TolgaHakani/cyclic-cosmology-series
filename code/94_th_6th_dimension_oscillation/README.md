# Makale 94 • Paper 94
## Boyutlara Geçişte Sonsuzluğun Sonlu Geometrisi — Konformal döngü bir sıkışmışlık mı?
## The Finite Geometry of Infinity in the Passage Between Dimensions — Is a Conformal Cycle a Confinement?

**TH-6th dimension oscillation** · Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series
Sürüm 1.0 / Version 1.0 · 21 Aralık 2026 / 21 December 2026 · DOI [10.5281/zenodo.25492084](https://doi.org/10.5281/zenodo.25492084)

### Türkçe

Hesaplar model içi sınamalardır. Boyut sayısı, iç uzunluk ölçeği veya ilk koşullar için gözlemsel bir değer çıkarılmadı. ζ=800 dalında 4999 açısal derecede eşiğin aşılmaması yalnız indirgenmiş dört boyutlu sistem için geçerlidir. Tam altı boyutlu sistemin sonsuz çevrim kararlılığı açık bir sorudur.

### English

All calculations are tests within the model. No observational value is derived for the number of dimensions, the inner length scale or the initial conditions. That no multiplier crosses the threshold in the 4999 angular degrees of the ζ=800 branch holds only for the reduced four-dimensional system. Stability of the full six-dimensional system over infinitely many cycles remains open.

## İçerik / Contents

* `makale/` — LaTeX kaynakları / LaTeX sources: `Makale94_TR.tex` + `H94_TR.tex`, `Paper94_EN.tex` + `H94_EN.tex`, seri şablonu / series template `hakani-dizi.tex`, şekiller / figures `*_TR.pdf`, `*_EN.pdf`. XeLaTeX ile iki geçiş / compile with XeLaTeX twice.
* `hesap/` — 27 Python hesap dosyası, 40 referans CSV tablosu, `requirements.txt`; İngilizce şekil betikleri / English figure scripts `*_EN.py`.
* `denetim/tekrar.txt` — hesapların yeniden yürütme karşılaştırma çıktısı / output of the reproduction comparison.
* Özet videolar / summary videos: `Makale_94_Ozet_TR.mp4`, `Paper_94_Summary_EN.mp4` (40 s, 1920×1080, H.264 + AAC). Dosyalar Zenodo kaydındadır / the files are in the Zenodo record: https://zenodo.org/records/25492084
* `SHA256SUMS` — bu klasördeki tüm dosyalar / all files in this folder.

## Yeniden üretim / Reproduction

Python 3.12, `hesap/requirements.txt` (numpy 2.3.5, scipy 1.17.0, sympy 1.14.0, matplotlib 3.10.8, reportlab 4.4.10).

```sh
cd hesap
python -m pip install -r requirements.txt
python -B yeniden.py
```

`yeniden.py` 18 hesap betiğini geçici bir dizinde yürütür ve 40 referans tabloyu karşılaştırır (math.isclose, bağıl 2e-7, mutlak 2e-9). Fiziksel sınıflandırma, çevrim matrisinin en büyük özdeğer modülünün 1 + 1e-7 değerini aşmasına dayanır. -O ve -OO seçeneklerini kullanmayın. Karşılaştırma fiziksel modelin doğruluğunu veya sonsuz çevrim kararlılığını kanıtlamaz.

`yeniden.py` runs the 18 calculation scripts in a temporary directory and compares the 40 reference tables (math.isclose, relative 2e-7, absolute 2e-9). The physical classification uses the largest eigenvalue modulus of the cycle matrix exceeding 1 + 1e-7. Do not use -O or -OO. The comparison does not prove the correctness of the physical model or stability over infinitely many cycles.

| Bölümler / Sections | Hesap / Calculation | Çıktı / Output |
|---|---|---|
| 1–6 | sinir, profil, kararlilik, ayrik | bicim.csv, bantlar.csv, ayrik.csv |
| 7–9 | geri, geri025, kesit6, kesit6025 | geri.csv, geri025.csv, kesit6.csv, kesit6025.csv |
| 10–16 | dinamik, kip, saat, hiz, sonda, denge | kip.csv, kipler.csv, saat.csv, hiz.csv, atis.csv, egrilik.csv |
| 17–20 | analitik, ozkuvvet | ozdonus.csv, ozagir.csv, oztarama.csv, ozyakinsama.csv |
| 21–23 | harmonik, yuksek | harmonik_sonuc.csv, harmonik_hata.csv |
| 24–29 | birlesik, dinamik_tarama, hizlitarama, yuksek | birlesik_noktalar.csv, esik.csv, yakinbant.csv, hizlitara_ozet.csv |

`hizlitara.csv` her dalda 2–5000 arasındaki tüm açısal dereceleri verir (14 997 satır) / lists all angular degrees 2–5000 for each of three branches (14,997 rows).

## Lisans / License

Makale metni ve şekiller / article text and figures: CC BY 4.0. Yazılım / software: MIT. Bkz. / see `LICENSE`.

Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır. / Artificial intelligence tools were also used in preparing this paper.
