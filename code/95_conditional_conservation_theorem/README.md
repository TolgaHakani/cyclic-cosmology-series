# Makale 95 • Paper 95
## Altıncı Boyutta Sonsuz Çevrim Kararlılığı: Koşullu Korunum Teoremi
## Infinite-Cycle Stability in the Sixth Dimension: A Conditional Conservation Theorem

**TH-6th dimension oscillation** · Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series
Sürüm 1.0 / Version 1.0 · 22 Aralık 2026 / 22 December 2026 · DOI [10.5281/zenodo.25496342](https://doi.org/10.5281/zenodo.25496342)

### Türkçe

Teorem, altıncı mertebede kesilmiş indirgenmiş dört boyutlu model içindir. Bant dışı aktarım, yedinci ve üstü mertebeler ve kalan terimler sıfır alınmıştır. Yedinci mertebe adaylar eklendiğinde S ≤ 1e-9 bölgesinde ortak pozitif ağırlık kalmaz; bu, büyüme kanıtı değildir. Tam altı boyutlu sistemin sonsuz çevrim kararlılığı kanıtlanmamıştır.

### English

The theorem is for the reduced four-dimensional model truncated at sixth order. Out-of-band transfer, orders seven and above, and remainder terms are set to zero. When seventh-order candidates are added, no common positive weight remains for S ≤ 1e-9; this is not evidence of growth. Infinite-cycle stability of the full six-dimensional system is not established.

## İçerik / Contents

* `makale/` — LaTeX: `Makale95_TR.tex`, `Paper95_EN.tex`, seri şablonu / series template `hakani-dizi.tex` (XeLaTeX, iki geçiş / two passes).
* `hesap/expanded95.py` — altıncı mertebeye kadar 289562 net indisin taraması ve ağırlıklar / screen of the 289562 net indices through order six, and the weights. Çıktı / output: `expanded95.txt`, `expanded_S*.csv`.
* `hesap/obstruction.py` — 73 satır için tam sayı engeli / integer obstruction for the 73 rows. Çıktı / output: `obstruction.txt`.
* `hesap/order7.py` — 880685 yedinci mertebe indisle karşı sınama, tam sayı tanıkları / counter-check with the 880685 seventh-order indices, integer certificates. Çıktı / output: `order7.txt`, `order7_*.csv`.
* `hesap/H95_Grup_Denetimi/` — Floquet ve frekans kayması girdileri, ilk 16 adayla sınırlı ön hesap ve duyarlılık modeli / Floquet and frequency-shift inputs, the preliminary calculation restricted to the first 16 candidates, and the sensitivity model.
* `SHA256SUMS`

## Yeniden üretim / Reproduction

```sh
cd hesap
export OPENBLAS_NUM_THREADS=1
python expanded95.py
python obstruction.py
python order7.py
```

Python 3, numpy, scipy, sympy.

## Lisans / License

Makale metni / article text: CC BY 4.0. Yazılım / software: MIT. Bkz. / see `LICENSE`.

Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır. / Artificial intelligence tools were also used in preparing this paper.
