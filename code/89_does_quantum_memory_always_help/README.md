# Makale 89 · Paper 89

**Kuantum Belleği Her Zaman Üstünlük Sağlar mı? Üç hız yasasını ayırt etmede depolarizasyon eşiği**  
**Does Quantum Memory Always Give an Advantage? The depolarization threshold for distinguishing three velocity laws**

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 89 · v1.0 · 20 December 2026

[DOI 10.5281/zenodo.25453602](https://doi.org/10.5281/zenodo.25453602)

## Türkçe

Üç hız yasası eşit başlangıç olasılıklarıyla seçilir ve kaynak onları ayırt edebilir (T > 0). İki kayıt bloğu arasında sınırsız ileri yönlü klasik iletişime ve depolarizasyon kanalından tek bir kübit aktarımına izin verilir.

| Alıcının yetkisi | Klasik başarının aşıldığı bölge |
|---|---|
| 12\|34 blok modeli: alıcı kanal çıkışını ve üçüncü kaydı dördüncü gelene kadar saklayabilir. | p > p₀, p₀ ≈ 0,663467726073 |
| Alıcı üçüncü kayıttan sonra yalnız klasik bilgi tutar ve son kayıtta sabit X ölçer. | p > 2/3 |

Eşitlikte klasik karar her iki düzende de en iyi karardır. p₀, p + 1/√(1−p²) = 2 denkleminin [0,1) aralığındaki köküdür. Eşik üstündeki en iyi puan eğrisi ve son ölçümü uyarlayabilen sıralı alıcı açık bırakılmıştır. Bölüm 8 farklı önseller için iki örnek, Bölüm 9 kısmi bellek ve TH-000 ayrımını verir. Kozmolojik veri kullanılmamış, bir yaratıcıya olasılık atanmamıştır.

H89_TR.tex ve H89_EN.tex makale gövdeleridir; paper_TR.tex veya paper_EN.tex XeLaTeX ile iki kez derlenir. `code/` betikleri ve rasyonel köşe girdilerini, `results/` denetlenen yedi çıktıyı, `figures/` iki dildeki şekli içerir. CHECKS.md işlem sırasını ve yuvarlamayı açıklar. `code/paths.py` Makale 88'den değişmeden alınmıştır (https://doi.org/10.5281/zenodo.25451041, lisansı `code/LICENSE_paths.txt`).

## English

Three velocity laws are chosen with equal priors and the source distinguishes them (T > 0). Unlimited forward classical data and one use of a depolarizing qubit channel connect the first two records to the last two. In the 12|34 block model a gain over the classical decision is possible exactly for p > p₀ ≈ 0.663467726073, the root of p + 1/√(1−p²) = 2; if the receiver keeps only classical data after the third record and measures X on the fourth, the threshold is 2/3. Section 8 gives two unequal-prior examples requiring a noiseless four-dimensional message, and Section 9 separates partial memory from TH-000. No cosmological data are used and no probability is assigned to a creator.

## Yeniden üretim / Reproduction

Python 3.12 (tested with 3.12.16), NumPy 2.3.5 and Matplotlib 3.10.8. The scripts need no network access; the proof scripts certificate.py and seqproof.py use only the standard library.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sh reproduce.sh --figures

The second command reproduces the seven files in `results/` in a temporary directory and compares them byte for byte. The third also rebuilds the two figures; font and PDF libraries can change their bytes.

Text and figures: CC BY 4.0. Code: MIT License.
