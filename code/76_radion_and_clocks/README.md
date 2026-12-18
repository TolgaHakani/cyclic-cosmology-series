# Makale 76 · Paper 76

**İki zarı bir arada tutan nedir?**  
**What holds two branes together?**

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026

DOI [10.5281/zenodo.25377268](https://doi.org/10.5281/zenodo.25377268)

## Atıf / Citation

T. Hakani (2026). İki zarı bir arada tutan nedir? Cyclic Cosmology Series, 76. https://doi.org/10.5281/zenodo.25377268

T. Hakani (2026). What holds two branes together? Cyclic Cosmology Series, 76. https://doi.org/10.5281/zenodo.25377268

## Hesapları yeniden üretme / Reproducing the calculations

Bu çalışma seçilen beş boyutlu bir vakum ailesini ve doğrusal kipleri inceler. Yeniden ısınmayı çözmez; H45 yalnız bir karşılaştırmadır. Komutları ayrı bir çalışma kopyasında çalıştırın. h76.py betiği scan76.csv ve sensitivity76.csv dosyalarını ve makaledeki Şekil 1'in iki dildeki PDF'ini (branches_TR.pdf, branches_EN.pdf) yeniden oluşturur. audit76.py bu iki CSV dosyasını okur ve bağımsız denetimleri yineler; hiçbir dosya yazmaz. Python denetimleri için optimizasyon kapalı olmalıdır.

This is a study of a constructed five-dimensional vacuum family and its linear modes. It does not solve reheating; H45 is a benchmark only. Run the commands in a working copy. h76.py regenerates scan76.csv, sensitivity76.csv and both language versions of Figure 1 (branches_TR.pdf, branches_EN.pdf). audit76.py reads the two CSV files and repeats the independent checks; it writes nothing. Keep Python assertions enabled.

Tested with CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8; audit76.py also needs SymPy 1.14.0. The plots use DejaVu Sans. The TeX sources of the paper are in the Zenodo archive.

```sh
python3 -I h76.py > run.txt
python3 -I audit76.py > audit.txt
```

run.txt “all checks passed”, audit.txt “all audit checks passed” ile bitmelidir. Bunları sırasıyla checks76.txt ve audit76.txt ile karşılaştırın. Yuvarlama kütüphane sürümüne göre biraz değişebilir.

run.txt should end with “all checks passed” and audit.txt with “all audit checks passed”. Compare them with checks76.txt and audit76.txt, allowing for rounding across library versions.

## scan76.csv

180 satır / rows. w, r, h = H/k, g = g₊ = g₋, kL, kd, m₀²/k², F(D) with F(0) = 1, α₊, α₋, C (rigid), lower bound on m² of the first massive tensor in units of k², and signed grid-minus-shooting difference at N = 400.

- g = inf sert sınırdır. C_rigid sütunu her satırda aynı w ve r için sert sınır karşılaştırmasıdır. Kararsız kiplerin α değerleri biçimseldir. h = 0 yerel düz limittir. Küçük pozitif H ayrı girdidir. checks76.txt içinde w ≈ 0,602119 sert sınır ek denetimidir. Bölüm 10 sonlu sertlikte w ≈ 0,577974 kullanır.
- g = inf denotes rigid boundaries. C_rigid gives the rigid comparison at the same w and r for every row. Couplings on unstable branches are formal. h = 0 is the local flat limit. Tiny positive H is a separate input. The w ≈ 0.602119 example in checks76.txt is an additional rigid-limit check. Section 10 uses w ≈ 0.577974 at finite stiffness.

## sensitivity76.csv

Ek A, Tablo A1 / Appendix A, Table A1. r = 10, h = 0. İki sertlik ayrı ayrı değiştirilir; g_plus ve g_minus boyutsuzdur. Son sütun, görünür kütle 20 meV iken k değerini meV olarak verir. / Two stiffnesses are varied independently. g_plus and g_minus are dimensionless. The last column gives k in meV for fixed visible mass 20 meV.

## audit76.py

- Bağımsız bir Chebyshev kolokasyon çözücüsü scan76.csv'nin 180 satırını ve sensitivity76.csv'yi yeniden üretir; h = 0 için ayrıca bir Riccati atışı kullanılır.
- (4), (6), (11), (12) varsayımı doğrusallaştırılmış beş boyutlu Einstein denklemlerine, (13) eşleme denklemlerine ve (19) ikinci mertebe eyleme karşı sembolik olarak sınanır.
- m² = −4H² özel harmoniklerinde hacim çözümlerinin ayar dönüşümü olduğu ve yer değiştirmiş zarda skaler eşlemenin g ξ = 0 verdiği gösterilir.
- Kofman, Martin ve Peloso (hep-ph/0401189) ile karşılaştırma: (27) ve (30), (41)'in KK girdisini büyük D'de verir; radyon girdisi √2 kat farklıdır.

- An independent Chebyshev collocation solver reproduces the 180 rows of scan76.csv and sensitivity76.csv; for h = 0 a Riccati shooting is used as well.
- The ansatz (4), (6), (11), (12) is checked symbolically against the linearised five-dimensional Einstein equations, the junction conditions (13) and the second-order action (19).
- For the special harmonics with m² = −4H² the bulk solutions are shown to be pure gauge, and the scalar junction on a displaced brane gives g ξ = 0.
- Comparison with Kofman, Martin and Peloso (hep-ph/0401189): (27) and (30) reproduce the KK entry of (41) at large D; the radion entry differs by √2.

Yapay zekâ katkısı / AI assistance: ChatGPT (Astra) türetme, kaynak tarama, yazım ve hesapta kullanıldı; Claude (Hype) hesapları ayrı yöntemlerle denetledi. Makale dış hakem denetiminden geçmedi. / ChatGPT (Astra) assisted with derivation, literature review, writing and computation; Claude (Hype) checked the calculations using separate methods. The paper has not been externally peer reviewed.
