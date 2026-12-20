# İkinci Kaydı Saklamak Neyi Değiştirir?

Üç hız yasasını ayırt ederken tek kübitlik belleğin değeri

# What Changes When We Keep the Second Record?

The value of one qubit of memory in distinguishing three velocity laws

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 88 · v1.0 · 20 December 2026

[DOI 10.5281/zenodo.25451041](https://doi.org/10.5281/zenodo.25451041)

## Türkçe

Bu arşiv, aynı klasik geçmişten hazırlanan dört kübit ile üç hız yasasını ayırt etme hesabını içerir. Modelde kaynağın belleği ile okuma cihazının belleği ayrı parametrelerdir. Sonuçlar yapaydır. Kozmolojik bellek saptandığı ileri sürülmez.

Bağımlılıklar requirements.txt içinde. Paket kökünde sh reproduce.sh ile sekiz CSV tablosu ve sonuç özeti geçici dizinde yeniden üretilir ve bayt bayt karşılaştırılır. Denetimlerin kapsamı CODE_NOTES.md içinde verilmiştir. İki şekli yeniden çizmek için python3 -B code/figure.py kullanılır. Grafik kütüphaneleri ve yazı tiplerinin değişmesi şekil dosyasının baytlarını etkileyebilir.

Her dilde paper_TR.tex veya paper_EN.tex dosyasını XeLaTeX ile iki kez derleyin. H88_TR.tex ve H88_EN.tex iki makale gövdesidir. Arşivi değişiklik yapmadan önce sha256sum -c SHA256SUMS.txt ile doğrulayın. Bilimsel metin ve şekiller CC BY 4.0, kod MIT lisansı altındadır.

## English

This archive contains the three-way discrimination calculation for four qubits prepared from a single classical history. Source memory and receiver memory are separate parameters. All data are synthetic. No detection of cosmological memory is claimed.

Install the dependencies in requirements.txt. From the package root run sh reproduce.sh to recompute and byte-compare all eight CSV tables and the summary in a temporary directory. See CODE_NOTES.md for details. Run python3 -B code/figure.py to rebuild the two vector figures. Fonts and graphics libraries can change their byte streams.

Compile paper_TR.tex or paper_EN.tex twice with XeLaTeX. The two article bodies are H88_TR.tex and H88_EN.tex. Before making changes run sha256sum -c SHA256SUMS.txt. The text and figures are licensed under CC BY 4.0 and the code under the MIT license.
