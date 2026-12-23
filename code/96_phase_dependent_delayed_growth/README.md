# Makale 96 • Paper 96
## TH-6th Dimension Oscillation: Sonlu Genlikte Faza Bağlı Gecikmeli Büyüme ve Kritik Eşik Arayışı
## TH-6th Dimension Oscillation: Phase-Dependent Delayed Growth at Finite Amplitude and the Search for a Critical Threshold

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series
Sürüm 1.0 / Version 1.0 · 23 Aralık 2026 / 23 December 2026 · DOI [10.5281/zenodo.25529964](https://doi.org/10.5281/zenodo.25529964)

### Türkçe

Sonuçlar, sonlu sayıda iç kiple indirgenmiş homojen Einstein–sigma modeli ve sonlu zaman aralıkları içindir. 32 iç kipte, başlangıç normu eşit iki faz 1200 dönem içinde 8,940 ve 1,233 tepe değerlerine ulaştı. ξ = 0,00392 için doğrusal eylemler eşitken iki fazı değiştirmek, 1056 dönemdeki tepeyi 8,567'den 1,363'e düşürdü. Keskin bir kritik eşik kanıtlanmadı. Tam altı boyutlu sistemin sonsuz çevrim kararlılığı açık bir sorudur.

### English

The results are for a homogeneous Einstein–sigma model reduced to a finite number of internal modes, over finite time intervals. With 32 internal modes, two phases matched in initial norm reached peaks of 8.940 and 1.233 within 1200 periods. At ξ = 0.00392, changing two phases with all linear actions matched lowered the peak over 1056 periods from 8.567 to 1.363. No sharp critical threshold is proven. Infinite-cycle stability of the full six-dimensional system remains an open question.

## İçerik / Contents

* `makale/tr`, `makale/en` — LaTeX kaynakları, şekiller ve seri şablonu / sources, figures and series template `hakani-dizi.tex`. Ana dosyalar / main files: `Makale96_TR.tex`, `Paper96_EN.tex` (XeLaTeX, üç geçiş / three passes).
* `hesap/` — hesap kodu ve verileri / code and data. Ayrıntılı kılavuz / detailed guide: `hesap/README_TR_EN.md`. Ek A dosya dizini / Appendix A file index: `hesap/Ek_A_Dizin.csv`.
* `video/` — 45 saniyelik özetler / 45-second summaries.
* `SHA256SUMS`

GitHub kopyasında 59 MB'lık `hesap/Hesaplar/H96_Dokuzuncu_Hesap.zip` boyutu nedeniyle yer almaz. Tam paket Zenodo kaydındadır. Denetimleri çalıştırmak için tam paketi kullanın. / The GitHub copy omits the 59 MB archive `hesap/Hesaplar/H96_Dokuzuncu_Hesap.zip` because of its size. The complete package is in the Zenodo record. Use the complete package to run the checks.

## Yeniden üretim / Reproduction

Her komutu ayrı ve temiz bir kopyada çalıştırın. / Run each command in its own fresh copy.

```sh
cd hesap
bash check_new96.sh 2
```

```sh
cd hesap
bash reproduce96.sh check
```

Linux, Bash, unzip, g++ (C++17), Python 3.12, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Matplotlib 3.10.8.

## Lisans / License

Makale metni / article text: CC BY 4.0. Yazılım / software: MIT. Bkz. / see `LICENSE`.

Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır. / Artificial intelligence tools were also used in preparing this paper.
