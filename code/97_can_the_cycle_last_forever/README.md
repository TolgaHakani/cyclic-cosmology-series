# Makale 97 • Paper 97
## Döngü Sonsuza Dek Sürebilir mi? 6. Boyut Geometrisi İçinde Düzen, Kaos ve Evrenin Ölçeği
## Can the Cycle Last Forever? Order, Chaos and the Scale of the Universe Within the Geometry of the Sixth Dimension

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series
Sürüm 1.0 / Version 1.0 · 25 Aralık 2026 / 25 December 2026 · DOI [10.5281/zenodo.25627762](https://doi.org/10.5281/zenodo.25627762)

### Türkçe

Sonuçlar, 32 iç kiple indirgenmiş homojen Einstein–sigma modeli ve tek bir hareketli periyodik yörünge içindir. Yörünge doğrusal olarak kararlıdır, dördüncü mertebeye kadar tam rezonans bulunmamıştır ve burulma matrisi tersinirdir. Bu sayılar aralık aritmetiğiyle doğrulanırsa KAM kuramı, yörüngeye yeterince yakın başlangıçların çoğu için sonsuza dek süren düzenli hareket verir. Sonlu genlikte, enerji düzeyi %10'a kadar olan 64 başlangıcın tümü bir milyon dönüş boyunca düzenli kaldı. Kaos %10 ile %15 arasında görülmeye başladı. Her başlangıç, sonsuz sayıda kip ve homojen olmayan altı boyutlu denklemler için soru açıktır.

### English

The results are for a homogeneous Einstein–sigma model reduced to 32 internal modes and for one moving periodic orbit. The orbit is linearly stable, no exact resonance was found up to fourth order, and the twist matrix is invertible. If interval arithmetic confirms these numbers, KAM theory gives regular motion that lasts forever for most starts close enough to the orbit. At finite amplitude, all 64 starts up to an energy level of 10% stayed regular for one million returns. Chaos began to appear between 10% and 15%. The question remains open for every start, for infinitely many modes and for the inhomogeneous six-dimensional equations.

## İçerik / Contents

* `makale/tr`, `makale/en` — LaTeX kaynakları ve şekiller / sources and figures (XeLaTeX, üç geçiş / three passes).
* `hesap/` — kod / code. `hesap/veri/` — kayıtlı sonuçlar / stored results.
* `video/kaynak/` — özet videoların çizim ve ses kodu / drawing and sound code of the summary videos. Manrope, DM Mono ve Inter yazı tipleri ayrıca gerekir / needs the Manrope, DM Mono and Inter fonts. 40 saniyelik videolar Zenodo kaydında ayrı dosyalardır / the 40-second videos are separate files in the Zenodo record.
* `SHA256SUMS`

| Makaledeki sonuç / Result in the paper | Kod / Code | Veri / Data |
|---|---|---|
| §2 Periyodik yörünge / Periodic orbit | `01_yorunge.py` | `yorunge.npz` |
| §3 Çarpanlar ve açılar / Multipliers and angles | `02_acilar.py` | `mon192.npz`, `mon384.npz`, `mon768.npz` |
| §3 Enerji işareti / Sign of the energy | `02b_enerji_isareti.py` | `fiz.npz` |
| §4.1 Tablo 1 / Table 1 | `04_rezonans.py` | `mon768.npz` |
| §4.2 Burulma / Twist | `03_burulma.py`, `03b_burulma_ikinci.py`, `04b_burulma_karsilastirma.py` | `uc_tam.pkl`, `uc_tam48.pkl`, `B32.npz` |
| §3, §5 Bağlaşımlar / Couplings | `baglasim.py`, `05_baglasim_858.py`, `06_olcek_dorduncu.py` | `uc32.pkl`, `liste32.pkl`, `uc_858.pkl`, `g32.npz` |
| §5 Tam denklemler / Full equations | `dogrudan.py`, `07_karsilastirma.py` | `uzun_s0.npz`, `uzun_s1.npz`, `karsilastirma.txt` |
| §6 Kaos taraması / Chaos scan | `11_kaos_taramasi.py` | `kaos_taramasi.txt` |
| §7 Ölçeğin gezinmesi / Wandering of the scale | `08_uzun.py`, `08b_kaos_16.py`, `09_gezinme.py` | `nfuzun_*.npz`, `uzun_ve_kaos_16.txt` |
| §8 Altıncı derece / Sixth degree | `10_altinci_derece.py` | `g6.npz`, `bes.pkl`, `altinci_derece.txt` |
| §8 Kuantalı terimler / Terms with quanta | `12_kuantali_terimler.py` | `kuantali_terimler.txt` |
| Şekiller / Figures | `13_sekil_verisi.py` | `sekil_veri.npz` |

`kaos_taramasi.txt` satırları / rows: düzey, tohum, altıncı derece terimleri (1 var, 0 yok), yarı sürede ve sonda sekiz 𝓛 değeri, ölçek kipinin en büyük eylemi / level, seed, sixth-degree terms (1 yes, 0 no), eight values of 𝓛 at half time and at the end, largest action of the scale mode.

## Denetim / Check

```sh
cd hesap
python3 -B hizli_denetim.py
```

Kayıtlı veriden makaledeki ana sayıları yeniden çıkarır, bir iki dakika sürer. Uzun hesaplar numaralı betiklerle yeniden yapılabilir, saatler sürer. / Recomputes the main numbers from the stored data in a minute or two. The numbered scripts repeat the long calculations, which take hours.

Linux, AVX-512 destekli işlemci / a processor with AVX-512, g++ (C++17), glibc libmvec, Python 3.13, NumPy, SciPy.

`.pkl` dosyaları Python pickle biçimindedir ve yalnız bu paketin kodu tarafından üretilmiştir. / The `.pkl` files are Python pickles produced only by the code in this package.

## Lisans / License

Makale metni / article text: CC BY 4.0. Yazılım / software: MIT. Bkz. / see `LICENSE`.

Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır. / Artificial intelligence tools were also used in preparing this paper.
