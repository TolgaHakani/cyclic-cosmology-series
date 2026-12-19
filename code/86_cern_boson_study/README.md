# Makale 86 · Paper 86

**CERN Bozon Çalışması: Kısmi Bellek Görüntüsü İçin Geri Sayım mı?**  
**The CERN Boson Study: A Countdown to a Glimpse of Partial Memory?**

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25422538](https://doi.org/10.5281/zenodo.25422538)

## Türkçe

Bu klasör makaledeki sayıları, tabloları ve Şekil 1'i yeniden üretir. Paket bir deney veri seti değildir. CERN olayları ve gerçek katılımcı kayıtları içermez. CMS ön raporundaki iki merkez değer (f_L = 0,53, C∥ = 0,19) yalnızca örnek bir yoğunluk matrisinin parametreleridir. Gizli işaret, sönüm ve iki hazırlama modeli bu makaleye aittir. TH-000, Makale 82'deki Kural Önceliği Hipotezidir. Hiçbir hesapta bir yaratıcıya olasılık atanmaz.

- §2.3 ve Tablo 1, aynı ortalama durumu veren iki hazırlamayı karşılaştırır. Birinci kaynak işareti hiç kodlamaz. İşaretler her çift için ayrı ve adil çekilir. Son sütun, etiketi görmeden yapılan tahminin saklanan etiketle doğrulanabilecek en iyi başarısıdır.
- §7, §2.2'deki simetrik kodlamaya döner. Tablo 1 ile §7'deki aynı ideal doğruluk iki topluluğun aynı olduğunu göstermez.
- §8.1 erişilebilir bir okuma için kısmi belleğin kesin ölçütünü verir. §9.4 önceki bir kozmolojik döngüye atıf için gereken ek denetimleri tartışır.
- form klasöründeki Türkçe ve İngilizce HTML formları çevrimdışı çalışan bir pilot önerisidir. Oturumda 36 seçim vardır. Katılımcı verisi toplanmadı. data/ilk_tasarim.md önceki 32 seçimlik önerinin tarihsel kaydıdır; iki sürümün sonuçları birleştirilmez.
- data/series_index.csv yazarın GitHub dizinindeki 1–85 aralığını listeler (39 ve 46 yoktur). Bu liste bütün makalelerin tam metin hakemliği değildir. Kaynak_Denetimi.md deney, model ve hipotez arasındaki farkları listeler.

## English

This folder reproduces the numbers, tables and Figure 1 of the paper. It is not an experimental data set and contains no LHC events or participant records. The two CMS central values (f_L = 0.53, C∥ = 0.19) only parametrize an example density matrix. The hidden sign, damping and two-source construction belong to this paper. The first source in Section 2.3 never encodes the sign. Section 8 gives a readout-specific criterion for partial memory and Section 9 discusses the missing cosmological tests. The offline forms in form are a proposed pilot; no participant data were collected. No probability is assigned to a creator.

## Çalıştırma / Running

Python 3 with NumPy and Matplotlib, and a POSIX shell; Node.js is optional (it runs the offline form checks). Tested with Python 3.12.16, NumPy 2.3.5, Matplotlib 3.10.8 and Node.js 24.24.0; the CSV tables were also reproduced unchanged with Python 3.13, NumPy 2.5.3 and Matplotlib 3.11.2. No network access is needed.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

All CSV files in results are reproduced byte for byte. The two figure files results/value_TR.pdf and results/value_EN.pdf match their listed hashes only with the pinned Matplotlib version; other versions draw the same figure with different bytes.

## Betikler / Scripts

| Betik / Script | Sonuç / Output |
|---|---|
| verify.py | 128 historical groups, 85 settings, 4096 decision tables at four error levels |
| value.py, figure.py | 8281 distribution pairs, payoff bounds (5.2) and Figure 1 in both languages |
| carrier.py | 72 spin pairs, 30 phase readouts and 12 persistence checks (§6, §8.2) |
| pair.py | Additional two-qubit example; not the boson model |
| zz.py | Two three-level systems, 1155 settings, marginals, partial transpose and readouts (§2.2) |
| untagged.py | 90 comparisons of the same average density matrix; three central examples (§2.3, Table 1) |
| replay.py | First 128 synthetic signs, PCG64 seed 86386; readouts in a row share random numbers (Table 4) |
| replication.py | Later independent check: 100000 binomial replicates in each of three conditions |
| controls.py | Separable record and fresh independent sign at four strengths (§7.2) |
| witness.py | 72 output pairs and 576 fixed prediction tables for the two-sided criterion (8.1) |
| source.py | Natural and intervened processes for 12 parameter pairs (§9.3) |
| check_text.py | Mathematics, labels, decimals and references agree between H86_TR.tex and H86_EN.tex |

Notation: in axis.csv bin_probability is a_q of §6.2; in witness.csv h_refresh and h_overlap correspond to ω of §8.1; in source.csv t and b are τ and β of §9.3. In the form and the earlier verification script s denotes the ±3-point effect, i.e. 3S in the paper. Decimal separators in CSV files are points.

## Yöntem kaydı / Design record

data/synthetic_plan.md ve sağlama değeri yalnızca ilk yapay deneme için yerel bir kayıttır; dış ön kayıt veya bağımsız zaman damgası değildir. İlk koşuda bilgi taşımayan okuma da K ≥ 74 eşiğini geçti; bu yanlış alarm korunmuş ve bağımsız tekrarlar Tablo 4'te ayrıca verilmiştir.

data/synthetic_plan.md and its checksum are a local record for the first synthetic run only, not an external preregistration. In the first run the uninformative readout also crossed K ≥ 74; this false alarm is retained and independent replications are reported separately in Table 4.

Code: MIT License. Text and tables: CC BY 4.0.
