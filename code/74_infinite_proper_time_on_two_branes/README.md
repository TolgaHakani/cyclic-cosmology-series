# Makale 74 / Paper 74

DOI 10.5281/zenodo.25372540

## Atıf / Citation

T. Hakani (2026). İki zarda sonsuz öz zaman. Cyclic Cosmology Series, 74. https://doi.org/10.5281/zenodo.25372540

T. Hakani (2026). Infinite proper time on two branes. Cyclic Cosmology Series, 74. https://doi.org/10.5281/zenodo.25372540

(3)–(5) bir dört boyutlu etkin model tanımlar. Stabilizasyon potansiyeli varsayıldı. Beş boyutlu kararlı çözüm açık kalıyor. H45 (4.5) karşılaştırma içindir. H48 ikinci sürümü için 10.5281/zenodo.25120780 kullanıldı. 10.5281/zenodo.25039499 ilk sürüme aittir.

Equations (3)–(5) define a four-dimensional effective model. The potential is assumed. Its stable five-dimensional realization is open. Paper 45, Eq. (4.5), is a comparison. Paper 48 is cited at version 2, DOI 10.5281/zenodo.25120780.

## Yeniden üretim / Reproduction

Paketi tek klasöre çıkarın. Komutları bu klasörde çalıştırın. Sayısal kontroller için Python 3.9+ standart kitaplığı yeterlidir. Testler assert kullanır. Python optimizasyonunu kapalı tutun.

Extract all files together. Run these commands in that folder with Python 3.9+ and assertions enabled. Output snapshots are included as text files.

```sh
python3 -I check654.py
python3 -I saat74.py
python3 -I clock74.py
python3 -I bao74.py
```

- check654.py — Ana modelin bağlaşımları, radyon ölçekleri, vakum ve ışınım çözümleri, çift zar karşı örneği. Checks couplings, scales, background solutions and the two-brane counterexample.
- saat74.py — Saat ve ışık sinyali hesapları. Clock and signal checks. The optional switch --sekil regenerates the Turkish figure using ReportLab. Use clock74.py --figure for English.
- bao74.py — Eklerdeki eski dallar ve DESI hesabı. Betik sabit veriyi içinde taşır. desi74.csv okumayı kolaylaştıran bir kopyadır. The legacy branches and the DESI calculation in the appendices use embedded numbers. The six-point analysis is primary. The five-point subset tests sensitivity. Neither tests the new two-brane model.
- Katki_beyani_TR_EN.md — İki metnin 9. bölümündeki beyan. Disclosure from Section 9 in both languages.

## PDF · Tam kaynak paketinde / Full source package only

XeLaTeX, Liberation Serif, Liberation Sans, Latin Modern Math. Şekiller dahildir. Figures are included. Run each command twice.

```sh
xelatex -halt-on-error Makale74_TR_Baski.tex
xelatex -halt-on-error Makale74_EN_Baski.tex
```

