# Makale 96 · Hesaplar ve veriler / Paper 96 · Code and data

**TH-6th Dimension Oscillation**  
Tolga Hakani · 23 Aralık / December 2026 · DOI [10.5281/zenodo.25529964](https://doi.org/10.5281/zenodo.25529964)

## Kapsam / Scope

Ek A'daki dokuz hesap arşivi, ek sayısal denetimler, iki yerel evrim, konum sınamaları ve yedi şeklin üretim kodu bu pakettedir. Ana metin ile videolar ayrı dosyalardır. Yayın kopyasında kılavuz ve raporlardaki çalışma notları ayıklandı ve etkilenen sağlama listeleri içten dışa yenilendi. Ek A'da özetleri verilen dosyaların hiçbiri değişmedi. Bütün sayısal veriler özgün hesaplardaki gibidir.

The nine calculation archives, numerical checks, position analysis, both spatial evolutions and figure scripts are in this package. The manuscript and videos are separate. For this release, working notes were removed from the guides and reports, and the affected manifests were refreshed from the inside out. None of the files with digests in Appendix A changed. All numerical data are as originally computed.

## Ek A / Appendix A

- **Ek_A_Dizin.csv** her kaydın iç yolunu, boyutunu ve SHA-256 özetini verir. Each cited data file has an archive path, size and SHA-256 digest.
- **Hesaplar/** I–IX arşivlerini içerir. Do not unpack these archives in place. The scripts read their original paths.
- **tr/verifyarc.py** iç sağlama listelerini, **tr/denetle.py** seçili bilimsel sonuçları sınar. A file can appear in more than one nested manifest. Entry counts are not counts of distinct results.

Komutları ana dizinden çalıştırın. Use separate clean extractions for each workflow. For a quick inventory check run

~~~bash
sha256sum --check --quiet SHA256SUMS
python3 -B tr/verifyarc.py
python3 -B tr/denetle.py
~~~

## İkinci sürümün denetimi / Checking revision 2

Temiz bir kopyada aşağıdaki komut dokuz arşivi değiştirmeden yeni hesapları denetler. Veri dosyalarını önceden yeniden üretmeyin. Kaynaklar ve komutlar bu arşivin içindedir.

    bash check_new96.sh 2

The optional argument is the number of workers for short reverse integrations. Run in a fresh extraction. The script validates the package, the IX archive, and both supplements, then checks 16 tables and six numerical windows using temporary files. It rereads long runs, recomputes the spatial and phase diagnostics, integrates six short reverse windows and takes small RK4 steps for the initial exchange test. It does not repeat the long integrations. The original local integration instructions are in local/README_TR.md and the position refinement commands in pos/README_TR.md. Files in pos and local are prior Turkish technical reports with their original inputs, separate manifests and calculation scripts. Read the bilingual main text for the joint interpretation.

- pos/ • İki taraflı konum sınırı, yeniden tümleme, başlangıç uyumluluğu. Intersample bounds and initial compatibility.
- local/ • Akısız A ile akılı B. Model A and B equations, spectra and records. The half2 run measures the residuals up to t = 4. The distinct tight run gives the 4.891 sample.
- tests/first.py • İlk aşımlar ve zaman taşıması. Four runs at three levels, passive time-only transport and meridional residuals.
- tests/pointwise.py • İki ağda düğüm denetimi. Pointwise constraint, scalar velocity, density fits in the fixed W basis.
- tests/window_audit.py • Ortak ölçüde yön ayrımı. Radial and directional errors and the windows used for the comparison.
- tests/reverse96.py • Zaman tersinmesi ve olay kayıtları. Archived forward solutions, six local backward runs.
- tests/free_split.py • Hareketli N tabanı. Single-slice and pooled fits of density profiles with sign and mean constraints relaxed. A row with j=m=-1 denotes a three-column fit.
- tests/exchange.py • Aktarım yasası. The first two resting profiles use the original norm-matched pair. Roundoff velocities below 1e-18 are set to zero. Time-derivative estimates from one RK4 step are independent of output interpolation. Rows tagged k32fine change the spatial seed. The weights, pressure closure and dynamics come from local/evolve.py.
- tests/models.csv • Hız ekleme sınaması. Coefficients are ordered by velocity, first Y_r then Y_L, with zeros padding absent pairs. For rows tagged pooled, rel gives the minimum joint RMS of the two relative errors, with no zero-mean constraint. For other rows, rel uses the coefficients estimated only at phase zero, while refit fits the row in isolation. The two-phase test concerns the first derivative of exchange, not a later full trajectory.
- tests/fig_exchange.py • Şekil 7. Run python3 -B tests/fig_exchange.py on a work copy to regenerate both figures from tests/exchange_curves.csv. Section 12.6.2 uses linear interpolation for the marked locations and a separate finite cosine-interpolant sign check within the entire nodal bracket.

Yeni denetimler üstteki komutla yapılır. Aşağıdaki eski komutlar özgün hesap I–IX ile önceki ek denetimler içindir. Aşağıdaki her komut dizisi için yeni bir kopya kullanın. Use a separate fresh copy for each original workflow below. The full option in reproduce96.sh pertains to the original additional checks, not to the new spatial runs.


## Yeniden üretim / Reproduction

Sayısal denetim Linux, Bash, unzip, sha256sum, g++ (C++17), Python, NumPy, SciPy, SymPy ve Matplotlib kullanır. Denenen sürümler Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 ve Matplotlib 3.10.8. Ek raporların dizgisi için XeLaTeX, Latin Modern Roman ve DejaVu Sans kullanıldı.

Karşılaştırma eşikleri dar tutulmuştur. Denetimleri yukarıdaki sürümlerle çalıştırın. NumPy 2.5.3 ve SciPy 1.18.1 ile iki eşik son basamaklardaki farklar yüzünden aşıldı.

The comparison tolerances are tight, so run the checks with the versions listed above. With NumPy 2.5.3 and SciPy 1.18.1 two tolerances were exceeded by differences in the trailing digits.

Use Linux with Bash, unzip, sha256sum, g++ with C++17, and the packages above. Use a fresh extracted copy for each command that regenerates data. Numerical differences in the last digits, compression and plot metadata are platform dependent. SHA-256 checks the distributed files before a run. Regenerated files can have different hashes. Never run both commands in succession in the same copy.

```bash
sha256sum --check --quiet SHA256SUMS
bash reproduce96.sh check
```

`check` kayıtları denetler ve tanıları yeniden hesaplar. Yörüngeleri baştan çözmez. `full` ek koşuları özgün IX girdileri üzerinden tekrar tümleyip ardından denetimleri yapar. Özgün I–IX hesaplarının her birini en baştan kurmak için ilgili iç paketin yönergelerini kullanın. Uzun koşular işlemciye göre saatler sürebilir.

`check` verifies records and recomputes diagnostics without repeating the full time integrations. `full` also runs the new integrations from calculation IX and can take hours. It does not regenerate the nine historical studies from scratch. Their instructions remain inside each archive. Run in a separate fresh copy.

```bash
bash reproduce96.sh full
```

Yukarıdaki check seçeneği ilk altı şekli üretir. Yedinci şekil için aşağıdaki komutu aynı çalışma kopyasında çalıştırın. The first six figures are generated by the check workflow. To add Figure 7 in each language run

~~~bash
python3 -B tests/fig_exchange.py
~~~

## Dizin / Index

- `tr`, `en` — İlk dört şeklin üretim kodu ve I–IX doğrulaması. Plot scripts for Figures 1–4 and archive checks.
- `Hesaplar` — I–IX arşivleri. Archives I–IX. `denetim.txt` is the Turkish summary from the original record reader.
- `Ek_Kontrol` — ortak kuvvetle LSODA karşılaştırması ve kısıt tabloları. The LSODA rerun changes the integrator, using the same force law.
- `extra96/position`, `enclosure` — konum tanısı, yerel yeniden tümleme, koşullu sınır. Position checks, one refined restart, conditional intersample bounds.
- `extra96/balance`, `aug` — örneklenmiş iş integralleri ve genişletilmiş sistem. Sampled work integrals and five passive work variables, with 1,201 integer-time checks for each phase. Full internal work-state files are temporary intermediate arrays rebuilt by full, the distributed CSV tables retain every integer check.
- `extra96/tests` — eşik sıralaması, kısıtlı genlik haritası, iki simgesel matris hesabı. Ordering, amplitude map and two symbolic matrix checks.
- `extra96/paired` — iki faz birlikte değişir, başlangıçtaki doğrusal eylemler sabittir. Matched actions and changed phase pairs. The second tolerance test applies to the new 0.00392 trajectory.
- `extra96/time` — uzatmalar ve hız tersleme çiftleri. The single-run CSV files describe the added interval only. Use combined.csv for first crossings and peaks of the complete trajectories, tolerance.csv for the four sign-reversal reruns.
- `extra96/scope`, `long64` — atılan kuvvetin tanısı, dört bağımsız kısa başlangıç ve dört baştan sona evrim. Four short restarts are distinct from four unreset 64-mode integrations. In convergence.csv, dN24max uses common components every 24 periods. CF uses full 64-mode states every integer period. All reported S peaks use a 1/16-period grid.
- `extra96/momentum`, `density` — yerel momentum, hız düzeltmeleri, yoğunluk ve yerel korunum. The 32-mode source study uses 51 samples on each of two grids, 50 noninitial samples per grid for the velocity rescaling and source-law tests. spectral.csv tests transfer across spatial grids at fixed dimensionless time. conservation.csv tests the four allowed branches using the moving lapse. pressure.csv gives the fixed split with free internal pressures. freedom.csv includes the 97 Legendre coefficients per slice, two integration constants and the unfitted transfer test in the last 51 rows. The polynomial coefficients are scaled by 0.001 during the optimization. The box limits are ±50 in scaled units, with a nodal ceiling of 0.1 on the wall. The 64-mode cross-check uses the saved full physical states at 24-period intervals.
- `extra96/figures.py` — 5. ve 6. şekiller. Regenerates Figures 5 and 6.
- `SHA256SUMS` — pakette kendi dışındaki bütün dosyalar. Every distributed file except this manifest.
