# Makale 75 · Paper 75

**Yeniden ısınan evren ilk izini korur mu?**  
**Does a reheating universe retain its first imprint?**

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026

DOI [10.5281/zenodo.25376613](https://doi.org/10.5281/zenodo.25376613)

## Atıf / Citation

T. Hakani (2026). Yeniden ısınan evren ilk izini korur mu? Cyclic Cosmology Series, 75. https://doi.org/10.5281/zenodo.25376613

T. Hakani (2026). Does a reheating universe retain its first imprint? Cyclic Cosmology Series, 75. https://doi.org/10.5281/zenodo.25376613

## Hesapları yeniden üretme / Reproducing the calculations

Her iki arşiv de aşağıdaki komutları çalıştırmak için gerekli kodu ve referans çıktılarını içerir. Arşivi boş bir dizine açın. Referans CSV ve şekil dosyalarını korumak için komutları ayrı bir çalışma kopyasında çalıştırın. Python denetimleri için optimizasyon kapalı olmalıdır.

Both archives include the code and reference outputs. Extract either archive into an empty directory. Run the commands in a working copy to preserve the original CSV files and figures. Keep Python assertions enabled.

Tested with CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. The plots use DejaVu Sans.

```sh
python3 -I test75.py > run.txt
python3 -I selective75.py > run_selective.txt
```

Her iki çıktı da “all checks passed” ile bitmelidir. run.txt ve run_selective.txt dosyalarını sırasıyla checks.txt ve selective75.txt ile karşılaştırın.

Both runs should end with “all checks passed”. Compare run.txt with checks.txt and run_selective.txt with selective75.txt.

## Hesap ve veri

- checks.txt referans çıktıdır. run.txt sonunda “all checks passed” görünmelidir. Yuvarlama ve çözücü hataları sistemden sisteme biraz değişebilir.
- A için ω = 4, B için ω = 8. Boyutsuz birimlerde M = V₀ = R₀ = 1. Bağımsız değişken x = ln(a/a₀), dönem P = 2π/ω. q genişlemenin logaritması başına ışınım girdisi, K ise pozitif girişin ışınım yoğunluğuna oranının integralidir.
- cycles75.csv, model başına 20 satır içerir. full_rise_n, n’inci tam dipten tepeye artıştır. refill_n, n’inci dolumda A için ara depo B’nin, B modeli için X’in kazancıdır. Bunlar ayrı aralıklardır. Diğer sütunlar x = nP anında örneklenmiştir. İlk tam tepe P’den sonradır.
- İki normalize yanıt sırasıyla exp(−nK(P)) ve 1−exp(−nK(P)) değerlerini verir. Son iki sütun θ = 0 noktasında R₁’in faza göre türevleridir. Betik, kapalı biçimde hesaplanan CSV’den ayrı olarak 0 ≤ x ≤ 10 aralığında DOP853 ile sayısal karşılaştırma yapar.
- Bunlar analitik örneklerdir. Gözlem verisi veya H45 soğurma simülasyonundan alınan ölçüm yoktur.

## Outputs and interpretation

- checks.txt is the reference run. Look for “all checks passed” in run.txt. Floating-point and solver residuals may differ slightly across systems.
- Models A and B use ω = 4 and 8 respectively. M = V₀ = R₀ = 1 in rescaled units, x = ln(a/a₀), P = 2π/ω. The source q is the radiation input per unit x. K integrates the positive input divided by the radiation density.
- cycles75.csv has 20 rows per model. full_rise_n measures the nth complete trough-to-peak rise. refill_n measures the nth gain in buffer B for model A or in reservoir X for model B. These intervals differ. Other response columns sample x = nP. The first complete peak falls after P.
- Normalized responses are exp(−nK(P)) and 1−exp(−nK(P)). The last two columns give derivatives of R₁ with respect to phase at θ = 0. The closed-form CSV is separate from the DOP853 integration over 0 ≤ x ≤ 10.
- The examples use no observational data or measured H45 absorption history.

## Seçici geri alım

selective75.py bağımsız çalışır. selective75.txt referans çıktıdır. selective75.csv iki dönemsel model için ilk dönem sonunu, "two-stage" satırlarında ise ayrı bir karşı örneği gösterir. Her satırda F_a ve F_b iki farklı başlangıcın son değerleri, D_over_D0 kalan farkın başlangıç farkına oranıdır. Yüzdeye çevirmek için 100 ile çarpın. Aynı başlangıç ve akışlar DOP853 ve RK45 ile ayrı ayrı çözülür. İşaret değişimlerinde integrasyon bölünür.

- exp_minus_K, seçici olmayan geri alımın tam sonucudur.
- integral_m_qminus_over_R, (13b) üstelindeki pozitif integraldir.
- whole_interval_bound, (13b) içinde bu integral sıfıra konunca elde edilen üst sınırdır.
- event_only_rhs_13, tamamlanan artışlarla hesaplanan (13) sağ tarafıdır. İlk kısmi yükseliş sayılmaz. A ve B için ilk tam yükseliş henüz bitmediğinden çarpım boştur ve 1 değerini alır. İki aşamalı örnekte ikinci aşamanın tamamı tek artıştır.

## Selective removal

selective75.py runs independently. Compare with selective75.txt. Rows A and B in selective75.csv refer to the end of one period. The two-stage rows refer to a separate counterexample. F_a and F_b are final compositions. D_over_D0 is the remaining contrast divided by the initial contrast. Multiply by 100 for percent. Both DOP853 and RK45 solve the same initial value problem with explicit splits at flow reversals.

- exp_minus_K is the exact nonselective result.
- integral_m_qminus_over_R is the nonnegative integral in the exponent of (13b).
- whole_interval_bound drops this integral from (13b).
- event_only_rhs_13 uses only completed rises. For A and B it equals the empty product 1 at the end of the first period. The initial partial rise is excluded. The second stage of the counterexample constitutes one full rise.

## İlk kısmi artış / Initial partial rise

Bölüm 7.1’de ilk kısmi artışı dahil eden karşılaştırma, CSV’deki tam olay sayımına ek bir hesap olarak selective75.txt içinde raporlanır. İlk tepe bağımsız olarak hem türevin kökü hem kapalı trigonometrik çözümle hesaplanır. Betik, tepe konumu ve (13)’ün sağ tarafı için her iki dilde basılan altı ondalık haneyi sınar.

Section 7.1 also reports the comparison including the initial partial rise. See selective75.txt for this alternative to the complete-event convention used in the CSV. The script checks the first peak from the derivative against the closed trigonometric solution and verifies the six decimals printed for each peak and the right side of (13).
