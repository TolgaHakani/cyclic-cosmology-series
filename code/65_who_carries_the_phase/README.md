# Who Carries the Phase When the Brane Disappears? — code / kod

Paper 65 of the series (H45, H48). DOI: 10.5281/zenodo.25285955
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. One absorption of the toy model of Papers 62–64 with a mobile brane phase (decay constant r times that of the axion), integrated in the relative phase Δ = α − ν together with its first variation.

| file | what it does | run time (2 cores) |
|---|---|---|
| `olay65.py` | module: one history in Δ with the tangent equation, event corrections and the three matchings M0, M1, M2; `tests()` returns T, f_NL, J, F_iso | — |
| `tepe65.py` | the unstable phase Δ₀ = 0: U_c and J, checks against differences and against `izo65.py` → `tepe65_cikti.txt` | seconds |
| `hiz65.py` | linear coefficients k_D, k_T for M1 and M2 against the travel speed (eta = ±2e-7) → `hiz65_cikti.txt` | seconds |
| `tablo65.py` | linear regime and sixteen phases, variants A and B → `tablo65_cikti.txt`, `tablo65_tarama.pkl` | about 3 min |
| `kok65.py` | window of phases failing a curvature test, by root finding, on two grids → `kok65_cikti.txt`, `kok65_tarama.pkl` | about 20 min |
| `bessel65.py` | relaxation while the brane is held against the radiation-era Bessel solution → `bessel65_cikti.txt` | seconds |
| `izo65.py`, `dizi65.py`, `pencere65.py` | first version (matching M0, finite differences), with outputs; kept for the record. Their window shares, their values at the unstable phase and the F_iso columns are superseded by the files above | — |

Matchings at the absorption: M0 drops the kinetic energy of the brane phase (energy not conserved); M1 sends it to radiation and keeps the axion velocity continuous; M2 transfers the whole shift charge to the axion (which stops, because the charge is zero) and sends all kinetic energy of the two phases to radiation. M2 is the reference matching of the paper, M1 the alternative. The F_iso columns of `kok65_cikti.txt` are grid estimates at α₀ = π/2 for both signs of Δ₀ and are not used in the paper.

Main results (toy model; benchmark omega = 30, a_p = 2.87, eta = 0.0185 unless stated):

1. Exact reduction: Q = a³ f_α² (α̇ + r² ν̇) is conserved; with s = r²/(1+r²), α − α₀ = s(Δ − Δ₀) and Δ̈ + 3HΔ̇ = −V_Δ/(s f_α²).
2. Linear response: k_D(M1) = d + p, k_D(M2) = d, k_T(M1) = k_T(M2) in the notation of Paper 64. At omega = 30: variant A 32.900 → 15.984 (ratio 2.058), variant B 0.79715 → 0.0081258 (ratio 98.1); k_T = 4.0075 and 0.77555. The fixed brane of Papers 62–64 is the r → ∞ limit of M1, not of M2.
3. Variant B, fast travel: k_D(M2) ≈ 2/(5 f_α² omega²) = 7.2/omega² (omega² k_D = 7.542, 7.313, 7.234, 7.211 at omega = 10, 30, 100, 300), so k_D(M1) ∝ 1/omega, k_D(M2) ∝ 1/omega², k_T ∝ 1/omega. The rms of F_iso − 1 falls by 1.93 (A) and 2.25 (B) only.
4. Relaxation at fifteen sampled phases (variant A): T within 0.64 % of 1 for r = 0.1 and 0.06 % for r = 0.03 (fixed brane: 8 %); in M2, J = 0.983–0.991 and 0.9991–0.9993 against 1/(1+r²) = 0.9901 and 0.9991. This does not extend to the whole circle: r = 0.1, M2, Δ₀ = 0.15 has T = 1.0126, J = 0.9712 and passes both tests.
5. Unstable phase: U_c = 1.3214 (fixed), 1.7080, 12.105, 4.7551e4, 3.9312e18 for r = 1, 0.3, 0.1, 0.03; J(M1) = 1.6971, 1.8084, 4.1031, 4197.9, 9.2424e16; J(M2) = 1.3540, 1.9169, 471.79, 3.5349e15. For r = 0.1, J vanishes at Δ₀ = 8.25e-5 (M1) and 3.54e-4 (M2). These are local derivatives, not finite-amplitude predictions.
6. Window of failing phases (share of the circle, M0 / M1 / M2): r = 0.3: 0.1230 / 0.1387 / 0.1416; r = 0.1: 0.0363 / 0.0232 / 0.0234; r = 0.03: 0.0134 / 0.0082 / 0.0082; none for the fixed brane and r = 1. Other release scales are in `kok65_cikti.txt`.
7. Energy bookkeeping: at r = 0.1, Δ₀ = 0.10 the f_NL test fails in M0 (−19.264) and passes in M1 (−2.356) and M2 (−2.183), with a brane-phase kinetic share of 7.5e-6.

## Türkçe

Python 3, numpy ve scipy. Makale 62–64'ün oyuncak modelinin tek soğurması, hareketli zar evresiyle (bozunma sabiti aksiyonunkinin r katı); integrasyon göreli evre Δ = α − ν değişkeninde, birinci varyasyonuyla birlikte yapılır.

| dosya | ne yapar | süre (2 çekirdek) |
|---|---|---|
| `olay65.py` | modül: Δ değişkeninde tek tarih, teğet denklem, olay düzeltmeleri ve üç eşleme M0, M1, M2; `tests()` T, f_NL, J, F_izo verir | — |
| `tepe65.py` | kararsız evre Δ₀ = 0: U_c ve J; farklarla ve `izo65.py` ile denetim → `tepe65_cikti.txt` | saniyeler |
| `hiz65.py` | yol hızına karşı M1 ve M2 için doğrusal katsayılar k_D, k_T (eta = ±2e-7) → `hiz65_cikti.txt` | saniyeler |
| `tablo65.py` | doğrusal rejim ve on altı evre, A ve B varyantları → `tablo65_cikti.txt`, `tablo65_tarama.pkl` | yaklaşık 3 dk |
| `kok65.py` | bir eğrilik sınamasını geçemeyen evrelerin penceresi, kök bulmayla, iki ızgarada → `kok65_cikti.txt`, `kok65_tarama.pkl` | yaklaşık 20 dk |
| `bessel65.py` | zar tutulurken gevşemenin ışınım çağı Bessel çözümüyle karşılaştırılması → `bessel65_cikti.txt` | saniyeler |
| `izo65.py`, `dizi65.py`, `pencere65.py` | ilk sürüm (M0 eşlemesi, sonlu farklar), çıktılarıyla; kayıt için tutulmuştur. Pencere payları, kararsız evredeki değerleri ve F_izo sütunları yukarıdaki dosyalarla geçersiz kalmıştır | — |

Soğurmadaki eşlemeler: M0 zar evresinin kinetik enerjisini hesaptan düşürür (enerji korunmaz); M1 bu enerjiyi ışınıma aktarır ve aksiyon evresinin hızını sürekli tutar; M2 kaydırma yükünün tamamını aksiyona aktarır (yük sıfır olduğu için aksiyon durur) ve iki evre alanının bütün kinetik enerjisini ışınıma gönderir. Makalenin başvuru eşlemesi M2, seçenek M1'dir. `kok65_cikti.txt` dosyasındaki F_izo sütunları α₀ = π/2 için, Δ₀'ın iki işaretini de içeren ızgara kestirimleridir ve makalede kullanılmamıştır.

Başlıca sonuçlar (oyuncak model; aksi belirtilmedikçe başvuru durumu omega = 30, a_p = 2,87, eta = 0,0185):

1. Kesin indirgeme: Q = a³ f_α² (α̇ + r² ν̇) korunur; s = r²/(1+r²) ile α − α₀ = s(Δ − Δ₀) ve Δ̈ + 3HΔ̇ = −V_Δ/(s f_α²).
2. Doğrusal yanıt: Makale 64'ün gösterimiyle k_D(M1) = d + p, k_D(M2) = d, k_T(M1) = k_T(M2). omega = 30'da A varyantı 32,900 → 15,984 (oran 2,058), B varyantı 0,79715 → 0,0081258 (oran 98,1); k_T = 4,0075 ve 0,77555. Makale 62–64'ün sabit zarı M2'nin değil, M1'in r → ∞ limitidir.
3. B varyantı, hızlı yol: k_D(M2) ≈ 2/(5 f_α² omega²) = 7,2/omega² (omega = 10; 30; 100; 300 için omega² k_D = 7,542; 7,313; 7,234; 7,211); yani k_D(M1) ∝ 1/omega, k_D(M2) ∝ 1/omega², k_T ∝ 1/omega. F_izo − 1'in RMS'si yalnız 1,93 (A) ve 2,25 (B) kat düşer.
4. Örneklenen on beş evrede gevşeme (A varyantı): T, r = 0,1 için 1'e yüzde 0,64, r = 0,03 için yüzde 0,06 içinde (sabit zar: yüzde 8); M2'de J = 0,983–0,991 ve 0,9991–0,9993; 1/(1+r²) = 0,9901 ve 0,9991. Bu, çemberin bütününe genellenemez: r = 0,1, M2, Δ₀ = 0,15'te T = 1,0126, J = 0,9712'dir ve iki sınama da geçilir.
5. Kararsız evre: U_c = 1,3214 (sabit); r = 1; 0,3; 0,1; 0,03 için 1,7080; 12,105; 4,7551e4; 3,9312e18; J(M1) = 1,6971; 1,8084; 4,1031; 4197,9; 9,2424e16; J(M2) = 1,3540; 1,9169; 471,79; 3,5349e15. r = 0,1 için J, Δ₀ = 8,25e-5'te (M1) ve 3,54e-4'te (M2) sıfır olur. Bunlar yerel türevlerdir, sonlu genlikli öngörüler değildir.
6. Sınamayı geçemeyen evrelerin penceresi (çemberin payı, M0 / M1 / M2): r = 0,3: 0,1230 / 0,1387 / 0,1416; r = 0,1: 0,0363 / 0,0232 / 0,0234; r = 0,03: 0,0134 / 0,0082 / 0,0082; sabit zar ve r = 1 için pencere yok. Öteki bırakma ölçekleri `kok65_cikti.txt` dosyasındadır.
7. Enerji bilançosu: r = 0,1, Δ₀ = 0,10'da f_NL sınaması M0'da geçilemez (−19,264), M1'de (−2,356) ve M2'de (−2,183) geçilir; zar evresinin kinetik payı 7,5e-6'dır.
