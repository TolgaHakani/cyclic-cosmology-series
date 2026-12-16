# Many Small Fires or One Large One? — code / kod

Paper 64 of the series (H45, H48). DOI: 10.5281/zenodo.25279360
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. All scripts use the event and sequence functions of `dizi63.py` (Paper 63) unchanged.

| file | what it does | run time (2 cores) |
|---|---|---|
| `dizi64.py c` | sequences of n = 1…49 absorptions at fixed unmodulated dilution, coherent brane phases → `dizi64_c_cikti.txt`, `dizi64_c_tarama.npz` | about 2 min |
| `dizi64.py i` | the same with 48 sets of independent phases per length → `dizi64_i_cikti.txt`, `dizi64_i_tarama.npz` | about 15 min |
| `agirlik64.py` | one-event constants b, c, d, p, kT1 and the weighted-sum law against the scans (reads the two `.npz` files) | seconds |
| `ozet64.py` | additivity summary: n and sqrt(n/2) laws (reads the two `.npz` files) | seconds |
| `uzun64.py` | coherent coefficients up to n = 1000 and the dependence on the travel speed | about 1 min |
| `analitik64.py` | the two closed forms against the integration, up to omega = 10^4 | seconds |
| `gecis64.py` | amplitude test for coherent path-type sequences, n = 10…14 | seconds |
| `kontrol64.py` | the end-point sum rule of Paper 62 for one event at three travel speeds | seconds |

In the scripts the velocity of the axion is carried in the units of each event; the paper uses u = sqrt(3) a_i^2 (d alpha/dt), for which the free drift after the last absorption equals the exit value of u. In `agirlik64.py` the constants are printed as B, C, tau, d, P with b = B/tau, c = C, p = P tau, tau = sqrt(3) a_i^2.

Main results (toy model of Papers 62–63, matching prescription of Paper 62, unmodulated dilution X = 72.7514):

1. Weighted-sum law: alpha_f − alpha_0 = eta Σ w_i sin Δ_i with w_i = d + p[c^m + b(1 − c^m)/(1 − c)], m the number of later events; w_i − k_D1 = p (b + c − 1)(1 − c^m)/(1 − c). The law reproduces complete coherent sequences to 6e-4 (n = 1…49).
2. Approximate additivity: coherent k_D ≈ n k_D1 (0.1–0.8 % high), k_T = n k_T1 (to 5e-4); independent phases: rms = sqrt(n/2) times the one-event coefficient, to better than 1 % for the exact rms; a sample of 48 sets scatters around it (ratios 0.75–1.21).
3. Variant A (end point), fixed omega = 30: k_T peaks at 15.08 near 36 events and falls to 4.6 at 1000; with faster travel it approaches ln X/(4|N'|) = 17.43 (17.37 at n = 1000, omega = 10^4). For many small events and fast transfer k_D → 13.5 ln X = 57.88 (57.87 at n = 1000, omega = 10^4). The instantaneous-transfer approximation is not uniform in the number of events.
4. Variant B (path): k_T1 ≈ 26/(15|N'|) sqrt(2R/3)/omega, within 2 % for omega ≥ 300 and 1 % for omega = 1000 at the points examined; the coherent response grows over the whole range examined (factor 15 at 49 events, 80–90 at 1000, omega = 30). The prescription ends at n = 1446.
5. Independent phases, linear rms of F_iso − 1: variant A 35 eta (one event) → 9.7 eta (49 events); variant B 1.2 eta → 2.7 eta. At eta = 0.0185, 48 sets: variant A F_iso = 0.33–3.1 for two events (40/48 pass both curvature tests) and 0.63–1.56 for 49 (48/48); variant B 0.87–1.13.
6. Coherent phases at eta = 0.0185, eight phases: variant A F_iso = 0.14–6.2 at 49 events; variant B T = 0.9043–1.0957 at 12 events (8/8 pass) and 0.8997–1.1003 at 13 (6/8).

## Türkçe

Python 3, numpy ve scipy. Bütün betikler `dizi63.py` (Makale 63) dosyasındaki olay ve dizi fonksiyonlarını değiştirmeden kullanır.

| dosya | ne yapar | süre (2 çekirdek) |
|---|---|---|
| `dizi64.py c` | sabit modülasyonsuz seyrelmede n = 1…49 soğurmalı diziler, eşevreli zar evreleri → `dizi64_c_cikti.txt`, `dizi64_c_tarama.npz` | yaklaşık 2 dk |
| `dizi64.py i` | aynısı, her uzunlukta 48 bağımsız evre kümesiyle → `dizi64_i_cikti.txt`, `dizi64_i_tarama.npz` | yaklaşık 15 dk |
| `agirlik64.py` | tek olay sabitleri b, c, d, p, kT1 ve ağırlıklı toplam yasasının taramalarla karşılaştırılması (iki `.npz` dosyasını okur) | saniyeler |
| `ozet64.py` | toplanabilirlik özeti: n ve karekök(n/2) yasaları (iki `.npz` dosyasını okur) | saniyeler |
| `uzun64.py` | n = 1000'e kadar eşevreli katsayılar ve yol hızına bağlılık | yaklaşık 1 dk |
| `analitik64.py` | iki kapalı biçimin integrasyonla karşılaştırılması, omega = 10^4'e kadar | saniyeler |
| `gecis64.py` | eşevreli yol tipi dizilerde genlik sınaması, n = 10…14 | saniyeler |
| `kontrol64.py` | Makale 62'nin uç nokta toplam kuralı, tek olay, üç yol hızı | saniyeler |

Betiklerde aksiyonun hızı her olayın kendi birimlerinde taşınır; makalede u = karekök(3) a_i^2 (d alpha/dt) kullanılır ve bu seçimle son soğurmadan sonraki serbest kayma u'nun çıkış değerine eşittir. `agirlik64.py` sabitleri B, C, tau, d, P olarak yazar: b = B/tau, c = C, p = P tau, tau = karekök(3) a_i^2.

Başlıca sonuçlar (Makale 62–63'ün oyuncak modeli, Makale 62'nin eşleme reçetesi, modülasyonsuz seyrelme X = 72,7514):

1. Ağırlıklı toplam yasası: alpha_s − alpha_0 = eta Σ w_i sin Δ_i, w_i = d + p[c^m + b(1 − c^m)/(1 − c)], m sonraki olayların sayısı; w_i − k_D1 = p (b + c − 1)(1 − c^m)/(1 − c). Yasa, eşevreli tam dizileri 6e-4 içinde verir (n = 1…49).
2. Yaklaşık toplanabilirlik: eşevreli k_D ≈ n k_D1 (yüzde 0,1–0,8 fazla), k_T = n k_T1 (5e-4 içinde); bağımsız evrelerde RMS, tek olay katsayısının karekök(n/2) katıdır; tam RMS için yüzde birden iyi tutar, 48 kümelik örneklem bunun çevresinde saçılır (oranlar 0,75–1,21).
3. Varyant A (uç nokta), sabit omega = 30: k_T 36 olay dolayında 15,08 ile tepe yapar ve 1000 olayda 4,6'ya düşer; yol hızlandıkça ln X/(4|N'|) = 17,43'e yaklaşır (n = 1000, omega = 10^4'te 17,37). Çok sayıda küçük olay ve hızlı aktarımda k_D → 13,5 ln X = 57,88 (n = 1000, omega = 10^4'te 57,87). Anlık aktarım yaklaşımının doğruluğu olay sayısına bağlıdır.
4. Varyant B (yol): k_T1 ≈ 26/(15|N'|) karekök(2R/3)/omega; incelenen noktalarda omega ≥ 300 için yüzde iki, omega = 1000 için yüzde bir içinde. Eşevreli yanıt incelenen bütün aralıkta büyür (omega = 30'da 49 olayda 15 kat, 1000 olayda 80–90 kat). Reçete n = 1446'da biter.
5. Bağımsız evreler, F_izo − 1'in doğrusal RMS değeri: varyant A 35 eta (tek olay) → 9,7 eta (49 olay); varyant B 1,2 eta → 2,7 eta. eta = 0,0185'te 48 küme: varyant A'da iki olayda F_izo = 0,33–3,1 (48 kümenin 40'ı iki eğrilik sınamasını geçer), 49 olayda 0,63–1,56 (48/48); varyant B'de 0,87–1,13.
6. Eşevreli evreler, eta = 0,0185, sekiz evre: varyant A'da 49 olayda F_izo = 0,14–6,2; varyant B'de 12 olayda T = 0,9043–1,0957 (8/8 geçer), 13 olayda 0,8997–1,1003 (6/8).
