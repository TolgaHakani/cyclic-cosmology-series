# What Does One Absorption Hand to the Next? — code / kod

Paper 67 of the series (H45, H48). DOI: 10.5281/zenodo.25291920
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. Toy model of Papers 62–65 (V₀ = 1, a_i = 0.02, μ = 1/ω², ω = 30, f_α² = 1/18, f_ν = r f_α, N′ = −0.0615), sequences of n = 1, 4, 7, 13 absorptions at the fixed unmodulated dilution X⋆ = 72.7514 of Paper 64, every brane phase starting at rest, matchings M1 (axion velocity continuous) and M2 (whole charge to the axion) of Paper 65.

| file | what it does | run time (2 cores) |
|---|---|---|
| `dizi67.py i` | 48 sets of independent brane phases per row, both matchings, tangent equation; f_NL with the difference steps 5e-5 and 1e-4 → `dizi67_i_cikti.txt`, `dizi67_i_tarama.pkl` | about 12 min |
| `dizi67.py l` | linear regime, coherent phases, variants A and B → `dizi67_l_cikti.txt` | about 2 min |
| `yasa67.py` | one-event constants and the weighted-sum law of Paper 64 against complete sequences → `yasa67_cikti.txt` | about 2 min |
| `carpim67.py` | composition of one-event maps against the complete integration (M2) → `carpim67_cikti.txt` | seconds |
| `sonlu67.py` | one-event map of M2 on a logarithmic grid, moments of the infinitesimal response, finite-amplitude relations → `sonlu67_cikti.txt` | about 20 min |
| `capraz67.py` | share of the pairs that straddle the unstable phase in V_D and V_L (one event) → `capraz67_cikti.txt` | about 3 min |
| `moment67.py` | sample moments of the scan → `moment67_cikti.txt` | seconds |
| `adim67.py` | difference-step control for two sets with extreme f_NL → `adim67_cikti.txt` | seconds |
| `tablo67.py en\|tr [dir]` | formats the tables of the paper from the outputs | seconds |
| `dizi67_v1.py`, `dizi67_v1_i_cikti.txt` | first version of the scan (difference step 2e-3), kept for the record; its extreme f_NL values are not converged | — |

`sonlu67.py`, `yasa67.py`, `carpim67.py`, `capraz67.py`, `moment67.py`, `adim67.py` and `tablo67.py` read `dizi67_i_tarama.pkl` (release scales and scan results), which is included; `python3 dizi67.py i` regenerates it.

Main results:

1. M2 hands on the phase only. The largest rescaled exit velocity is below 3e-13 in every M2 row at finite modulation (7–450 under M1). Composing one-event maps reproduces the complete integration to eight digits in J, T and α_f − α₀ (five sets).
2. Linear regime (η = 2e-5, coherent). M1: the weighted-sum law reproduces the sequences to 1.0002–1.0008 (A; fixed phase, r = 1, 0.3), n·k_D1 is high by 0.3–0.8 %. M2: k_D = n·d to 2e-4 (A) and 5e-5 (B). Variant A, n = 1, 4, 7, 13: k_D(M1) = 32.905, 48.151, 52.433, 55.761; k_D(M2) = 15.987, 13.480, 13.132, 13.075; ratio 2.06 → 4.26. Variant B: M1 0.7972, 2.5968, 3.8191, 5.6187; M2 0.008126, 0.03262, 0.05731, 0.10711. k_T is the same for both matchings.
3. The linear range shrinks with r: for r = 0.1, one event, variant A, k_D exceeds the law by 1.7 % (M1) and 1.1 % (M2) at η = 2e-5, by 0.17 % and 0.11 % at 2e-6.
4. Exact moments under M2 for independent uniform brane phases: E[J_n] = 1, E[J_n²] = E[j²]ⁿ, E[(L′_n)²] = E[ℓ′²] Σ_{k<n} E[j²]^k. E[j²] − 1 at r = 0.03: 3.19e12, 6.987, 0.0575, 0.00155 (n = 1, 4, 7, 13); at r = 0.1: 4.054, 2.66e-3, 6.40e-4, 1.74e-4. For r = 0.1, n = 13: s.d. of J 0.0476 (sample of 48: 0.0485), rms of T − 1 0.0645 (sample 0.0648).
5. Finite amplitude (σ_α = 7.45e-4): h′ = h + D(u+h) − D(u); E[h_n²] = h² + Σ PᵏC_D, E[(ΔL_n)²] = Σ PᵏC_ℓ. r = 0.03: V_D = 0.00399, 0.01789, 0.05198, 0.01950 and √V_L = 0.0231, 0.4163, 0.5791, 0.5223 (n = 1, 4, 7, 13). r = 0.1, n = 1: V_D = 0.695, V_L = 0.417. r = 0.1, n = 13: V_D = 2.2663e-3 (infinitesimal 2.2662e-3). Step estimate for one event at r = 0.03: V_D ≃ 2D⋆²/(π^{3/2}σ_α) = 3.85e-3.
6. One event: the pairs that straddle the unstable phase give 99.4 % of V_D and 37 % of V_L at r = 0.03 (95 % and 41 % at r = 0.1).
7. Scan (48 sets per row, η = 0.0185, variant A): sets passing both curvature tests for n = 13: 47 (fixed phase); 47/46 (M1/M2, r = 1); 46/45 (0.3); 42/42 (0.1); 29/31 (0.03). n = 7, r = 0.1: 28/23, with 17/20 failures of the amplitude test, 4/5 of the f_NL test, 1/0 of both. M2 does not systematically widen the window.
8. Difference step: with h = 2e-3 one extreme f_NL was 2255, converged value 334.94; the counts of passing sets are the same for h = 5e-5, 1e-4 and 2e-3 in every row.

## Türkçe

Python 3, numpy ve scipy. Makale 62–65'in oyuncak modeli (V₀ = 1, a_i = 0,02, μ = 1/ω², ω = 30, f_α² = 1/18, f_ν = r f_α, N′ = −0,0615); Makale 64'ün sabit modülasyonsuz seyrelmesi X⋆ = 72,7514 altında n = 1; 4; 7; 13 soğurmalık diziler; her zar evresi başlangıçta durgun; Makale 65'in M1 (aksiyon evresinin hızı sürekli) ve M2 (yükün tamamı aksiyona) eşlemeleri.

| dosya | ne yapar | süre (2 çekirdek) |
|---|---|---|
| `dizi67.py i` | satır başına 48 bağımsız zar evresi kümesi, iki eşleme, teğet denklem; f_NL 5e-5 ve 1e-4 fark adımlarıyla → `dizi67_i_cikti.txt`, `dizi67_i_tarama.pkl` | yaklaşık 12 dk |
| `dizi67.py l` | doğrusal rejim, eşevreli zarlar, A ve B varyantları → `dizi67_l_cikti.txt` | yaklaşık 2 dk |
| `yasa67.py` | tek olay sabitleri ve Makale 64'ün ağırlıklı toplam yasasının tam dizilerle karşılaştırılması → `yasa67_cikti.txt` | yaklaşık 2 dk |
| `carpim67.py` | tek olay aktarım haritalarının bileşkesinin tam tümlemeyle karşılaştırılması (M2) → `carpim67_cikti.txt` | saniyeler |
| `sonlu67.py` | M2'nin tek olay aktarım haritası (logaritmik ızgara), sonsuz küçük tepkinin momentleri, sonlu genlik bağıntıları → `sonlu67_cikti.txt` | yaklaşık 20 dk |
| `capraz67.py` | kararsız evre değerinin iki yanına düşen çiftlerin V_D ve V_L içindeki payı (tek olay) → `capraz67_cikti.txt` | yaklaşık 3 dk |
| `moment67.py` | taramanın örnek momentleri → `moment67_cikti.txt` | saniyeler |
| `adim67.py` | uç f_NL değerli iki küme için fark adımı denetimi → `adim67_cikti.txt` | saniyeler |
| `tablo67.py en\|tr [klasör]` | makalenin tablolarını çıktılardan biçimler | saniyeler |
| `dizi67_v1.py`, `dizi67_v1_i_cikti.txt` | taramanın ilk sürümü (fark adımı 2e-3), kayıt için tutulmuştur; uç f_NL değerleri yakınsamamıştır | — |

`sonlu67.py`, `yasa67.py`, `carpim67.py`, `capraz67.py`, `moment67.py`, `adim67.py` ve `tablo67.py`, arşivde bulunan `dizi67_i_tarama.pkl` dosyasını (bırakma ölçekleri ve tarama sonuçları) okur; `python3 dizi67.py i` onu yeniden üretir.

Başlıca sonuçlar:

1. M2 yalnızca evre değerini devreder. Yeniden ölçeklenmiş en büyük çıkış hızı sonlu modülasyondaki her M2 satırında 3e-13'ün altındadır (M1'de 7–450). Tek olay aktarım haritalarının bileşkesi tam tümlemeyi J, T ve α_f − α₀'da sekiz basamakta yeniden üretir (beş küme).
2. Doğrusal rejim (η = 2e-5, eşevreli). M1: ağırlıklı toplam yasası dizileri 1,0002–1,0008 oranında verir (A; sabit evre, r = 1; 0,3), n·k_D1 %0,3–0,8 yüksektir. M2: k_D = n·d; uyum 2e-4 (A) ve 5e-5 (B). A varyantı, n = 1; 4; 7; 13: k_D(M1) = 32,905; 48,151; 52,433; 55,761; k_D(M2) = 15,987; 13,480; 13,132; 13,075; oran 2,06 → 4,26. B varyantı: M1 0,7972; 2,5968; 3,8191; 5,6187; M2 0,008126; 0,03262; 0,05731; 0,10711. k_T iki eşlemede aynıdır.
3. Doğrusal aralık r ile daralır: r = 0,1, tek olay, A varyantında k_D yasayı η = 2e-5'te %1,7 (M1) ve %1,1 (M2), 2e-6'da %0,17 ve %0,11 aşar.
4. M2 altında bağımsız düzgün zar evreleri için kesin momentler: E[J_n] = 1, E[J_n²] = E[j²]ⁿ, E[(L′_n)²] = E[ℓ′²] Σ_{k<n} E[j²]^k. r = 0,03'te E[j²] − 1: 3,19e12; 6,987; 0,0575; 0,00155 (n = 1; 4; 7; 13); r = 0,1'de: 4,054; 2,66e-3; 6,40e-4; 1,74e-4. r = 0,1, n = 13: J'nin standart sapması 0,0476 (48'lik örnekte 0,0485), T − 1'in RMS'i 0,0645 (örnekte 0,0648).
5. Sonlu genlik (σ_α = 7,45e-4): h′ = h + D(u+h) − D(u); E[h_n²] = h² + Σ PᵏC_D, E[(ΔL_n)²] = Σ PᵏC_ℓ. r = 0,03: V_D = 0,00399; 0,01789; 0,05198; 0,01950 ve √V_L = 0,0231; 0,4163; 0,5791; 0,5223 (n = 1; 4; 7; 13). r = 0,1, n = 1: V_D = 0,695, V_L = 0,417. r = 0,1, n = 13: V_D = 2,2663e-3 (sonsuz küçük 2,2662e-3). r = 0,03 ve tek olay için basamak kestirimi: V_D ≃ 2D⋆²/(π^{3/2}σ_α) = 3,85e-3.
6. Tek olay: kararsız evre değerinin iki yanına düşen çiftler r = 0,03'te V_D'nin %99,4'ünü, V_L'nin %37'sini verir (r = 0,1'de %95 ve %41).
7. Tarama (satır başına 48 küme, η = 0,0185, A varyantı): n = 13'te iki eğrilik sınamasını geçen küme sayısı: 47 (sabit evre); 47/46 (M1/M2, r = 1); 46/45 (0,3); 42/42 (0,1); 29/31 (0,03). n = 7, r = 0,1: 28/23; genlik sınamasında 17/20, f_NL sınamasında 4/5, ikisinde birden 1/0 başarısız. M2 pencereyi sistematik olarak genişletmez.
8. Fark adımı: h = 2e-3 ile bir uç f_NL değeri 2255 çıkmıştı, yakınsamış değer 334,94; geçen küme sayıları h = 5e-5, 1e-4 ve 2e-3 için her satırda aynıdır.
