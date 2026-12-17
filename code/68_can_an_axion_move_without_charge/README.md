# Can an Axion Move Without Carrying Charge? — code / kod

Paper 68 of the series (H45, H48). DOI: 10.5281/zenodo.25319757
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy, scipy and sympy. The small-instanton transition model of Paper 66 (Borisov–Buchbinder–Ovrut: W₀ = λZ²ψ² + Aψ^p e^(−τZ), λ = 1, τ = 400, p = 4, A = 1/(200e⁴)) with a dynamical dilaton: K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = W₀ + B e^(−aS); S = s + iσ, Z = x + iu, α = aσ; Δ = 2s − 4qx²; benchmark Δ_i = 1, q = 1/2, a = 6. Full N = 1 supergravity potential and a rigid form K^{IJ̄}W_I W̄_J̄; six real fields with gravity.

| file | what it does | run time |
|---|---|---|
| `tam68.py` | the model as a module: K, W, both potentials, metric, Christoffel symbols and equations of motion generated symbolically; run alone it gives the crossings for B = 0 and the comparison point → `tam68_cikti.txt` | 10 s |
| `butce68.py` | closed-form torques against the derivatives of the potential; circle of initial phases for three B; charge budgets; evolution after the first crossing → `butce68_cikti.txt` | 2 min |
| `harmonik68.py` | first harmonics from sixteen initial phases (no finite difference); superpotential terms and interference amplitude at the initial point → `harmonik68_cikti.txt` | 1 min |
| `modul68.py` | local relative modulation along the trajectory; composition of the potential at the initial point → `modul68_cikti.txt` | 1 min |
| `simetri68.py` | joint shift charge near the instanton branch, λ = 0 and λ = 1 → `simetri68_cikti.txt` | 20 s |
| `on68.py` | first estimate with a frozen dilaton on the trajectory of Paper 66 (uses `gecis66.py`, included) → `on68_cikti.txt` | 10 s |
| `tam68_v1.py` | first version with the normalisation Δ_i = 2, q = 1, a = 3, W₀·√2; same t_c and Δα_c → `tam68_v1_cikti.txt` | 10 s |

Main results:

1. Kinetic term: L = Δ̇²/(4Δ²) + (σ̇ − 4qxu̇)²/Δ² + (2q/Δ)(ẋ² + u̇²) + |ψ̇|². Momenta: P_σ = 2𝒜³(σ̇ − 4qxu̇)/Δ², P_u = 4q𝒜³u̇/Δ − 4qxP_σ. Identity: Δα = 4aq∫x du + (a/2)∫Δ²P_σ/𝒜³ dt. The kinetic relation is known from the potential-free theory (Copeland, Ellison, Lukas, Roberts 2006, their Eq. (12)).
2. B = 0, P_σ = 0: first crossing of x = 0 at t_c = 3622.847 (full), 3627.682 (rigid); Δα_c = 9.16680e-4 (full), 9.17147e-4 (rigid), equal to 4aq∫x du within 4e-17; P_σ stays zero to 1e-21. Frozen-dilaton estimate 9.17057e-4. Width of the perturbation in Paper 62: 7.45e-4 (ratio 1.23). J_c = 1 exactly.
3. With the condensate (first order in B, sixteen phases): full, Δα_c − D₀ = B(4.80107 sin α_i + 0.17822 cos α_i), so J_c − 1 = B(4.80107 cos α_i − 0.17822 sin α_i), amplitude 4.8044|B|; rigid 6.71812 and 0.08905, amplitude 6.7187|B|. P_σ,c = B(8.18293e-4 sin α_i + 1.4309e-5 cos α_i) (full). Geometric part of the leading coefficient 0.50831, momentum part 4.29276 (full).
4. Comparison point B = 1e-7, α_i = π/2: total 9.171602542e-4 (full), 9.178186953e-4 (rigid); momentum part 4.292951e-7, 5.720891e-7; P_σ,c = 8.1834182e-11, 1.0923025e-10 (25 % smaller in the full calculation).
5. Torque: rigid −4a²xΔ𝒜³ Im(Ḡ W₀,Z), zero at x = 0; full 2a𝒜³e^K Im(Ḡ C_F), C_F = (aΔ − 2 + |ψ|²)W₀ + ψW₀,ψ − 2axΔW₀,Z, non-zero at x = 0 in general. Both agree with the symbolically generated derivatives to 13 digits.
6. Modulation at the initial point, B = 1e-6: |W₀| = 4.9428e-8, |B e^(−aS)| = 4.8178e-8 (ratio 0.9747); relative interference amplitude 7.872e-5 (full), 1.0494e-4 (rigid); |W₀,ψ|² is 99.84 % of the rigid potential. Along the path the ratio grows: 1.15e-3 at t = 3000, up to 1.2e-2 at t ≈ 3559 (full), while the absolute amplitude falls.
7. Joint shift: with λ = 0 the charge Q = P_σ/a + P_u/τ is conserved to 1e-26 while P_σ/a = −3.37e-14 and P_u/τ = +3.37e-14 are exchanged (instanton-branch data, t = 3000, full); with λ = 1 it changes by 1e-7 there and by 1.22e-8 in the transition model.
8. After the first crossing (B = 1e-7, α_i = π/2, full): P_σ = 8.18e-11, −2.52e-10, −1.39e-11 and displacement 9.17e-4, 7.96e-3, −1.23e-2 at successive crossings; no final state. Dilaton: Δ changes by +0.07 % (full), −0.40 % (rigid) to the first crossing; smallest Δ up to t = 4e4 is 0.827 and 0.747.

## Türkçe

Python 3; numpy, scipy ve sympy. Makale 66'nın küçük instanton geçiş modeli (Borisov–Buchbinder–Ovrut: W₀ = λZ²ψ² + Aψ^p e^(−τZ), λ = 1, τ = 400, p = 4, A = 1/(200e⁴)), dinamik dilatonla: K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = W₀ + B e^(−aS); S = s + iσ, Z = x + iu, α = aσ; Δ = 2s − 4qx²; karşılaştırma seçimi Δ_i = 1, q = 1/2, a = 6. Tam N = 1 süperkütleçekim potansiyeli ve katı biçim K^{IJ̄}W_I W̄_J̄; altı gerçek alan ve kütleçekim.

| dosya | ne yapar | süre |
|---|---|---|
| `tam68.py` | modül olarak model: simgesel olarak üretilen K, W, iki potansiyel, metrik, Christoffel simgeleri ve hareket denklemleri; tek başına çalıştırıldığında B = 0 geçişleri ve karşılaştırma noktası → `tam68_cikti.txt` | 10 sn |
| `butce68.py` | kapalı tork biçimlerinin potansiyelin türevleriyle karşılaştırılması; üç B için başlangıç evreleri çemberi; yük bütçeleri; ilk geçişten sonraki evrim → `butce68_cikti.txt` | 2 dk |
| `harmonik68.py` | on altı başlangıç evresinden birinci harmonikler (sonlu fark yok); başlangıç noktasında süperpotansiyel terimleri ve girişim genliği → `harmonik68_cikti.txt` | 1 dk |
| `modul68.py` | yörünge boyunca yerel göreli modülasyon; başlangıç noktasında potansiyelin bileşimi → `modul68_cikti.txt` | 1 dk |
| `simetri68.py` | instanton dalı yakınında ortak kaydırma yükü, λ = 0 ve λ = 1 → `simetri68_cikti.txt` | 20 sn |
| `on68.py` | Makale 66 yörüngesinde donuk dilatonla ilk kestirim (arşivdeki `gecis66.py` betiğini kullanır) → `on68_cikti.txt` | 10 sn |
| `tam68_v1.py` | Δ_i = 2, q = 1, a = 3, W₀·√2 normalleştirmesiyle ilk sürüm; aynı t_c ve Δα_c → `tam68_v1_cikti.txt` | 10 sn |

Başlıca sonuçlar:

1. Kinetik terim: L = Δ̇²/(4Δ²) + (σ̇ − 4qxu̇)²/Δ² + (2q/Δ)(ẋ² + u̇²) + |ψ̇|². Momentumlar: P_σ = 2𝒜³(σ̇ − 4qxu̇)/Δ², P_u = 4q𝒜³u̇/Δ − 4qxP_σ. Özdeşlik: Δα = 4aq∫x du + (a/2)∫Δ²P_σ/𝒜³ dt. Kinetik bağıntı potansiyelsiz kuramdan bilinmektedir (Copeland, Ellison, Lukas, Roberts 2006, (12) numaralı denklem).
2. B = 0, P_σ = 0: x = 0'ın ilk geçişi t_c = 3622,847 (tam), 3627,682 (katı); Δα_c = 9,16680e-4 (tam), 9,17147e-4 (katı); 4aq∫x du ile 4e-17 içinde aynı; P_σ 1e-21 düzeyinde sıfır kalır. Donuk dilaton kestirimi 9,17057e-4. Makale 62'deki pertürbasyon genişliği 7,45e-4 (oran 1,23). J_c = 1 tam olarak.
3. Yoğuşmayla (B'de birinci mertebe, on altı evre): tam, Δα_c − D₀ = B(4,80107 sin α_i + 0,17822 cos α_i), yani J_c − 1 = B(4,80107 cos α_i − 0,17822 sin α_i), genlik 4,8044|B|; katı 6,71812 ve 0,08905, genlik 6,7187|B|. P_σ,c = B(8,18293e-4 sin α_i + 1,4309e-5 cos α_i) (tam). Baskın katsayının geometrik payı 0,50831, momentum payı 4,29276 (tam).
4. Karşılaştırma noktası B = 1e-7, α_i = π/2: toplam 9,171602542e-4 (tam), 9,178186953e-4 (katı); momentum payı 4,292951e-7; 5,720891e-7; P_σ,c = 8,1834182e-11; 1,0923025e-10 (tam hesapta %25 daha küçük).
5. Tork: katı −4a²xΔ𝒜³ Im(Ḡ W₀,Z), x = 0'da sıfır; tam 2a𝒜³e^K Im(Ḡ C_F), C_F = (aΔ − 2 + |ψ|²)W₀ + ψW₀,ψ − 2axΔW₀,Z, x = 0'da genel olarak sıfır değil. İkisi de simgesel olarak üretilmiş türevlerle 13 basamakta uyuşur.
6. Başlangıç noktasında modülasyon, B = 1e-6: |W₀| = 4,9428e-8, |B e^(−aS)| = 4,8178e-8 (oran 0,9747); göreli girişim genliği 7,872e-5 (tam), 1,0494e-4 (katı); |W₀,ψ|² katı potansiyelin %99,84'ü. Oran yol boyunca büyür: t = 3000'de 1,15e-3, t ≈ 3559'da 1,2e-2'ye kadar (tam); mutlak genlik ise düşer.
7. Ortak kaydırma: λ = 0 iken Q = P_σ/a + P_u/τ yükü 1e-26 duyarlıkla korunur; P_σ/a = −3,37e-14 ve P_u/τ = +3,37e-14 alışverişi olur (instanton dalı verisi, t = 3000, tam); λ = 1 iken orada 1e-7, geçiş modelinde 1,22e-8 değişir.
8. İlk geçişten sonra (B = 1e-7, α_i = π/2, tam): ardışık geçişlerde P_σ = 8,18e-11; −2,52e-10; −1,39e-11 ve kayma 9,17e-4; 7,96e-3; −1,23e-2; son durum yok. Dilaton: Δ ilk geçişe kadar +%0,07 (tam), −%0,40 (katı) değişir; t = 4e4'e kadar en küçük Δ 0,827 ve 0,747.
