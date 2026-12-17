# Who Carries the Charge? — code / kod

Paper 69 of the series (H45, H48). DOI: 10.5281/zenodo.25321455
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy, scipy and sympy. The five-brane transition model of Paper 68 with a dynamical dilaton, K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = λZ²ψ² + Aψ^p e^(−τZ) + B e^(−aS) (τ = 400, p = 4, A = 1/(200e⁴), q = 1/2, a = 6, B = 1e-7), studied here mainly with λ = 0. Angles α = aσ, ν = τu, ϑ = p·arg ψ; the potential depends on Θ = α − ν + ϑ only: V = V_rad + Λ cos Θ. Two exact shifts, A (δα = δν) and B (δν = δϑ), with charges Q_A = p_α + p_ν, Q_B = p_ϑ + p_ν.

| file | what it does | run time |
|---|---|---|
| `tam68.py` | the model of Paper 68, used as a module (K, W, potentials, metric, equations of motion generated symbolically) | — |
| `kilit69.py` | symbolic check of 𝒜³Θ' = D(p_α − p*), of the energy minimum and of the locked share; friction on Θ only; Hubble friction alone → `kilit69_cikti.txt` | 3 min |
| `tara69.py` | the eighteen six-field runs (ρ_i × ẋ_i × Θ_i) → `tara69_cikti.txt` | 1 min |
| `aktarim69.py`, `aktarim69_fn.py` | (a) double integral against the full dynamics; (b) Θ_i = π/2: actual momentum, central-difference response, two errors; (c) λ ≠ 0: charges against source integrals → `aktarim69_cikti.txt` | 4 min |
| `uzun69.py` | runs from rest followed for about two e-folds until the interference potential has switched off; momenta at x = 0.04 and 0.05 → `uzun69_cikti.txt` | 2 min |
| `gecis69.py` | zeros of p_α − p* in the eighteen runs → `gecis69_cikti.txt` | 2 min |
| `kir69.py` | the polynomial term, λ = 0; 1e-4; 1e-2; 1 → `kir69_cikti.txt` | 3 min |

Main results:

1. Inertias I_α = 2/(aΔ)², I_ν = 4q/(Δτ²), I_ϑ = 2ρ²/p², mixing k = 4aqx/τ. Exact: 𝒜³Θ' = D(p_α − p*), D = 1/I_α + (1−k)²/I_ν + 1/I_ϑ, p* = [(1−k)Q_A/I_ν + (Q_A−Q_B)/I_ϑ]/D; E_rot = E_min + D(p_α − p*)²/(2𝒜³) (instantaneous minimum at fixed charges). For Q_A = Q_B = Q, k = 0, Δ = 1 the locked share p*/Q is 0.989878; 0.499944; 0.082567; 0.000899 at |ψ| = 0.1; 0.01; 0.003; 0.0003; half transfer at |ψ| = 0.010001.
2. Friction on Θ only: the locked share is reached to six digits (also 1.399370 and 0.469728 for k = 0.3). Hubble friction alone, constant coefficients, m_Θ/H = 8.99: max|Θ−π|·𝒜^(3/2) within (0.80–1.04)e-2, max|p_α−p*|·𝒜^(−3/2)/Q within 0.81–1.16 over 3.9 e-folds.
3. Eighteen six-field runs (λ = 0): both charges conserved to better than 3e-12; no sustained locking. Θ_i = π: p_α/Q at most 3.44e-5 at a first crossing and 2.284e-3 at t = 1e5; no zero of p_α − p*. Θ_i = π/2, ρ_i = 0.1: actual momentum 31.6188 Q at t = 1e5 (present at zero charge), linear response χ_α = 4.6926e-6; p_α = p* once in each of the three runs, at t = 310.28557; 298.88708; 263.72190, after which the momentum departs (ε_lock = 30.63; 36.97; 4.75 at the end).
4. Double integral p_α/Q ≃ ∫dt′ 𝒜³Λ ∫dt″ (1−k)/(𝒜³I_ν): agrees with the nine Θ_i = π runs to 5.5e-4 or better. Constant coefficients: p_α/Q = (p*/Q)[1 − cos(m_Θ t)].
5. Runs from rest until the interaction has switched off: frozen p_α/Q = 2.2840e-3 (ρ_i = 0.1), 0.111077 (0.01), 8.7115e-4 (0.003); initial locked shares 0.990; 0.500; 0.083; the same values on the surface x = 0.05; double integral within 0.055 %, 4.8 %, 0.3 %. Charges conserved to 2e-8 (ρ_i = 0.1) and 4e-12.
6. λ ≠ 0: both charges broken. Examples (Q_A/Q0, Q_B/Q0): ρ_i = 0.1, ẋ_i = −5e-6: λ = 1e-2: 0.74164, 0.81134; λ = 1: −0.01855, +0.00656; ẋ_i = −1e-6, λ = 1e-2 (t = 2e4): −1.01246, −0.38888 with p_ϑ/Q0 = 0.62373 (angular momentum of the phase of ψ in units of the initial charge). p_α/Q0 below 3e-3 in all rows. Changes equal the source integrals to 4e-14 Q0.

The momentum fractions computed here are not the response of the final phase to the initial phase; the choice between the matchings M1 and M2 of Paper 65 remains open.

## Türkçe

Python 3; numpy, scipy ve sympy. Makale 68'in dinamik dilatonlu beş-zar geçiş modeli, K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = λZ²ψ² + Aψ^p e^(−τZ) + B e^(−aS) (τ = 400, p = 4, A = 1/(200e⁴), q = 1/2, a = 6, B = 1e-7); burada esas olarak λ = 0 ile incelenir. Açılar α = aσ, ν = τu, ϑ = p·arg ψ; potansiyel yalnızca Θ = α − ν + ϑ açısına bağlıdır: V = V_rad + Λ cos Θ. İki tam kaydırma, A (δα = δν) ve B (δν = δϑ); yükler Q_A = p_α + p_ν, Q_B = p_ϑ + p_ν.

| dosya | ne yapar | süre |
|---|---|---|
| `tam68.py` | Makale 68'in modeli, modül olarak kullanılır (simgesel olarak üretilen K, W, potansiyeller, metrik, hareket denklemleri) | — |
| `kilit69.py` | 𝒜³Θ' = D(p_α − p*) bağıntısının, enerji minimumunun ve kilitli payın simgesel denetimi; yalnız Θ üzerine sürtünme; tek başına Hubble sürtünmesi → `kilit69_cikti.txt` | 3 dk |
| `tara69.py` | on sekiz altı alanlı koşu (ρ_i × ẋ_i × Θ_i) → `tara69_cikti.txt` | 1 dk |
| `aktarim69.py`, `aktarim69_fn.py` | (a) çift integralin tam dinamikle karşılaştırılması; (b) Θ_i = π/2: gerçek momentum, merkezi farkla yanıt, iki hata; (c) λ ≠ 0: yükler ve kaynak integralleri → `aktarim69_cikti.txt` | 4 dk |
| `uzun69.py` | durgun başlayan koşuların, girişim potansiyeli kapanana kadar yaklaşık iki e-kat izlenmesi; x = 0,04 ve 0,05 yüzeylerinde momentumlar → `uzun69_cikti.txt` | 2 dk |
| `gecis69.py` | on sekiz koşuda p_α − p* sıfırları → `gecis69_cikti.txt` | 2 dk |
| `kir69.py` | polinom terimi, λ = 0; 1e-4; 1e-2; 1 → `kir69_cikti.txt` | 3 dk |

Başlıca sonuçlar:

1. Ataletler I_α = 2/(aΔ)², I_ν = 4q/(Δτ²), I_ϑ = 2ρ²/p², karışım k = 4aqx/τ. Tam bağıntı: 𝒜³Θ' = D(p_α − p*), D = 1/I_α + (1−k)²/I_ν + 1/I_ϑ, p* = [(1−k)Q_A/I_ν + (Q_A−Q_B)/I_ϑ]/D; E_rot = E_min + D(p_α − p*)²/(2𝒜³) (sabit yüklerde anlık minimum). Q_A = Q_B = Q, k = 0, Δ = 1 için kilitli pay p*/Q: |ψ| = 0,1; 0,01; 0,003; 0,0003 değerlerinde 0,989878; 0,499944; 0,082567; 0,000899; yarı aktarım |ψ| = 0,010001.
2. Yalnız Θ üzerine sürtünme: kilitli paya altı basamakta ulaşılır (k = 0,3 için 1,399370 ve 0,469728). Tek başına Hubble sürtünmesi, sabit katsayılar, m_Θ/H = 8,99: 3,9 e-kat boyunca max|Θ−π|·𝒜^(3/2) (0,80–1,04)e-2 aralığında, max|p_α−p*|·𝒜^(−3/2)/Q 0,81–1,16 aralığında.
3. On sekiz altı alanlı koşu (λ = 0): iki yük 3e-12 değerinden daha iyi korunur; kalıcı kilitlenme yok. Θ_i = π: p_α/Q ilk sınır geçişinde en çok 3,44e-5, t = 1e5 anında en çok 2,284e-3; p_α − p* sıfırdan geçmez. Θ_i = π/2, ρ_i = 0,1: t = 1e5 anında gerçek momentum 31,6188 Q (sıfır yükte de var), doğrusal yanıt χ_α = 4,6926e-6; üç koşunun her birinde p_α = p* bir kez sağlanır: t = 310,28557; 298,88708; 263,72190; sonra momentum uzaklaşır (sonda ε_lock = 30,63; 36,97; 4,75).
4. Çift integral p_α/Q ≃ ∫dt′ 𝒜³Λ ∫dt″ (1−k)/(𝒜³I_ν): Θ_i = π olan dokuz koşuyla 5,5e-4 veya daha iyi uyuşur. Sabit katsayılar: p_α/Q = (p*/Q)[1 − cos(m_Θ t)].
5. Durgun başlayıp etkileşim kapanana kadar süren koşular: donmuş p_α/Q = 2,2840e-3 (ρ_i = 0,1); 0,111077 (0,01); 8,7115e-4 (0,003); başlangıçtaki kilitli paylar 0,990; 0,500; 0,083; x = 0,05 yüzeyinde aynı değerler; çift integral %0,055; %4,8; %0,3 içinde. Yükler 2e-8 (ρ_i = 0,1) ve 4e-12 düzeyinde korunur.
6. λ ≠ 0: her iki yükün korunumu da bozulur. Örnekler (Q_A/Q0; Q_B/Q0): ρ_i = 0,1, ẋ_i = −5e-6: λ = 1e-2: 0,74164; 0,81134; λ = 1: −0,01855; +0,00656; ẋ_i = −1e-6, λ = 1e-2 (t = 2e4): −1,01246; −0,38888 ve p_ϑ/Q0 = 0,62373. Bütün satırlarda p_α/Q0 3e-3 değerinin altında. Değişimler kaynak integralleriyle 4e-14 Q0 içinde aynı.

Burada hesaplanan momentum kesirleri, son evre değerinin başlangıç evre değerine yanıtı değildir; Makale 65'in M1 ve M2 eşlemeleri arasındaki seçim açık kalmaktadır.
