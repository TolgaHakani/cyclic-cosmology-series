# Does the Phase Freeze When the Momentum Freezes? — code / kod

Paper 70 of the series (H45, H48). DOI: 10.5281/zenodo.25323646
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy, scipy and sympy. The symmetric five-brane transition model of Paper 69 (no polynomial term): K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = Aψ^p e^(−τZ) + B e^(−aS) (τ = 400, p = 4, A = 1/(200e⁴), q = 1/2, a = 6). Angles α = aσ, ν = τu, ϑ = p·arg ψ; invariant angle Θ = α − ν + ϑ. Quantity computed: the transfer of the initial phase, J = ∂α_f/∂α_i.

| file | what it does | run time |
|---|---|---|
| `tam68.py` | the model of Paper 68, used as a module | — |
| `f70.py` | shared functions: runs with zero angular momenta, geometric and direct parts of the displacement, Fourier sums | — |
| `ilk70.py` | (a) invariance of F under the two shifts and periodicity; (b) harmonics of F(Θ_i) at the first boundary crossing, 16 phases, B = 1e-7 and 1e-8; (c) the double integral → `ilk70_cikti.txt` | 3 min |
| `uzun70.py rho_i [B]` | runs from rest with 64 phases; F at fixed times and on the surfaces x = 0.04, 0.05; convergence with 16, 32, 64 phases → `uzun70_<rho_i>_cikti.txt`, `uzun70_<rho_i>_B1e-08_cikti.txt` | 1–2 min each |
| `suruk70.py` | exact identity F = ∫C p_α/𝒜³ dt, frozen-momentum form, sign change of C, dependence on B → `suruk70_cikti.txt` | 4 min |

Main results:

1. Two shifts ⇒ α_f − α_i = F(Θ_i), J = 1 + F′(Θ_i); ⟨J⟩ = 1 exactly over the initial angle, ⟨J²⟩ − 1 = ⟨F′²⟩ = ½Σn²(c_n² + s_n²). Numerical test at a first crossing (ρ_i = 0.1, ẋ_i = −5e-6, B = 1e-7): F = 4.259346184104e-9 unchanged to 3e-21 under shift A, shift B, α_i → α_i + 2π and the same Θ_i built from the other angles; a different Θ_i changes it by 7.6e-10.
2. Zero charges: α′ = C p_α/𝒜³ with C = 1/I_α − k(1−k)/I_ν = 18Δ² − 2400 xΔ(1 − 0.03x); C = 0 where Δ = (400/3)x(1 − 0.03x) (x = 0.00750 for Δ = 1). First iteration: F ≃ 𝒮 sin Θ_i, 𝒮 = ∫dt′ C/𝒜³ ∫dt″ 𝒜³Λ.
3. First crossing, B = 1e-7: s1/B = 5.061729e-2 (ρ_i = 0.1, ẋ_i = −5e-6; geometric −1.16853e-2, direct +6.23026e-2); 4.105932e-6 and 1.026487e-4 (ρ_i = 0.01; ẋ_i = −5e-6, −1e-6); 3.325487e-8 and 8.313752e-7 (ρ_i = 0.003). Same ratios at B = 1e-8 to better than 4.2e-6. Double integral: 1.6e-5 (first row), 4.1e-8 or better (others). ρ_i = 0.1, ẋ_i = −1e-6: no crossing within t = 2e4.
4. From rest, B = 1e-7, 64 phases: the momentum freezes, the phase response does not. ρ_i = 0.01: P1 (p_α) = 3.035359e-13 at t = 5e7 and 1e8, while J(0) − 1 = 2.3085e-4 → 9.5814e-4. On x = 0.05: J(0) − 1; J(π) − 1 = −1.70091e-5; +1.70149e-5 (ρ_i = 0.1), +1.05033e-3; −1.87299e-3 (0.01), +1.28771e-5; −1.29418e-5 (0.003); ⟨J²⟩ − 1 = 1.447e-10; 1.097e-6; 8.33e-11.
5. Checks: identity F = ∫C p_α/𝒜³ dt to 6e-12; frozen form (t_d = 5e7) to 6e-10; C changes sign at t = 8301, x = 0.007502 (ρ_i = 0.1 run); 32 and 64 phases agree to seven digits.
6. Same surface x = 0.05 at B = 1e-8: ρ_i = 0.01: s1 = −7.30203e-4 (sign reversed; geometric −4.41450e-3, direct +3.68429e-3), J(0) − 1 = −1.08826e-3, J(π) − 1 = +4.01065e-4; ρ_i = 0.003: s1 = +1.28040e-4, ten times the B = 1e-7 value at the same frozen momentum (2.5016e-15 against 2.5127e-15), the surface being reached ten times later. ρ_i = 0.1: linear in B (s1/B = −170.120 and −170.125).

No asymptotic value of the phase is established within the range in which the model is used; the dilaton is not stabilised; the choice between the matchings M1 and M2 of Paper 65 remains open.

## Türkçe

Python 3; numpy, scipy ve sympy. Makale 69'un simetrik beş-zar geçiş modeli (polinom terimi yok): K = −ln[S + S̄ − q(Z + Z̄)²] + |ψ|², W = Aψ^p e^(−τZ) + B e^(−aS) (τ = 400, p = 4, A = 1/(200e⁴), q = 1/2, a = 6). Açılar α = aσ, ν = τu, ϑ = p·arg ψ; değişmez açı Θ = α − ν + ϑ. Hesaplanan büyüklük: başlangıç evresinin aktarımı, J = ∂α_f/∂α_i.

| dosya | ne yapar | süre |
|---|---|---|
| `tam68.py` | Makale 68'in modeli, modül olarak kullanılır | — |
| `f70.py` | ortak işlevler: sıfır açısal momentumlu koşular, yer değiştirmenin geometrik ve doğrudan payları, Fourier toplamları | — |
| `ilk70.py` | (a) F'nin iki kaydırma altında değişmezliği ve periyodiklik; (b) ilk sınır geçişinde F(Θ_i) harmonikleri, 16 evre, B = 1e-7 ve 1e-8; (c) çift integral → `ilk70_cikti.txt` | 3 dk |
| `uzun70.py rho_i [B]` | 64 evreyle durgun başlayan koşular; sabit zamanlarda ve x = 0,04; 0,05 yüzeylerinde F; 16, 32, 64 evreyle yakınsama → `uzun70_<rho_i>_cikti.txt`, `uzun70_<rho_i>_B1e-08_cikti.txt` | her biri 1–2 dk |
| `suruk70.py` | tam özdeşlik F = ∫C p_α/𝒜³ dt, donmuş momentum biçimi, C'nin işaret değişimi, B bağımlılığı → `suruk70_cikti.txt` | 4 dk |

Başlıca sonuçlar:

1. İki kaydırma ⇒ α_f − α_i = F(Θ_i), J = 1 + F′(Θ_i); başlangıç açısı üzerinden ⟨J⟩ = 1 tam olarak, ⟨J²⟩ − 1 = ⟨F′²⟩ = ½Σn²(c_n² + s_n²). İlk geçişte sayısal sınama (ρ_i = 0,1; ẋ_i = −5e-6; B = 1e-7): F = 4,259346184104e-9; A kaydırması, B kaydırması, α_i → α_i + 2π ve aynı Θ_i'nin öteki açılardan kurulması altında 3e-21 içinde değişmez; farklı bir Θ_i onu 7,6e-10 değiştirir.
2. Sıfır yükler: α′ = C p_α/𝒜³, C = 1/I_α − k(1−k)/I_ν = 18Δ² − 2400 xΔ(1 − 0,03x); Δ = (400/3)x(1 − 0,03x) olduğu yerde C = 0 (Δ = 1 için x = 0,00750). İlk yineleme: F ≃ 𝒮 sin Θ_i, 𝒮 = ∫dt′ C/𝒜³ ∫dt″ 𝒜³Λ.
3. İlk geçiş, B = 1e-7: s1/B = 5,061729e-2 (ρ_i = 0,1; ẋ_i = −5e-6; geometrik −1,16853e-2; doğrudan +6,23026e-2); 4,105932e-6 ve 1,026487e-4 (ρ_i = 0,01; ẋ_i = −5e-6; −1e-6); 3,325487e-8 ve 8,313752e-7 (ρ_i = 0,003). B = 1e-8 için aynı oranlar, 4,2e-6 değerinden daha iyi. Çift integral: 1,6e-5 (ilk satır), 4,1e-8 veya daha iyi (ötekiler). ρ_i = 0,1; ẋ_i = −1e-6: t = 2e4 içinde geçiş yok.
4. Durgun başlangıç, B = 1e-7, 64 evre: momentum donar, evre yanıtı donmaz. ρ_i = 0,01: P1 (p_α) = 3,035359e-13 (t = 5e7 ve 1e8), J(0) − 1 ise 2,3085e-4 → 9,5814e-4. x = 0,05 üzerinde J(0) − 1; J(π) − 1: −1,70091e-5; +1,70149e-5 (ρ_i = 0,1); +1,05033e-3; −1,87299e-3 (0,01); +1,28771e-5; −1,29418e-5 (0,003); ⟨J²⟩ − 1 = 1,447e-10; 1,097e-6; 8,33e-11.
5. Denetimler: F = ∫C p_α/𝒜³ dt özdeşliği 6e-12; donmuş biçim (t_d = 5e7) 6e-10; C, t = 8301, x = 0,007502 noktasında işaret değiştirir (ρ_i = 0,1 koşusu); 32 ve 64 evre yedi basamakta aynı.
6. Aynı x = 0,05 yüzeyi, B = 1e-8: ρ_i = 0,01: s1 = −7,30203e-4 (işaret tersine döner; geometrik −4,41450e-3; doğrudan +3,68429e-3), J(0) − 1 = −1,08826e-3, J(π) − 1 = +4,01065e-4; ρ_i = 0,003: s1 = +1,28040e-4, aynı donmuş momentumla (2,5016e-15 ve 2,5127e-15) B = 1e-7 değerinin on katı; yüzeye on kat geç varılır. ρ_i = 0,1: B'de doğrusal (s1/B = −170,120 ve −170,125).

Modelin kullanıldığı aralıkta evre için asimptotik bir değer saptanmamıştır; dilaton sabitlenmemiştir; Makale 65'in M1 ve M2 eşlemeleri arasındaki seçim açık kalmaktadır.
