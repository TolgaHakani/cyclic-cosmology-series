# Is There a Charge to Transfer to the Axion When the Brane Is Absorbed? — code / kod

Paper 66 of the series (H45, H48). DOI: 10.5281/zenodo.25289110
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. The two-field model of the small-instanton transition of Borisov, Buchbinder and Ovrut (JHEP 12 (2005) 023): W = λφ²ψ² + Aψ^p e^{−τφ}, K = |φ|² + |ψ|², V = |W_φ|² + |W_ψ|², λ = 1, τ = 400, p = 4, A = 1/(200e⁴), with their initial data, in a flat FRW background with the standard equations 3H² = |φ̇|² + |ψ̇|² + V (the source does not write its equations out).

| file | what it does | run time |
|---|---|---|
| `gecis66.py` | module (potential and gradients, long integration with an optional test axion) → `gecis66_cikti.txt` | seconds |
| `butce66.py` | 1 charge budget of the five-brane axion for the full potential, A = 0 and λ = 0; 2 the low path to the minimum; 3 test axion, coupling switched off at the first crossing; 5 vanishing initial charge; 6 coupling left on; 4 scale factor for several normalisations; 7 a point where the source vanishes, the linear response of the test axion, the largest \|ψ\| → `butce66_cikti.txt` | about 1 min |

Main results:

1. The joint shift α → α + c, u → u + c/τ (u = Im φ) of Paper 65 is not a symmetry of the potential: dQ/dt = −(a³/τ) ∂V/∂u with Q = a³[f_α² α̇ + 2u̇/τ]. For A = 0: dQ/dt = −(8λ²a³/τ) u |ψ|² (2|φ|² + |ψ|²). For λ = 0 the potential does not depend on u.
2. Charge of the five-brane axion up to the first crossing of x = 0 (t = 3624.6255): −2.850000e-9 → +9.362615e-9; change +1.22126145e-8 = integral of the source (difference below 5e-23). A = 0: +9.362614e-9. λ = 0: unchanged.
3. Vanishing initial charge (u̇₀ = α̇₀ = 0): Q = +9.690616e-9 at the crossing (ε = 0); with ε = 1e-12, α₀ = 0: Q_α = +2.263775e-9, Q_u = +8.342878e-9.
4. Test axion ε F(x) cos(α − τu): the joint charge changes by (0.16–2.3)e-8 in every run and the change equals the source integral. Linear response: Q_α = ε[2357.290 cos α₀ + 190.444 sin α₀] + O(ε²). With the coupling left on, Q_α at the third crossing differs from the first by −13.6 %, −11.8 %, +29.7 % (ε = 1e-13, 1e-12, 1e-11).
5. Effective normalisation against Paper 65: r_eff = √2/(τ f_α) = 0.015.
6. The trapping at the isolated minimum reported in the source was not reproduced (|ψ|max ≈ 0.019 up to t = 3e6; a(8e5) = 4.97 against about 3.5 in its Fig. 3). An energy argument against trapping fails: a path from the origin to the minimum has its highest point at 6.107e-11, 5.14 % of the initial energy density 1.188940712e-9 (straight path: 4.427e-9).
7. Neither matching of Paper 65 (M1, M2) is derived; in this model there is no generally conserved joint shift charge to transfer.

## Türkçe

Python 3, numpy ve scipy. Borisov, Buchbinder ve Ovrut'un (JHEP 12 (2005) 023) küçük instanton geçişi için iki alanlı modeli: W = λφ²ψ² + Aψ^p e^{−τφ}, K = |φ|² + |ψ|², V = |W_φ|² + |W_ψ|², λ = 1, τ = 400, p = 4, A = 1/(200e⁴); onların başlangıç verileriyle, düz FRW arka planında ve standart denklemlerle, 3H² = |φ̇|² + |ψ̇|² + V (kaynak denklemlerini açıkça yazmaz).

| dosya | ne yapar | süre |
|---|---|---|
| `gecis66.py` | modül (potansiyel ve gradyanlar, isteğe bağlı sınama aksiyonuyla uzun integrasyon) → `gecis66_cikti.txt` | saniyeler |
| `butce66.py` | 1 tam potansiyel, A = 0 ve λ = 0 için beş-zar aksiyonunun yük bütçesi; 2 minimuma düşük potansiyelli yol; 3 sınama aksiyonu, bağlaşım ilk sınır geçişinde kapatılır; 5 sıfır başlangıç yükü; 6 açık bırakılan bağlaşım; 4 birkaç normalleştirme için ölçek çarpanı; 7 kaynağın sıfırlandığı bir nokta, sınama aksiyonunun doğrusal yanıtı, en büyük \|ψ\| → `butce66_cikti.txt` | yaklaşık 1 dk |

Başlıca sonuçlar:

1. Makale 65'in ortak kaydırması α → α + c, u → u + c/τ (u = Im φ) potansiyelin simetrisi değildir: Q = a³[f_α² α̇ + 2u̇/τ] için dQ/dt = −(a³/τ) ∂V/∂u. A = 0 için: dQ/dt = −(8λ²a³/τ) u |ψ|² (2|φ|² + |ψ|²). λ = 0 için potansiyel u'ya bağlı değildir.
2. ilk sınır geçişine (x = 0, t = 3624,6255) kadar beş-zar aksiyonunun yükü: −2,850000e-9 → +9,362615e-9; değişim +1,22126145e-8 = kaynağın integrali (fark 5e-23'ten küçük). A = 0: +9,362614e-9. λ = 0: değişmez.
3. Sıfır başlangıç yükü (u̇₀ = α̇₀ = 0): sınır geçişinde Q = +9,690616e-9 (ε = 0); ε = 1e-12, α₀ = 0 ile Q_α = +2,263775e-9, Q_u = +8,342878e-9.
4. Sınama aksiyonu ε F(x) cos(α − τu): ortak yük her koşuda (0,16–2,3)e-8 değişir ve değişim kaynak integraline eşittir. Doğrusal yanıt: Q_α = ε[2357,290 cos α₀ + 190,444 sin α₀] + O(ε²). Bağlaşım açık bırakılırsa üçüncü sınır geçişinde Q_α, ilkinden −%13,6; −%11,8; +%29,7 ayrılır (ε = 1e-13; 1e-12; 1e-11).
5. Makale 65'e göre etkin normalleştirme: r_etk = √2/(τ f_α) = 0,015.
6. Kaynakta bildirilen yalıtılmış minimumda yakalanma yeniden üretilemedi (t = 3e6'ya kadar |ψ|max ≈ 0,019; a(8e5) = 4,97, kaynağın Şekil 3'ünde yaklaşık 3,5). Yakalanmaya karşı enerji savı tutmaz: orijinden minimuma bir yolun en yüksek noktası 6,107e-11'dir, başlangıç enerji yoğunluğu 1,188940712e-9'un %5,14'ü (düz yol: 4,427e-9).
7. Makale 65'in eşlemelerinden hiçbiri (M1, M2) türetilmemiştir; bu modelde aktarılacak, genel olarak korunan bir ortak kaydırma yükü yoktur.
