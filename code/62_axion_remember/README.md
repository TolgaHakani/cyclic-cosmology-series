# Aksiyon İlk Yangını Hatırlıyor mu? / Does the Axion Remember the First Fire?

Tolga Hakani (2026). Makale 62 / Paper 62.
*Does the Axion Remember the First Fire? Phase-Dependent Brane Absorption and the Survival of the Primordial Curvature in the Rekindled Universe (H45, H48).*
DOI: [10.5281/zenodo.25232420](https://doi.org/10.5281/zenodo.25232420)

Ana sonuçlar / main results:
- Kenar okumasında duvardaki dönüşüm kısmidir; aksiyon evresi pertürbasyonunu duvardan sonra koruyorsa (varsayım), gücü eğrilik gücünün 1/N′² katıdır. Son eşleme N_son(α) = N(α) + L(α)/4, L = ln X. / In the edge reading the conversion at the wall is partial; if the axion phase retains its perturbation after the wall (assumed), its power is 1/N′² times the curvature power. Final map N_final(α) = N(α) + L(α)/4, L = ln X.
- T = 1 + L_α/(4N′), f_NL = [f₀ + 5L_αα/(24N′²)]/T². |N′| = 0,0615 için hedefler: |L_α| < 0,025; T = 1, f₀ = −2,7'de −0,15 < L_αα < 0,22. / For |N′| = 0.0615 the targets are |L_α| < 0.025 and, at T = 1 and f₀ = −2.7, −0.15 < L_αα < 0.22.
- Oyuncak model (zarlar arası potansiyelin η modülasyonu): genlik yüzde on içinde kalır, uç nokta bağımlılığında η ≤ 0,007, yol bağımlılığında η ≤ 0,002 için; Makale 56'nın dört köşesiyle 0,001–0,015. / Toy model (modulation η of the interbrane potential): the amplitude stays within ten per cent for η ≤ 0.007 (end-point dependence) and η ≤ 0.002 (path dependence); 0.001–0.015 with four corners of Paper 56.
- Girişim teriminin kararsız tepesinde hareketli bir zar evresi, son ve ilkel pertürbasyon arasındaki korelasyonu büyük ölçüde azaltabilir (r = 0,1 için ρ ≈ 0,01–0,03); hareketlilik tek başına yetmez (r = 0,3, η = 0,0185'te ρ = 0,99998); dip yakınında korur. / At the unstable maximum of the interference term a mobile brane phase can strongly suppress the correlation between final and primordial perturbation (ρ ≈ 0.01–0.03 for r = 0.1); mobility alone is not sufficient (ρ = 0.99998 at r = 0.3, η = 0.0185); near the minimum it protects.
- Kopuş oranı evreye bağlıysa: L_α = s₁g₁, s₁ = −4(X−1)/(X B_I); Makale 61'in küçük geçişleri için |∂_α ln Γ| < 0,05–0,17. / If the peel-off rate depends on the phase: L_α = s₁g₁, s₁ = −4(X−1)/(X B_I); |∂_α ln Γ| < 0.05–0.17 for the small transitions of Paper 61.
- Bir soğurma dizisinde uç nokta türü yanıt L_α = −η Σ sin Δ_i (1 − 1/X_i) + O(η²) toplam kuralına uyar ve önde gelen mertebede η ln X ile sınırlıdır; eşevreli zarlar η sınırını yaklaşık dört kat sıkılaştırır; bağımsız evrelerde RMS yanıt η√(n/2)(1 − X^(−1/n)), tek olayınkinden büyük de küçük de olabilir. / For a sequence of absorptions the end-point response obeys L_α = −η Σ sin Δ_i (1 − 1/X_i) + O(η²) and is bounded at leading order by η ln X; coherent branes tighten the bound on η about fourfold; for independent phases the rms response, η√(n/2)(1 − X^(−1/n)), can be larger or smaller than that of a single event.
- Sinyalin korunması H45 + H48 için ek bir tutarlılık koşuludur. η türetilmemiştir; sayılar koşullu örneklerdir. / Survival of the signal is an additional consistency condition on H45 + H48. η is not derived; the numbers are conditional illustrations.

## Dosyalar / Files

- `carpisma62.py` — model (A: uç nokta, B: yol; isteğe bağlı hareketli zar evresi) ve ilk tarama / the model (A: end point, B: path; optional mobile brane phase) and a first scan → `carpisma62_cikti.txt`. Bu ilk tarama göreli evrenin yalnız 0–π yarısını kapsar; eşikler için `carpisma62b.py` geçerlidir / this first scan covers only the half 0–π of the relative phase; for the thresholds use `carpisma62b.py`.
- `carpisma62b.py` — tam evre çemberi, eşikler ve kökle çözülen sınırlar, evre pertürbasyonunun varsayılan dağılımı üzerinde D ve ρ, evreye bağlı oran (Makale 61'in süzülme integrali) / the whole circle of the phase, thresholds and root-solved boundaries, D and ρ over the assumed distribution of the phase, the phase-dependent rate (percolation integral of Paper 61) → `carpisma62b_cikti.txt`, `carpisma62b_tarama.npz`
- `carpisma62c.py` — eşleşmiş sınama: N′ ve N″ Makale 56'nın aynı köşesinden ve evresinden / matched test: N′ and N″ from the same corner and phase of Paper 56 (girdi / input: `ince56.npz`, `carpisma62b_tarama.npz`) → `carpisma62c_cikti.txt`
- `dizi62.py` — ardışık soğurmalar: aynı ve bağımsız zar evreleri, toplam kuralı / sequences of absorptions: same and independent brane phases, the sum rule → `dizi62_cikti.txt`
- `kontrol62.py` — iki denetim: kararsız tepede (Δ = 0) D ve ρ için Gauss–Legendre kareleme; bağımsız evreler için beklenen RMS yanıt ve `dizi62.py`'nin sekiz çekilişiyle karşılaştırma / two checks: Gauss–Legendre quadrature of D and ρ at the unstable maximum (Δ = 0); expected rms response for independent phases and comparison with the eight draws of `dizi62.py` → `kontrol62_cikti.txt`
- `ince56.npz` — Makale 56'nın kod arşivinden, değişmeden: dört köşede 720 evrede N(α₀) / from the code archive of Paper 56, unchanged: N(α₀) at 720 phases in four corners (doi:10.5281/zenodo.25154415)

Sıra / order: `carpisma62.py`, `carpisma62b.py`, `carpisma62c.py`; `dizi62.py` bağımsızdır / is self-contained. `carpisma62b.py`, `carpisma62c.py` ve `kontrol62.py`, `carpisma62.py`'yi kitaplık olarak kullanır / use `carpisma62.py` as a library.

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy. Süre / run time (iki çekirdek / two cores): `carpisma62.py` ~1 dk / min, `carpisma62b.py` ~4 dk / min, `carpisma62c.py` < 1 s, `dizi62.py` ~18 dk / min, `kontrol62.py` ~1 dk / min.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
