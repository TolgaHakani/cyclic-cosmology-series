# Aksiyon Sonraki Yangınlardan Ne Taşır? / What the Axion Carries Through the Later Fires

Tolga Hakani (2026). Makale 63 / Paper 63.
*What the Axion Carries Through the Later Fires: Phase Transfer and Correlated Isocurvature in the Rekindled Universe (H45, H48).*
DOI: [10.5281/zenodo.25232356](https://doi.org/10.5281/zenodo.25232356)

Ana sonuçlar / main results:
- Makale 62'nin oyuncak modelinde soğurmadan sonra aksiyon yeniden kütlesizdir; kalan kinetik bileşen ışınıma göre söner. Kalıcı olan aksiyon evresinin kayması ve pertürbasyonunun J = ∂α_s/∂α₀ ile yeniden ölçeklenmesidir. / In the toy model of Paper 62 the axion is massless again after the absorption; the residual kinetic component decays relative to radiation. What persists is the displacement of the phase and the rescaling of its perturbation by J = ∂α_f/∂α₀.
- Doğrusal rejim: J − 1 = k_D η cos Δ, T − 1 = k_T η sin Δ; uç nokta varyantında k_D = 4,5–52, eğrilik katsayısının 3–20 katı. / Linear regime: J − 1 = k_D η cos Δ, T − 1 = k_T η sin Δ; in the end-point variant k_D = 4.5–52, three to twenty times the curvature coefficient.
- Makale 52'nin R_a < 1,9·10⁻³ sınırı F_izo = |T/J| |G₀/G_s| ile çarpılır. η = 0,0185'te iki eğrilik sınamasını da geçen geçmişlerde F_izo = 0,23–4,7. / The bound R_a < 1.9·10⁻³ of Paper 52 is multiplied by F_iso = |T/J| |G₀/G_f|. At η = 0.0185, histories that pass both curvature tests have F_iso = 0.23–4.7.
- Yol varyantı, hızlı yol, doğrusal potansiyel: Δα/(−L_α) → 3/(13 f_α²) = 54/13. / Path variant, fast travel, linear potential: Δα/(−L_α) → 3/(13 f_α²) = 54/13.
- J'nin yansıma simetrili sıfırlarında (η = 0,0341 ve 0,0286) önde gelen evre yanıtı üçüncü mertebedendir. / At the reflection-symmetric zeros of J (η = 0.0341 and 0.0286) the leading response of the phase is cubic.
- Dizilerde aktarım, tek tek olay Jacobi çarpanlarının çarpımı değil, (α, α̇) faz uzayında aktarım matrislerinin çarpımıdır. / In sequences the transfer is the product of transfer matrices in the (α, α̇) phase space, not of the isolated-event Jacobians.
- Bütün sayılar oyuncak modele ve örnek bir bolluk reçetesine koşulludur; η türetilmemiştir. / All numbers are conditional on the toy model and on an illustrative abundance prescription; η is not derived.

Dosyalar / files:
- `carpisma62.py` — Makale 62'nin modeli, değişmeden (kitaplık olarak kullanılır) / the model of Paper 62, unchanged (used as a library) (doi:10.5281/zenodo.25232420)
- `izo63.py` — tek soğurma: J, kayma, F_izo, ortak eğrilik sınamaları, J'nin sıfırları, 54/13 limiti / one absorption: J, drift, F_iso, joint curvature tests, zeros of J, the limit 54/13 → `izo63_cikti.txt`, `izo63_tarama.npz`
- `dizi63.py` — soğurma dizileri: J, T, F_izo; aktarım matrisleri / sequences of absorptions: J, T, F_iso; transfer matrices → `dizi63_cikti.txt`, `dizi63_tarama.npz`
- `kontrol63.py` — J'nin sıfırlarında üçüncü mertebe yanıt; küçük modülasyonda dizi katsayıları / cubic response at the zeros of J; sequence coefficients at small modulation → `kontrol63_cikti.txt`

Sıra / order: `izo63.py`, `dizi63.py`, `kontrol63.py` (sonuncusu ilk ikisini kitaplık olarak kullanır / the last uses the first two as libraries).

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy. Süre / run time (iki çekirdek / two cores): `izo63.py` ~1 dk / min, `dizi63.py` ~9 dk / min, `kontrol63.py` ~1 dk / min.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
