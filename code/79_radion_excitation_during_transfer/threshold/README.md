# Makale 79 • Yavaş eşik ek denetimi
19 Aralık 2026. H79-04 sonrası Astra hesabı. Hype r = 1, 2 ve 5 sonuçlarını bildirdi. Buradaki ayrı integrasyon dördünü de kapsıyor.

| r | Merkezde A_rem/Q*,i | Güvenli hızda A_rem/Q*,i |
|---|---|---|
| 1 | 1,00000 | 0,98961 |
| 2 | 1,00000 | 0,98961 |
| 5 | 1,00000 | 0,98958 |
| 10 | 1,00000 | 0,98953 |

H79_Ilk_Hesap içindeki geometry.csv ile slow.csv dosyalarından alınan girdiler input.csv içinde. Eşik sütunu Q*,i/U değeridir. Hazırlanmış madde dalı, keskin başlangıç, yalnız iz kuvveti, Z = 1. Tam süreli denetim tek kip denklemine aittir. Beş boyutlu sınır problemini sınamaz.

Python 3, SciPy ve g++ ile bu dizinde çalıştırın.

    sha256sum -c SHA256SUMS.txt
    python run.py > repeat.csv

full.cpp her adımda 30. derece Taylor serisiyle fiziksel q = Q/U denklemini ve arka planı birlikte ilerletir. Boyutsuz zaman τ = m₀(t−tᵢ), l = H/m₀, d = ρ_m/ρ_i, a = x^(3/2). Denklemler l′ = −2l² + h²d/2, d′ = −(3l+γ)d, q″ = d−q−3lq′, a′ = 3la/2. Hız ve merkez değerleri kestirimden alınmış olup integrasyon boyunca yavaş yanıt açılımı kullanılmaz.

Son sütun a hypot(q,q′+3lq/2)/(Q*,i/U) geç zaman zarfıdır. comoving_error = d a² exp(γτ) − 1. İki koşuda adım ve bitiş birlikte değişir. Adım 2 ve 1,5 için sırasıyla 30 ve 32 bozunma süresine ulaşılır. Son sütundaki en büyük mutlak değişim 3,4 × 10⁻¹⁰ altındadır. Bu değişim toplam hata sınırı değildir. Tabloda beş ondalık haneye yuvarlama yapıldı.
