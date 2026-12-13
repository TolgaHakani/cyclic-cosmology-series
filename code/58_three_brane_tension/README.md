# Kenardaki Üç-Zar Gerilimi / A Three-Brane Tension at the Edge

Tolga Hakani (2026). Makale 58 / Paper 58.
*A Three-Brane Tension at the Edge: The Edge Potential in the String Frame, the Weakly Coupled Past of the Long Pre-Phase, and Tests of the Open Points of Papers 55–57 (H48).*
DOI: [10.5281/zenodo.25157062](https://doi.org/10.5281/zenodo.25157062)

Ana sonuçlar / main results:
- Geriye doğru bütün ölçek oranları iyileşir (H/M11 ∝ e^{−0,75N}); ön evreyi sınırlayan bir ölçek yoktur; çıkıştan ~104 k-e-kat önce aralık ℓ11'in altına iner: geçmiş zayıf bağlaşımlı heterotik sicimdir. / Backwards every scale ratio improves (H/M11 ∝ e^{−0.75N}); no scale limits the pre-phase; ~104 k e-folds before the exit the interval drops below ℓ11: the past is a weakly coupled heterotic string.
- Kenar potansiyelinin baş biçimi (n, m) = (3/2, 3/2), sicim çerçevesinde hacimden bağımsız −M_s⁴/g_s'dir; üsleri disk mertebesinde bir üç-zar geriliminin üsleridir (Dudas–Kitazawa–Sagnotti 2010'daki s^{−3/2} t^{−3/2} terimi), ε = 3 kritik çizgisinde. Eğim: −M_s⁴ g_s^{−n_s}. / The leading edge potential is the volume-independent string-frame density −M_s⁴/g_s; its exponents are those of a three-brane tension at disk order (the s^{−3/2} t^{−3/2} term of Dudas–Kitazawa–Sagnotti 2010), on the critical line ε = 3. Tilt: −M_s⁴ g_s^{−n_s}.
- Koşma deformasyonun biçimine bağlı: |α_s| ≲ 10⁻³. / The running depends on the form of the deformation: |α_s| ≲ 10⁻³.
- Varyasyon özdeşliği duvar ve dönüşüm boyunca 10⁻⁹ doğrulukla sağlanır; ΔN_eff ≤ 6·10⁻³; gravitino penceresi m32 ≳ 10⁷–10⁸ GeV. / The variational identity holds to 10⁻⁹ through the wall and the conversion; ΔN_eff ≤ 6·10⁻³; gravitino window m32 ≳ 10⁷–10⁸ GeV.
- Açık / open: heterotik M-kuramında bu gerilimi taşıyan nesne gösterilmedi. / no object of heterotic M-theory with this tension is exhibited.

## Dosyalar / Files

- `olcek58.py` — ön evrede ölçekler / scales in the pre-phase → `olcek58_cikti.txt`
- `kaynak58.py` — sicim çerçevesi üsleri, tip I p-zarları, koşma / string-frame exponents, type I p-branes, running → `kaynak58_cikti.txt`
- `ozdes58.py` — δS_L = [π δq] özdeşliği, duvar ve dönüşüm boyunca / the identity through the wall and the conversion → `ozdes58_cikti.txt`
- `neff58.py` — ΔN_eff (girdi / input: `tum56_tablo.csv`, Makale 56) → `neff58_cikti.txt`
  - Depo kopyasında `tum56_tablo.csv` yoktur (boyut); Zenodo paketinde vardır ya da `code/56_edge_predictions/son56.py` ile üretilip bu klasöre kopyalanır. / `tum56_tablo.csv` is not in the repository copy (size); it is in the Zenodo package, or run `code/56_edge_predictions/son56.py` and copy its output here.
- `gravitino58.py` — gravitino penceresi, mertebe tahmini / gravitino window, order of magnitude → `gravitino58_cikti.txt`
- `sekil58.py` — Şekil 1 / Figure 1 → `fig1_tr.png`, `fig1_en.png`
- `karma53.py` (Makale 53): önceki paketten, değişmeden / unchanged from the earlier package.

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy, SymPy, Matplotlib.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
