# Yaratılışın Ağırlığı / The Weight of Creation

Tolga Hakani (2026). Makale 57 / Paper 57.
*The Weight of Creation: The No-Boundary Weight of the Edge Reading at Real Boundary Data — a Long Pre-Phase and a Uniform Axion Phase (H48).*
DOI: [10.5281/zenodo.25156348](https://doi.org/10.5281/zenodo.25156348)

Ana sonuçlar / main results:
- Yaratılış eyerinin (V = −e^{−cφ}, ε ≈ 3) Öklid eyleminin gerçek kısmı, gerçek sınır verisinde sabittir: Re S_E = w/|V_kutup|, w = −157,6 ± 0,3. Sabit karmaşık doğruda okunan değer −280'den −316'ya kayar. / The real part of the Euclidean action of the creation saddle is constant at real boundary data: Re S_E = w/|V_pole|, w = −157.6 ± 0.3. Read on the fixed complex line it drifts from −280 to −316.
- |Re S_E| ≈ 158 κ e^{3N_ön}/H_k² (N_ön = 100 için ~10¹³⁸): Hartle–Hawking ağırlığı en uzun ön evreyi yeğler; okuma N_ön → ∞ sınırında yaşar (eğim düzeltmesi, koşma, eğrilik → 0). / The Hartle–Hawking weight prefers the longest pre-phase; the reading lives in the limit N_pre → ∞ (tilt correction, running, curvature → 0).
- Ağırlık, S'nin akış çizgileri boyunca tam korunur; evreye bağlı terim duvardan 3 k-e-kat önce eşiğin altına iner: aksiyon evresi düzgün dağılır. / The weight is exactly conserved along the flow lines of S; the phase-dependent term is below threshold 3 k e-folds before the wall: the axion phase is uniform.
- Sınırlar / limits: ağırlık normlanamaz; işaret Hartle–Hawking seçimine bağlı; baş mertebe, tek alan. / the weight is not normalisable; the sign depends on the Hartle–Hawking choice; leading order, single field.

## Dosyalar / Files

- `eylem57.py` — eyer ve eylemi, τ_c + i t doğrusunda / the saddle and its action on the line τ_c + i t → `eylem57_cikti.txt`
- `uzat57.py` — doğrudaki eylemin geç zaman davranışı, κ(N) / late-time behaviour of the action on the line, κ(N) → `uzat57_cikti.txt`
- `gercek57.py` — gerçek sınır verisinde ağırlık w (~2 dk / min) / the weight w at real boundary data → `gercek57_cikti.txt`, `gercek57_tablo.csv`
- `agirlik57.py` — geç kaymanın sayısal olduğu; Planck birimlerinde ağırlık / the late drift is numerical; weight in Planck units → `agirlik57_cikti.txt`
- `faz57.py` — evreye bağlı çapraz terim, duvardan önce / the phase-dependent cross term before the wall → `faz57_cikti.txt`, `faz57_tablo.csv`
- `sekil57.py` — Şekil 1 / Figure 1 → `fig1_tr.png`, `fig1_en.png`
- `eyer55.py` (Makale 55), `karma53.py` (Makale 53): önceki paketlerden, değişmeden; kitaplık olarak / unchanged from the earlier packages; used as libraries.

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy, SymPy, Matplotlib.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
