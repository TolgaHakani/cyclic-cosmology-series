# Yaratılışta Belirlenir / Set at Creation

Tolga Hakani (2026). Makale 55 / Paper 55.
*Set at Creation: The Edge Solution Does Not Attract — Direction, Tilt and Classicality of the Creation Saddle near ε = 3, and Further Tests of the Edge Reading (H48).*
DOI: [10.5281/zenodo.25149572](https://doi.org/10.5281/zenodo.25149572)

Ana sonuçlar / main results:
- Kenar ölçekleme çözümü çekmez (0,1°'lik yön sapması 79 k-e-kat sonra 0,094°); eğim yöne derece başına 0,029 bağlıdır. / The edge scaling solution does not attract (a 0.1° deviation of the direction is 0.094° after 79 k e-folds); the tilt depends on the direction as 0.029 per degree.
- Yönü yaratılış eyeri sabitler: kutupta dik hız tam sıfırdır, kuantum yayılma < 10⁻³ derece. / The creation saddle fixes the direction: the transverse velocity vanishes at the pole; the quantum spread is < 10⁻³ degrees.
- Eyer ölçekleme çözümüne kuvvet yasasıyla yaklaşır: Δn_s ≈ 1/N_ön; sanal kısım 1/s² gibi söner. Sonlu ön evreyle 150 köşeden 69, 52, 33, 16'sı geçer (N_ön = 1000, 300, 170, 100; sınırda 73). / The saddle approaches the scaling solution as a power law: Δn_s ≈ 1/N_pre; the imaginary part decays as 1/s². With a finite pre-phase 69, 52, 33, 16 of 150 corners pass (N_pre = 1000, 300, 170, 100; 73 in the limit).
- Makale 52 köşeleri doğrudan ölçümle 1,20 ve 1,23; kesme ölçeği oranı ≡ Δα⁻¹ = 0,5–1,9; kenar potansiyeli −C m₃/₂ M_s²; ilk ateş T ≈ 0,75–0,96 M₁₁. / Paper 52 corners measured directly: 1.20 and 1.23; cutoff ratio ≡ Δα⁻¹ = 0.5–1.9; edge potential −C m₃/₂ M_s²; first fire T ≈ 0.75–0.96 M₁₁.
- **Düzeltmeler / corrections:** Makale 51–54'te "çekici" → "ölçekleme çözümü"; Makale 54'ün γ ≈ (3/2)(1 − n_s) bağıntısı N_ön → ∞ sınırıdır. / In Papers 51–54 "attractor" → "scaling solution"; the relation γ ≈ (3/2)(1 − n_s) of Paper 54 is the limit N_pre → ∞.

## Dosyalar / Files

- `cekici55.py` — çözüm çeker mi? / does the solution attract? → `cekici55_cikti.txt`
- `yon55.py` — yönün kuantum yayılması / quantum spread of the direction → `yon55_cikti.txt`
- `eyer55.py` — yaratılış eyeri ve tek değişkenli akış / creation saddle and the one-variable flow → `eyer55_cikti.txt`, `eyer55_tablo.csv`
- `onevre55.py` — sonlu ön evreyle beş sınama + doğrudan kayma / five tests + direct drift with a finite pre-phase (`python onevre55.py 100 300`, `python onevre55.py 170 1000`; ~15 dk / min each) → `onevre55_cikti_*.txt`, `onevre55_tablo_*.csv`
- `kose52d.py` — Makale 52'nin iki köşesi, doğrudan ölçü / the two corners of Paper 52, direct measure → `kose52d_cikti.txt` (`donusum51.py`, `donusum48.py`: Makale 51/48 paketlerinden, değişmeden; yalnız tanımları kullanılır / unchanged from the Paper 51/48 packages; only their definitions are used)
- `kacis55d.py` — eşit kesme ölçekleri, doğrudan ölçü, 360 köşe / equal cutoffs, direct measure (~17 dk / min) → `kacis55d_cikti.txt`, `kacis55d_tablo.csv`
- `ns55.py` — güncel n_s değerlerinde yineleme / repeat at current n_s (`python ns55.py 0.9649 0.9728`; ~15 dk / min) → `ns55_cikti_*.txt`, `ns55_tablo_*.csv`
- `esik55.py` — kesme ölçeği oranının eşik karşılığı / threshold equivalent of the cutoff ratio → `esik55_cikti.txt`
- `kaynak55.py` — aday kaynakların üsleri / exponents of candidate sources → `kaynak55_cikti.txt`
- `isinma55.py` — ilk ateşin sıcaklığı, e-kat bütçesi, gravitino / temperature of the first fire, e-fold budget, gravitino → `isinma55_cikti.txt`
- `sekil55.py` — Şekil 1 (TR/EN) / Figure 1 → `fig1_tr.png`, `fig1_en.png`
- Kitaplıklar / libraries: `karma53.py`, `sinama53k.py` (Makale 53 s2), `hacim54t.py`, `hacim54t_tablo.csv` (Makale 54) — değişmeden / unchanged; `karma55.py`, `sinama55k.py`, `hacim55.py` — aynıları, başlangıç hızı çarpanı `XS` eklenmiş / the same with a factor `XS` for the initial speed.

Python 3.9+, numpy, scipy, sympy, matplotlib. Betikleri bu klasörden çalıştırın / run from this folder.

## İlgili çalışmalar / Related

- Makale 54 / Paper 54: [10.5281/zenodo.25132205](https://doi.org/10.5281/zenodo.25132205) — kenarın biçimi / the shape of the edge
- Makale 53 / Paper 53 (v2): [10.5281/zenodo.25128560](https://doi.org/10.5281/zenodo.25128560)
- Makale 52 / Paper 52: [10.5281/zenodo.25125873](https://doi.org/10.5281/zenodo.25125873)
- Makale 51 / Paper 51: [10.5281/zenodo.25124711](https://doi.org/10.5281/zenodo.25124711)
- Makale 50 / Paper 50: [10.5281/zenodo.25087290](https://doi.org/10.5281/zenodo.25087290) — eyerin kutup değeri / pole value of the saddle
- Makale 48 / Paper 48: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499)

İletişim / contact: sedat_unal77@hotmail.com

Lisans / License: MIT
