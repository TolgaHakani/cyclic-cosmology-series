# İşaret Bir Seçim, Takyon Bir Bedel / The Sign Is a Choice, the Tachyon Its Price

Tolga Hakani (2026). Makale 60 / Paper 60.
*The Sign Is a Choice, the Tachyon Its Price: A Sign Equation for Orientifold Planes, a Restricted Exclusion in Type 0B, and Why the Edge Potential Must Be Negative (H48).*
DOI: [10.5281/zenodo.25228586](https://doi.org/10.5281/zenodo.25228586)

Ana sonuçlar / main results:
- Disk mertebesinde bir kesimin en küçük net gerilimi T_min = Σ T_i + |Σ Q_i|; yalnızca düzlemlerin eksi gerilimi net yüklerini aşarsa eksidir. On model ya da kesimde bildirilen tadpol işaretini verir. / At disk level the smallest net tension of a sector is T_min = Σ T_i + |Σ Q_i|; it is negative only if the negative tension of the planes exceeds their net charge. It reproduces the reported sign of the tadpole in ten models or sectors.
- Tip 0B, T⁶/Z₂: dört izdüşüm ve yansımanın dört bağlaması için on altı atama. A₉ = 0 ile A₃ < 0 yalnız takyonla birlikte bulunur; takyonsuz iki aday düzey eşleşmesini sağlamaz, Z(τ+2) = −Z(τ). / Type 0B on T⁶/Z₂: sixteen assignments for four projections and four lifts of the reflection. A₉ = 0 with A₃ < 0 occurs only with the tachyon; the two tachyon-free candidates fail level matching, Z(τ+2) = −Z(τ).
- Üsler çerçeveye bağlıdır: bir çerçevenin üç-düzlemi, T-ikiz çerçevenin dokuz-düzlemidir. / The exponents belong to a frame: the three-plane of one frame is the nine-plane of the T-dual one.
- V = (3 − ε)H²; kritik üste eksi potansiyel büzülmede kararlıdır, ε − 3 → 1/ΔN; artı potansiyel kaçar. / V = (3 − ε)H²; at the critical exponent a negative potential is stable in contraction, ε − 3 → 1/ΔN; a positive one runs away.
- Kritik çember üzerindeki üsler, kayan genlikle, Makale 52'nin sınamalarını serinin köşeleri gibi geçer; tam (3/2, 3/2) mavi eğim verir. / Exponents on the critical circle with a running amplitude pass the tests of Paper 52 like the corners of the series; the exact point (3/2, 3/2) gives a blue tilt.
- Açık / open: eksi gerilimi taşıyan nesne; n'nin 3/2'yi aştığı yüzde bir. / the object that carries the negative tension; the one per cent by which n exceeds 3/2.

## Dosyalar / Files

- `isaret60.py` — tip II düzlemleri için işaret denklemi, sayımla denetim / the sign equation for type II planes, check by enumeration → `isaret60_cikti.txt`
- `isaret60b.py` — genel biçim, iki yük alanı, on model, dört Klein şişesi / general form, two RR fields, ten models, four Klein bottles → `isaret60b_cikti.txt`
- `isaret60c.py` — on altı atama, çerçeve / the sixteen assignments, frames → `isaret60c_cikti.txt`
- `isaret60d.py` — düzey eşleşmesi / level matching → `isaret60d_cikti.txt`
- `isaret60e.py` — hizalanma, kayan genlik, S ekseninin eğimi / alignment, running amplitude, tilt of the S-axion → `isaret60e_cikti.txt`
- `isaret60f.py` — iki okuma, Makale 52'nin sınamalarında / the two readings in the tests of Paper 52 → `isaret60f_cikti.txt`

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy (yalnız `isaret60f.py` için / only for `isaret60f.py`). Her betik birkaç saniye sürer / each script takes a few seconds.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
