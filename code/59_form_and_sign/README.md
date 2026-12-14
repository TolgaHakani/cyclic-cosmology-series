# Biçim Rastlantı Değil, İşaret Açık / The Form Is No Coincidence, the Sign Is Open

Tolga Hakani (2026). Makale 59 / Paper 59.
*The Form Is No Coincidence, the Sign Is Open: Dimension Counting, the Critical Line and the Closed Sources of the Negative Sign of the Edge Potential (H48).*
DOI: [10.5281/zenodo.25192528](https://doi.org/10.5281/zenodo.25192528)

Ana sonuçlar / main results:
- Disk mertebesindeki bir gerilimin dikliği kritik değeri (D − 10)/4 kadar aşar; her d ve her sarılma için. Tam kritiklik (dört boyutta ε = 3) ancak D = 10'da olur. / At disk order the steepness of a tension exceeds the critical value by (D − 10)/4, for every d and every wrapping; exact criticality (ε = 3 in four dimensions) holds only for D = 10.
- Kenar potansiyelinin üsleri (3/2, 3/2), tek Kähler modüllü bir uzayda nokta olan tek kritik disk kaynağının üsleridir; kırmızı eğim kritik eğrinin teğetidir (hacim kuvveti sıfırken bağlaşımın kuvveti), ε − 3 = (1 − n_s)². / The exponents (3/2, 3/2) are those of the one critical disk-level source that is a point in a space with one Kähler modulus; the red tilt is the tangent of the critical curve (power of the coupling at zero volume power), ε − 3 = (1 − n_s)².
- Eksi işaretin dört kaynağı dışlanır: etkileşim enerjisi (1, 3); F-terimleri (yalnız ε < 3 için eksi); D-terimleri (artı); duvar gerilimi (1, 2), götürülür. / Four sources of the negative sign are excluded: interaction energy (1, 3); F-terms (negative only for ε < 3); D-terms (positive); the wall tension (1, 2), which cancels.
- Kenar ailesini veren süperkütleçekim gösterimi S'nin ekseninde kararsızdır (m² = −5 e^G). / The supergravity representation of the edge family is unstable along the axion of S (m² = −5 e^G).
- Açık / open: (3/2, 3/2) üsleri yalnız artı işaretle bulundu; Varsayım E bir varsayım olarak kalır. / the exponents (3/2, 3/2) were found with positive sign only; Assumption E remains an assumption.

## Dosyalar / Files

- `boyut59.py` — boyut sayımı özdeşliği / the dimension-counting identity → `boyut59_cikti.txt`
- `boyut59b.py` — eğim yönü, çok modül, heterotik ve M-kuramı değişkenleri / tilt direction, several moduli, heterotic and M-theory variables → `boyut59b_cikti.txt`
- `isaret59.py` — mertebe sayımı, tek ve iki terimli F-terimi, Kähler düzeltmesi / order counting, F-terms with one and two terms, Kähler correction → `isaret59_cikti.txt`
- `genel59.py` — çok terimli F-terimi yapısı, D-terimi, kritik tek terim ve düzeltme / F-term structure for several terms, D-term, critical monomial with correction → `genel59_cikti.txt`
- `sinama59.py` — gösterimin sınanması: c'de tam değer, metrik, eksenler / tests of the representation: exact in c, metric, axions → `sinama59_cikti.txt`
- `eksen59.py` — tek terimli potansiyelin eksen bağımlılığı / axion dependence of the monomial potential → `eksen59_cikti.txt`
- `sekil59.py` — Şekil 1 / Figure 1 → `fig1_tr.png`, `fig1_en.png`

Gereksinimler / requirements: Python 3.9+, NumPy, SymPy, mpmath, Matplotlib. `isaret59.py`, `genel59.py` yaklaşık yarım dakika sürer / take about half a minute each.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
