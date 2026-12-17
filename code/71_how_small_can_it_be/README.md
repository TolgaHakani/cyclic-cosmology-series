# If the Universe Is Finite, How Small Can It Be? — code / kod

Paper 71 of the series; independent of the earlier papers (no bulk, brane or extra dimension is assumed). DOI: 10.5281/zenodo.25325859
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. Question: if space is flat and compact and the nearest distinct image of an observer in the covering space is at a comoving distance of at least D (a hypothetical threshold, not a verified observational bound), how small can the volume V be? d(x) = min over all group elements g ≠ id of |gx − x|.

| file | what it does | run time |
|---|---|---|
| `hacim71.py [seeds]` | (1) eight explicit constructions reaching V = D³/√2 in E1–E6; (2) numerical minimisation of V/d(x)³ over lattice parameters and observer position (differential evolution + Nelder–Mead); (3) smallest volume when every observer must satisfy the threshold → `hacim71_cikti.txt` (6 seeds) | 5–6 min |
| `ornek71.py` | angle example, hyperbolic cusp, three-sphere ratio, conditional volume numbers, reference ball against distinct points → `ornek71_cikti.txt` | seconds |

Main results:

1. Bound: V ≥ D³/√2 = 0.707107 D³ for every compact flat three-manifold (sphere-packing theorem, Hales 2005). Sharp in each of the ten compact flat types by Horváth and Molnár (1994); the constructions here re-derive this for the six orientable types.
2. Constructions (D = 1), each with V/D³ = 0.707106781 and twelve images at distance D: E1 fcc primitive lattice; E2 hexagonal layers, c = √(2/3), observer −(1/4, 1/(4√3)) (hcp); E3 square layers, c = 1/√2, observer (1/2, 0) (fcc); E4 hexagonal layers, c = √(2/3), observer (1/3, 0) (fcc); E5 hexagonal layers, c = √(2/3), observer (1/2, 1/(2√3)) (hcp); E6 cells (1, √(8/3), √3) with observer (0, 1/4, 1/12) (hcp), (1, √2, 2) with (1/4, 1/4, 1/8) (fcc) and (√2, √2, √2) with (0, 1/4, 0) (fcc), observer in fractions of the cell edges.
3. Numerical search, six seeds per type: smallest value 0.707106781 in all six types, never below the bound; seeds within 1e-6 of the bound: 6/6 for E1–E5 and 5/6 for E6 (one seed at 0.707111).
4. Every observer (systolic condition): V/D³ = 0.707107; 0.866025; 1; 0.866025; 0.866025; 2 for E1–E6, equal to 1/√2, √3/2, 1, √3/2, √3/2, 2; for E2–E6 these are the inverses of the optimal flat systolic ratios of El Mir and Lafontaine (2013).
5. Conditional numbers, V_ref = (4π/3)χ_rec³ (reference ball in the covering space): D = 1.94; 1.97; 2.00 χ_rec give V_min/χ_rec³ = 5.163; 5.406; 5.657 and V_min/V_ref = 1.233; 1.291; 1.350; cubic torus with L = D: 1.743; 1.825; 1.910. For D = 1.97 χ_rec twelve caps of height 0.015 χ_rec overlap the images (0.002014875 of V_ref); relative to distinct points the ratio is 1.293216; ideal circle radius 9.9364°.
6. Angle example: regions under y = x/(1+x²)^p have the same 45° opening angle; volumes ½ln(1+R²) (p = 1, divergent) and 1 − 1/√(1+R²) (p = 3/2, limit 1); R = 10: 2.307560 and 0.900496; R = 1000: 6.907756 and 0.999000.

Limits: only flat space; D is hypothetical; the nearest-image routine enumerates lattice translations with coefficients −3…3 of a reduced basis, whose sufficiency for every basis is not proved; nothing here is evidence that space is finite.

## Türkçe

Python 3; numpy ve scipy. Soru: uzay düz ve kompaktsa ve bir gözlemcinin örtü uzayındaki en yakın farklı görüntüsü en az D eş hareketli uzaklığındaysa (varsayımsal bir eşik; doğrulanmış bir gözlemsel sınır değil), V hacmi ne kadar küçük olabilir? d(x), bütün g ≠ id grup elemanları üzerinden |gx − x| değerinin en küçüğüdür.

| dosya | ne yapar | süre |
|---|---|---|
| `hacim71.py [tohum]` | (1) E1–E6 için V = D³/√2 değerine ulaşan sekiz açık kurulum; (2) V/d(x)³ büyüklüğünün kafes parametreleri ve gözlemci konumu üzerinden sayısal en küçüklenmesi (diferansiyel evrim + Nelder–Mead); (3) her gözlemcinin eşiği sağlaması istendiğinde en küçük hacim → `hacim71_cikti.txt` (6 tohum) | 5–6 dk |
| `ornek71.py` | açı örneği, hiperbolik uç, üç-küre oranı, koşullu hacim sayıları, referans topu ile farklı noktaların karşılaştırması → `ornek71_cikti.txt` | saniyeler |

Başlıca sonuçlar:

1. Sınır: her kompakt düz üç-manifold için V ≥ D³/√2 = 0,707107 D³ (küre paketleme teoremi, Hales 2005). On kompakt düz tipin her birinde keskindir (Horváth ve Molnár, 1994); buradaki kurulumlar bunu yönlendirilebilir altı tip için yeniden türetir.
2. Kurulumlar (D = 1), her biri V/D³ = 0,707106781 ve D uzaklığında on iki görüntü verir: E1 fcc ilkel kafesi; E2 altıgen katmanlar, c = √(2/3), gözlemci −(1/4; 1/(4√3)) (hcp); E3 kare katmanlar, c = 1/√2, gözlemci (1/2; 0) (fcc); E4 altıgen katmanlar, c = √(2/3), gözlemci (1/3; 0) (fcc); E5 altıgen katmanlar, c = √(2/3), gözlemci (1/2; 1/(2√3)) (hcp); E6 hücreleri (1; √(8/3); √3) ve gözlemci (0; 1/4; 1/12) (hcp), (1; √2; 2) ve (1/4; 1/4; 1/8) (fcc), (√2; √2; √2) ve (0; 1/4; 0) (fcc); gözlemci hücre kenarlarının kesirleri cinsinden.
3. Sayısal arama, tip başına altı tohum: altı tipte de en küçük değer 0,707106781; sınırın altına inen yok; sınıra 1e-6 içinde yaklaşan tohumlar: E1–E5 için 6/6, E6 için 5/6 (bir tohum 0,707111).
4. Her gözlemci (sistolik koşul): E1–E6 için V/D³ = 0,707107; 0,866025; 1; 0,866025; 0,866025; 2; yani 1/√2; √3/2; 1; √3/2; √3/2; 2. E2–E6 için bunlar El Mir ve Lafontaine'in (2013) en iyi düz sistolik oranlarının tersidir.
5. Koşullu sayılar, V_ref = (4π/3)χ_rec³ (örtü uzayındaki referans topu): D = 1,94; 1,97; 2,00 χ_rec için V_min/χ_rec³ = 5,163; 5,406; 5,657 ve V_min/V_ref = 1,233; 1,291; 1,350; kenarı L = D olan kübik torus: 1,743; 1,825; 1,910. D = 1,97 χ_rec için yüksekliği 0,015 χ_rec olan on iki başlık görüntülerle örtüşür (V_ref değerinin 0,002014875 katı); farklı noktalara göre oran 1,293216; ideal çember yarıçapı 9,9364°.
6. Açı örneği: y = x/(1+x²)^p eğrisi altındaki bölgelerin açıklık açısı aynıdır (45°); hacimler ½ln(1+R²) (p = 1, ıraksak) ve 1 − 1/√(1+R²) (p = 3/2, limit 1); R = 10: 2,307560 ve 0,900496; R = 1000: 6,907756 ve 0,999000.

Sınırlar: yalnızca düz uzay; D varsayımsaldır; en yakın görüntü yordamı kafes ötelemelerini indirgenmiş bir bazın −3…3 katsayılarıyla sayar ve bunun her baz için yeterliliği kanıtlanmamıştır; buradaki hiçbir şey uzayın sonlu olduğuna kanıt değildir.
