# Infinite Past, Infinite Space? — code / kod

Paper 72 of the series (H45, H48). DOI: 10.5281/zenodo.25328024
Tolga Hakani — sedat_unal77@hotmail.com — ORCID 0009-0000-6677-1260
Code licence: MIT (see LICENSE). Text of the paper: CC BY 4.0.

## English

Python 3 with numpy and scipy. The paper compares the two branches of Paper 48 (infinite past in flat space; creation by a no-boundary saddle in closed space) by what they imply for the total volume of space, using the flat bound of Paper 71. Volumes are in units of V_ref = (4π/3)χ_rec³ with the flat-model reference scale χ_rec = 3.1171 Hubble radii.

| file | what it does | run time |
|---|---|---|
| `hacim72.py` | (a) χ_rec/R_H from the Planck 2018 values and from a flat-ΛCDM integral; (b) volume of the three-sphere for the curvature bounds of Papers 48 and 51, curved-space sensitivity, ratio to the flat bound; (c) scaling for quotients S³/Γ; (d) count of holonomy-invariant shear tensors for E1–E6 → `hacim72_cikti.txt` | seconds |

Main results:

1. χ_rec/R_H = 3.1171 (r_*/θ_*, H0 = 67.36) and 3.1158 (integral).
2. Three-sphere, V/V_ref (Euclidean reference ball; geodesic ball in brackets): |Ω_K| < e^(−5.3) = 0.004992: > 441.2 (445.5); < 0.002: > 1739.6 (1746.4); < 0.0012: > 3743.1 (3751.8); < 7.3e-4: > 7888.9 (7900.1); example Ω_K = −7e-6: 8.40e6. Sensitivity (transverse distance on the sphere): 441.21 → 430.45.
3. Flat compact bound of Paper 71 (D = 1.97 χ_rec): 1.2906; ratio of the two conditional lower bounds 341.86. The allowed volume ranges overlap.
4. Quotients with an orbifold closure (assumptions in the paper): V and S_E scale as 1/|Γ|; ln[w(Γ)/w(1)] = −(1 − 1/|Γ|)·367.1/|V_SP| = −(1 − 1/|Γ|)·22.94375·e^(8N/3)/|V_*|; at |Ω_K| = 0.0012 the volume would be 1871.5; 467.9; 31.2 V_ref for |Γ| = 2; 8; 120.
5. Parallel shear modes allowed by the holonomy: 5; 3; 1; 1; 1; 2 for E1–E6.

Limits: no new field solution; the statements rest on the equations of Papers 48 and 51; the smooth-closure result holds for the isotropic single-pole prescription only; the measure of Paper 48 is not shown to be normalisable; nothing here decides between the branches.

## Türkçe

Python 3; numpy ve scipy. Makale, Makale 48'in iki dalını (düz uzayda sonsuz geçmiş; kapalı uzayda sınırsızlık eyeriyle yaratılış) uzayın toplam hacmi açısından, Makale 71'in düz uzay sınırını kullanarak karşılaştırır. Hacimler V_ref = (4π/3)χ_rec³ cinsindendir; düz modele ait referans ölçeği χ_rec = 3,1171 Hubble yarıçapıdır.

| dosya | ne yapar | süre |
|---|---|---|
| `hacim72.py` | (a) Planck 2018 değerlerinden ve düz ΛCDM integralinden χ_rec/R_H; (b) Makale 48 ve 51'in eğrilik sınırları için üç-kürenin hacmi, eğri uzay duyarlılığı, düz sınıra oran; (c) S³/Γ bölüm uzayları için ölçeklenme; (d) E1–E6 için holonomi altında değişmez kayma tensörlerinin sayımı → `hacim72_cikti.txt` | saniyeler |

Başlıca sonuçlar:

1. χ_rec/R_H = 3,1171 (r_*/θ_*, H0 = 67,36) ve 3,1158 (integral).
2. Üç-küre, V/V_ref (Öklid referans topu; parantezde jeodezik top): |Ω_K| < e^(−5,3) = 0,004992: > 441,2 (445,5); < 0,002: > 1739,6 (1746,4); < 0,0012: > 3743,1 (3751,8); < 7,3e-4: > 7888,9 (7900,1); örnek Ω_K = −7e-6: 8,40e6. Duyarlılık (küre üzerinde enine uzaklık): 441,21 → 430,45.
3. Makale 71'in düz kompakt sınırı (D = 1,97 χ_rec): 1,2906; iki koşullu alt sınırın oranı 341,86. İzin verilen hacim aralıkları örtüşür.
4. Orbifold kapanışlı bölüm uzayları (varsayımlar makalede): V ve S_E, 1/|Γ| ile ölçeklenir; ln[w(Γ)/w(1)] = −(1 − 1/|Γ|)·367,1/|V_SP| = −(1 − 1/|Γ|)·22,94375·e^(8N/3)/|V_*|; |Ω_K| = 0,0012 için hacim |Γ| = 2; 8; 120 değerlerinde 1871,5; 467,9; 31,2 V_ref olurdu.
5. Holonominin izin verdiği paralel kayma kipleri: E1–E6 için 5; 3; 1; 1; 1; 2.

Sınırlar: yeni bir alan çözümü yoktur; ifadeler Makale 48 ve 51'in denklemlerine dayanır; düzgün kapanış sonucu yalnızca izotropik, tek kutuplu reçete için geçerlidir; Makale 48'in ölçüsünün normalleştirilebilirliği gösterilmemiştir; buradaki hiçbir şey dallar arasında karar vermez.
