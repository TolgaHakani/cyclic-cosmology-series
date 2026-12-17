# Does the Axion Phase Freeze After the Fire? — code / kod (Paper 73 / Makale 73)

Tolga Hakani — doi:10.5281/zenodo.25330323 — contact / iletişim: sedat_unal77@hotmail.com

## English

Code and outputs for "Does the Axion Phase Freeze After the Fire? Radiation, Phase Transfer, Energy Budget and
Sensitivity to Spatial Geometry in Cyclic Cosmology (H45, H48)". Python 3 with NumPy, SciPy and SymPy.

| file | what it does |
|---|---|
| `tam68.py` | the model of Paper 68 (module): Kähler potential, superpotential, full F-term potential, equations of motion |
| `f70.py` | shared functions of Paper 70: displacement F, momenta, Fourier sums |
| `dogrula73_lib.py` | integration to the matching surface, free run, closed geodesic solution |
| `dogrula73.py` | closed solution against the full integration; energy-conserving conversion table; long run with the potential kept (Tables 1, 2, 5) |
| `j73.py` | transfer J = 1 + dF/dTheta_i from 64 phases, both prescriptions, with and without potential (Tables 3, 4) |
| `turev73.py` | direct derivatives at the symmetric phases (Sec. 6, Table 4) |
| `nrad73.py` | phase dependence of the radiation produced, second derivatives, conditional illustration (Sec. 7) |
| `tablo73.py` | full-potential rows for complete conversion and the exact special form (Eq. 4.2, Table 5) |
| `egri73.py` | sensitivity to a closed spatial curvature (Appendix A, link with Paper 72) |
| `ates73.py`, `uzun73.py` | the first evaluation and the first long run (history of the work; not used for the tables) |
| `hepsi73.py` | runs everything (about 7 minutes on two cores) |

Run: `python3 hepsi73.py`, or single scripts, e.g. `J73_RHO=0.01 J73_B=1e-7 J73_XS=0.05 python3 j73.py 64`.
The environment variables set the initial modulus `rho_i`, the condensate coefficient `B` and the matching
surface `x_s`; the defaults are the reference run. Outputs are the `*_cikti.txt` files; `j73_*_fazlar.txt`
keeps the per-phase record of the last run of `j73.py`. Output file names carry `rho_i`, `B` and, when it is
not 0.05, `x_s`. Last digits can differ between machines and library versions.

## Türkçe

"Ateşten Sonra Aksiyon Evresi Donar mı? Döngüsel Kozmolojide Işınım, Evre Aktarımı, Enerji Bütçesi ve
Uzaysal Geometriye Duyarlılık (H45, H48)" makalesinin kodu ve çıktıları. Python 3; NumPy, SciPy ve SymPy.

| dosya | ne yapar |
|---|---|
| `tam68.py` | Makale 68'in modeli (modül): Kähler potansiyeli, süperpotansiyel, tam F-terimi potansiyeli, hareket denklemleri |
| `f70.py` | Makale 70'in ortak fonksiyonları: yer değiştirme F, momentumlar, Fourier toplamları |
| `dogrula73_lib.py` | eşleme yüzeyine kadar integrasyon, serbest koşu, kapalı jeodezik çözüm |
| `dogrula73.py` | kapalı çözümün tam integrasyonla karşılaştırılması; enerjiyi koruyan dönüşüm tablosu; potansiyel korunmuş uzun koşu (Tablo 1, 2, 5) |
| `j73.py` | 64 evreden aktarım J = 1 + dF/dTheta_i, iki reçete, potansiyelli ve potansiyelsiz (Tablo 3, 4) |
| `turev73.py` | simetrik evrelerde doğrudan türevler (Bölüm 6, Tablo 4) |
| `nrad73.py` | üretilen ışınımın evreye bağımlılığı, ikinci türevler, koşullu örnek (Bölüm 7) |
| `tablo73.py` | tam dönüşüm için tam potansiyel satırları ve tam özel biçim (Denklem 4.2, Tablo 5) |
| `egri73.py` | kapalı bir uzaysal eğriliğe duyarlılık (Ek A, Makale 72 ile bağlantı) |
| `ates73.py`, `uzun73.py` | ilk değerlendirme ve ilk uzun koşu (çalışmanın geçmişi; tablolarda kullanılmaz) |
| `hepsi73.py` | hepsini çalıştırır (iki çekirdekte yaklaşık 7 dakika) |

Çalıştırma: `python3 hepsi73.py` ya da tek tek, örneğin `J73_RHO=0.01 J73_B=1e-7 J73_XS=0.05 python3 j73.py 64`.
Ortam değişkenleri başlangıç modülünü `rho_i`, yoğuşma katsayısını `B` ve eşleme yüzeyini `x_s` belirler;
varsayılanlar referans koşudur. Çıktılar `*_cikti.txt` dosyalarıdır; `j73_*_fazlar.txt`, `j73.py`'nin son
koşusunun evre başına kaydını tutar. Çıktı dosyası adları `rho_i`, `B` ve, 0,05 değilse, `x_s` değerini taşır.
Son basamaklar makineden makineye ve kitaplık sürümüne göre değişebilir.

## License / Lisans

MIT (see `LICENSE`).
