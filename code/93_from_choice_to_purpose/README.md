# Makale 93 • Paper 93
## Seçimden amaca, amaçtan kaynağa
### Kısmi belleğin kaynağı ve bir kaydın denetlenebilirliği
## From Choice to Purpose, from Purpose to Source
### The Source of Partial Memory and the Auditability of a Record

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · TH-000
Sürüm 1.0 / Version 1.0 · 21 Aralık 2026 / 21 December 2026 · DOI [10.5281/zenodo.25483030](https://doi.org/10.5281/zenodo.25483030)

### Türkçe

Veriler yapaydır. Herhangi bir insan, gözlemci veya deney düzeneği üzerinde ölçüm yapılmadı. Sonuçlar belirli iki arşiv modelini ve varsayımsal seçim kurallarını kapsar. Yaratıcı iradenin varlığına veya yokluğuna olasılık atanmadı. Sınama tek başına ne iradeyi ne de iradesizliği kanıtlar.

### English

All data are synthetic. No measurement was made on any person, observer or experimental device. The results cover two specific archive models and hypothetical choice rules. No probability is assigned to the existence or absence of a creative will. On its own, the test proves neither will nor its absence.

## Yeniden üretim / Reproduction

Python 3.9+ with the standard library only. Do not use -O. The script first checks SHA256SUMS, then runs the four computation scripts in a temporary folder and compares the 18 tables line by line.

```sh
python3 kontrol.py
```

Denetim için yalnızca standart Python kitaplığı gerekir. -O kullanmayın. Betik önce SHA256SUMS listesini denetler. Ardından geçici klasörde dört hesap betiğini çalıştırır ve 18 hesap tablosunu satır satır karşılaştırır. Entropi sütunlarında 1e-12 mutlak hata payı bırakılır. Binom olasılıkları tam sayılı toplamla bulunur, çıktıda 12 ondalığa yuvarlanır. Bellek tabloları kesirlerle üretilir. Hoeffding örneklem sınırı bellek.py içinde 50, kayip.py içinde 55 basamaklık ondalık aritmetikle hesaplanır.

- **sina.py** gözlem kütlelerinden Bayes riskini, uyarı değerini, eşikleri, üçlü dağılımı ve iki kayıt için saklı yönü hesaplar.
- **denetle.py** farklı bir sayım yapar. Her kod için soruya özgü 16 yanıt yordamını doğrudan karşılaştırır. D ve E için 10.000’er birimlik olasılık tablolarından 256 sınıflama kuralını ayrı ayrı sınar. Kodların sayısının da 256 olması rastlantıdır.
- **bellek.py** saklı iki işaretin ortak dağılımını, B ve M momentlerini, kontrol kaydını ve olasılık yığınlarından Brier risklerini hesaplar. Elde edilen farkı kapalı formülle 25 koşulda karşılaştırır. Etiket hatası, Pauli seçimleri, geçmişle uyumlu kurallar ve teknik örneklem sınırını ayrıca denetler.
- **kayip.py** hücrelere göre tutma olasılıklarını, kayıp sınırlarını ve iki yön seçeneğinde yeterli örneklem büyüklüğünü hesaplar. Doğrudan çalıştırmak için bellek.py ile aynı klasörde tutun.
- **dizgi_TR.py** ve **dizgi_EN.py** yayımlanan Türkçe ve İngilizce PDF’lerin dizgi kaynaklarıdır. İsteğe bağlı olarak Linux üzerinde ReportLab, DejaVu Sans, Liberation Serif ve Noto Sans kurulu olduğunda `python3 dizgi_TR.py` ve `python3 dizgi_EN.py` komutları H93_TR.pdf ve H93_EN.pdf üretir. Üstveri ve yazı tipi sürümleri dosya baytlarını değiştirebilir. Birinci grafiği hesap işlevlerinden, ikinci grafiği analitik eğriden çizer.

## Hızlı okuma

**Kaynak_Dizini.html** arama ve alan filtreleriyle çevrimdışı çalışır. Dış bağlantıları izlemek için internet gerekir. **kaynaklar.csv** dosyasında 17 eski, 64 ek ve 3 seri içi olmak üzere 84 benzersiz kayıt bulunur. 51 numaralı kayıt Tufan Kıymaz’ın makalesidir. Ana metindeki tartışmanın kaynağı https://dergipark.org.tr/tr/download/article-file/1491122 adresindedir. Denklemler Kıymaz’a atfedilmemiştir.

**sorgular.csv** genişletme ve teyit sırasında kullanılan 91 farklı sorguyu içerir. Ön çalışmanın ilk 17 kaydı bu sayının dışında ayrıca korunur. Her sorgu için bağlantı verilen kaynaklar belirtilmiştir. Boş eşleşme, söz konusu sorgudan kaynakçaya ayrı kayıt aktarılmadığı anlamına gelir. Kayıt sayısı tam metni incelenmiş çalışma sayısı değildir. Araştırma hedefli bir literatür taramasıdır. Bütün doğrulama bağlantılarının güncel erişilebilirliğini veya ilk olma iddiasını güvence altına almaz.

## Tablolar

CSV ayırıcı noktalı virgüldür. Kesirleri tarih olarak yorumlamaması için hesap tablosu programlarında sütunları metin olarak açın. sina.py içinde J, metindeki S etiketine karşılık gelir. J=0 için S=+1, J=1 için S=−1 alınır. Yeni bellek.py dosyasında işaret doğrudan ±1 kullanılır ve J, sayfa 19’daki koşullu ortalamanın ikinci momentidir.

| Dosya | İçerik |
| --- | --- |
| kodlar.csv | 256 belirlenimci kod. F_gizli_J ve F_acik_J, sorunun kimliği gizliyken ve bilinirken uyarının ek değeridir. |
| esikler.csv | B ile C’nin ek ve toplam değeri, parçalı doğrusal eğrinin kırılmaları ve 51/182 kesişimi |
| eslesme.csv | Beş eşleşme düzeyi ve üç kayıp seçeneği |
| ortak_hata.csv | Hücrelerin ayrı ayrı hata riski sabitken ortak bozulma |
| esit_risk.csv | D ile E için soru başına ilk ve son riskler |
| bit.csv | İkili entropi ve koşullu karşılıklı bilgi. Birim bit. |
| ayirici.csv | K ve ΔG. Burada D adlı sütun ΔG’dir, arşiv etiketi değildir. D_bolum_tam, ΔG’nin 9/4100’e oranıdır. |
| ortak_yon.csv | 45 koşulda tek ve çift kaydın toplam değişim uzaklığı ve başarıları |
| binom.csv | Yön önceden biliniyorken +1 sayacı için tek yönlü iki sabit binom tasarımı |
| sekiz_hucre.csv | Arşiv başına 10.000 birimlik tam ağırlıklar. Denek veya gözlenmiş örnek sayısı değildir. |
| yol.csv | 25 kombinasyonda B, M, aktarım ve ortak neden karışımının salt ortak nedene uzaklığı. Son sütun koruma kolunun bağımsız kayıtlara uzaklığıdır. |
| deger.csv | R açıkken ve gizliyken tam kaydın karesel kazancı, fark ve normalize edilmiş değerler. |
| hucre128.csv | ρ = α = 1 aktarımı ve ρ = 1 ortak nedeni için R dahil 128 hücre. İki olasılık sütununun her biri 1’e toplanır. |
| pauli.csv | 25 koşulda ayrı +X ve +Z hazırlamalarından iki işlem sonra aynı eksende artı olasılıkları. |
| komut.csv | Girdi sırası (c,x). Dört işaret çiftine ±1 atayan 16 kural ve her döngüsü (+1,+1) olan geçmişle uyum. |
| orneklem.csv | Dört etki ve iki sınama yönü için yeterli çift sayısı, eşik ve hata olasılıklarının üst sınırları. |
| kayip_128.csv | İlk yedi sütun R ve iki üçlü kayıttır. Ardından R dahil ortak olasılıklar, tutma olasılığı, tutulan kütle ve tutulma koşulunda normlanmış kütle gelir. |
| kayip_ozet.csv | Yedi denetim. Kayıp oranları, tutulanlarda koruma kolunun payı, iki kolun Y ortalamaları, ham moment, eşit ağırlıklı fark ve tam M sınırları. |

## Metindeki varsayımlar / Model assumptions (TR)

- Sayfa 12–15. İlk aşamanın çıkışını değiştirme ile ortak nedenin etkisi ayrılıyor. R, C ve N bağımsızdır. ρ = E[N], α aktarımla üretilen çiftlerin payıdır. Hesaplar eşleşme t = 1 içindir. İkinci kayıt etiketini hatalı değiştirmek aynı yasayı verebilir.
- Sayfa 16. R her çift için bağımsız ve adil çekilir. Çiftler aynı dağılımdan bağımsız üretilir. Tek yönlü sınama modeldeki ρ ≥ 0 varsayımını izler. İşaretin bilinmediği uzantıda çift yönlü sınama kullanılır. Bunlar yeterli sayılardır.
- Sayfa 17. Yalnız R’ye bağlı kayıpta %55 ve %45 dağılımı ham momenti 0,0005184 yapar. Kol ortalamaları farkının yarısı sıfır kalır. İçeriğe bağlı kayıp için tam M aralığı ayrıca hesaplanır.
- Sayfa 18. Ortak neden (ρ = 1/2, α = 0) ile hedef karışım (ρ = 1, α = 1/2) karşılaştırılır. Önceden kaydedilen R korunur. Kayıp bir çiftin hiçbir alanı kalmaz. Seçici kayıpta 128 olasılığın tamamı hedefle eşleşir. Her iki kolda 1/32 olan kayıp, belirli bir örneğin sonucudur. Gözlem veya evrensel eşik değildir. Hedef modelde aynı oranda bağımsız kayıp varsa kayıp göstergesi üzerinden de ayrım yapılamaz.
- Sayfa 19–21. W₁ doğrulanmışsa R’nin açıklanmasının ek değeri ΔV = V₀ (ρα)² olur. V₀ = 1917/92233600. Toplam fayda ile müdahale bilgisinin katkısı farklıdır. Bir insanın ödeme isteği bu hesaptan tek başına çıkmaz.
- Sayfa 22–24. Kuralı kodlayan bir belleğin çalışması ile o kuralı uygulayan fiziksel düzenin temeli ayrı sorulardır. Sayfa 23’teki u ve v semboliktir. Yaratıcı iradeye olasılık atanmadı.

## Videolar / Videos

The four 30-second videos (1920 × 1080, H.264 + AAC) are in video/ and in the Zenodo record: Makale_93_Kural_ve_Kaynak_TR.mp4, Paper_93_Rule_and_Source_EN.mp4, Makale_93_Ozet_TR.mp4, Paper_93_Summary_EN.mp4. They are not listed in SHA256SUMS.

## Lisans / License

Article text and figures: CC BY 4.0. Software: MIT. See LICENSE.

Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır. / Artificial intelligence tools were also used in preparing this paper.
