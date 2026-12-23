# Makale 96 · Birinci ve dördüncü itiraz için ek sınamalar

23 Aralık 2026 · Teknik ek.

Önce Makale_96_Alternatifler_TR.pdf dosyasını okuyun. Birinci itiraz tek bir indirgenmiş koşunun sonlu zamanlı konum ölçüsüne ilişkindir. Dördüncüsü aynı geometrinin yerel altı boyutlu denklemlere uyumunu ele alır. Paket sonsuz zaman kararlılığı kanıtı içermez.

## Tekrar

Linux, Bash, Python 3, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 ve C++17 destekli g++ ile çalışıldı. PDF için XeLaTeX, Latin Modern Roman ve DejaVu Sans kullanıldı. PDF derlemek hesap denetimi için gerekli değildir.

    sha256sum -c SHA256SUMS
    python3 verify.py
    bash run.sh

İlk komut arşivdeki dosyaları denetler. İkinci komut hazır CSV sonuçlarını sınar. Son komut yeni bir geçici dizinde kuvvet kodunu derler, kayıtlı veriden yoğunluk profillerini ve ek sınamaları yeniden hesaplar, sonuçları sınar ve dizinin adını bildirir. Dağıtılan verilerin üzerine yazmaz. Geçici dizin karşılaştırma için korunur. Uzun ana yörünge yeniden üretilmez. DOP853 yerel parçaları ham sol uçlardan başlatılır. Sayısal sınırlar dışa yuvarlamalı aralık hesabı değildir.

## Dosyalar ve kapsam

- IX klasöründe dokuzuncu hesap paketinden yalnız kullanılan özgün dosyalar var. 32 kip için 19 201 durum ve iki ayrı ağdaki 51'er durum, model betikleri, başlangıç ailesi ve C++ kaynağı yer alıyor.
- density altındaki iki betik, 32 kipli kesitlerin yerel Hamilton kısıtını ve önceki serbest kaynak uyumunu üretir. Bunlar ayrı zaman kesitleridir. Düzeltilen hızlar için yeni bir tam yörünge oluşturulmadı.
- pos/refine88.py iki toleransla 88 aralığı ele alır. events.csv geçişler ve tepeler, local_intervals.csv uç farkları, subdivision.csv iç ve dış aralıklar, crossing_windows.csv temas pencereleridir. II. sayfadaki 0,9 denemesi bu dizindedir.
- bounds/conservative.py sabit matrisin özdeğerini hesaplar ve 0,29 ile 100 aralığı yeniden ayırır. metric.csv bütün süredeki en büyük koşullu üst sınırı içerir. III. sayfadaki yedi olayın süreleri, pos/events.csv dosyasında ardışık çıkış ve giriş zamanlarının farklarıdır.
- speed/velocity.py her iki pencere kümesini denetler. speed/velocity_windows.csv 0,9 için, bounds/velocity_windows.csv 0,29 içindir. Çıktılar yalnız kesintisiz hız koşulu sağlanırsa tekliği destekler.
- start/start.py eski ivmeler tutulduğunda momentum kısıtının ilk türevini hesaplar.
- flow/external.py iki dış Einstein bileşeninin farkını sınar. max_negative negatif olması gereken ikinci kaynağın en yüksek değeridir. gap_min net kuvvet vektörüne göre kalandır, fiziksel büyüme oranı değildir.
- flow/rest.py ve yardımcı flow/weak.py başlangıç ivmelerini, sigma alanının zayıf biçimini, ikinci zaman türevini ve toplam işi sınar. Tekrar sırasında yalnız rest.py çalıştırılır, weak.py içindeki test işlevini kullanır. Ayrı yüksek kipli en küçük kareler taraması raporun parçası değildir.
- flow/rest.csv içindeki C_r, ortalama işi ayrı eşleştiren yardımcı hesapta integralin alt ucuna göre tanımlanmıştır. Son sayfadaki şapkalı sabit farklıdır. Akış denemesinde şapkalı sabit sıfır alınır. ddotHscale sütunu başlangıçtaki H türevidir.
- flow/second.csv için obstruction, rate_r ve rate_rL son sayfadaki tablonun üç satırıdır. central_error ortalamadan arındırılmış özel aktarımın tek uyum denklemindeki kalandır. maxwork eski ortalama varsayımı altında tüm C değerleri için en büyük iş farkıdır. Merkezlenmiş aktarım yerel bir temel yasadan türetilmemiştir.
- Birim ve dönüşümler ana metindeki gibidir. Ekvator yarıçapı ve dört boyutlu indirgenmiş Planck kütlesi birimdir. Meridyen koordinatında z = cos χ kullanıldı. Basınç integralinde alt uç z = −1 alındı. Ağırlık W² sin χ dℓ ile orantılı ve toplamı birdir.

Aynı ortamda bağımsız bir geçici dizinde tekrar çalıştırılan 15 sonuç CSV dosyası ilk çıktılarla bayt düzeyinde eşleşti. Farklı sayısal kitaplıklarda son basamaklar değişebilir. Aynı girdilerden aynı sayıları elde etmek fiziksel deney veya bağımsız model doğrulaması anlamına gelmez.
