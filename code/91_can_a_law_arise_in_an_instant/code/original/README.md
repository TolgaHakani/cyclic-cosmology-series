# Makale 91 • İrade ve bellek için hesap notu

Makale 91 için ayrılan DOI 10.5281/zenodo.25461113

20 Aralık 2026. Ön araştırma. Bir yayın veya bağımsız gözlem verisi değildir.

Python 3.12.16 ile yalnızca standart kitaplık kullanıldı. Dosyaları aynı dizine açın. Denetimden önce SHA256SUMS içeriğini kontrol edebilirsiniz.

- `python3 kontrol.py` temel örneği, iki seçenek kümesini, analitik eşikleri ve 9103 tohumlu ilk 128 yapay denemeyi yeniden üretir. Standart çıktı sonuc.txt dosyasındadır. Ana metinde kullanılmayan ek duyarlılık kontrolünde iki koşulda doğru A olasılıkları 0,2 ve 0,8 olarak varsayılır. İki model tahmininin farkı e ile sınırlıysa en küçük azami hata max(0, (0,6−e)/2) olur.
- `python3 sinama.py` PROTOKOL.md ve tohum.txt ile 384 yeni yapay kararın sonuçlarını üretir. Standart çıktı yeni_sonuc.txt dosyasındadır. İlk 128 satır birincil kol, sonraki iki kol betimseldir. Karar sütunlarında 1 A, 0 B'dir. u=0 madde, u=1 ışınım. g=0 farklı tür, g=1 aynı tür. İlk yapay CSV'deki M ve R harfleri madde ve ışınımdır. Diğer tablolardaki sayısal R son ölçek çarpanıdır. Ölçek kolları bağımsız biçimde yorumlanır.
- `python3 kubit.py` tek klasik bit için tüm kodlayıcı ve çözümleyicileri sayar, bir kübit için olasılıkları matrislerden hesaplar ve deney gücünü verir. Standart çıktı kubit_sonuc.txt dosyasındadır. kubit.csv, 8 gürültü ayarının her biri için 16 girdi içerir. Satırlar ölçülmüş olay değildir. Bu ek ilk protokolden sonra oluşturuldu.
- Yeniden çalıştırma, üretilmiş CSV dosyalarını aynı klasörde günceller. Platforma bağlı son basamak farkları olabilir. Denetim için orijinal kopyaları koruyun.

Bağımsız denetimler, dört hücreli karar sınırını, örnek sayısını ve üç ölçekteki hesabı kapsıyor. Kübit belleği ele alan ek, bu denetimlerin kapsamı dışında kaldı.

Fiziksel ve felsefi kaynaklar, yorum ve kullanım sınırları eşlik eden H91_Irade_Arastirma_Notu.pdf içindedir.
