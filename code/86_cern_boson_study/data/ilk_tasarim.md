# Makale 86 · Önerilen tek örneklem

**Soru** — Daha önce karşılaşılmamış bir koşuldaki tek bir sonuç hakkında bilgi almak, benzer koşullarda hangi yöntemin daha çok puan getirdiğini seçmeyi kolaylaştırıyor mu?

Bu bir model ve uygulanabilirlik pilotudur. Önceki H86 sonuçları biliniyor. Yeni koşullar bu sonuçlar görüldükten sonra oluşturuldu. Dış ön kayıt yapılmadı. Tasarım ve matematiksel denetim katılımcı gözlemi değildir.

## Tek örneklem çerçevesi

Kaynak, H86_Kural_Secimi.zip içindeki results/new_blocks.csv dosyasının tüm 128 satırıdır. Satırlar yapay görev grubudur. Önceki ilk 192 sistem, 32 kartlık pilot, alt düzey 128 kart, 512 uygulama, olası durum taramaları ve izin seçimleri örneklem büyüklüğüne eklenmez. Blokta G'nin puanı bir referanstır. T ile G arasındaki farktan ortak arka plan giderilir. Bu sayede G=0 ve T=4m−f olur. Bu dönüşüm iki yöntemin sırasını korur. Kullanıcı formu farklı puan çerçevesinin psikolojik açıdan eşdeğer olduğunu varsaymaz.

128 blokta dört ayrı (m,f) koşulu vardır. Kaynakta tekrarlanma sıklığı korunur. Kısa uygulamada dördü dörder kez sunularak eşitlenir. Uygulamanın ilk 16 seçimi alıştırmadır. Her seçimin yalnız kendi getirisi gösterilir. Eski oturumların kararları, hedef sütunları veya gürültüleri öğrenme verisine dönüşmez.

Yeni iki yapay ortamın göreli getirisi D=4m−f+s·1[m=2]. s, +3 veya −3 olarak oturum başında bir kez atanır. İlk 128 grupta m=2 yoktur. İki ortam o tarihte gözlenmiş bütün girdi ve getirilerde aynıdır. Matematiksel karşılaştırma, arşivde gerçekte hangi ortamın var olduğu iddiasını taşımaz.

## Bir oturum

1. Dört alışma koşulunda 16 seçim. Sonuç sadece seçilen yöntem için açıklanır.
2. Sekiz ön seçim. Dört ana kart m=2, f=6,7,9,10. Dört kontrol m=1, f=3,5 ve m=3, f=11,13. Sıra rastgele. Geri bildirim yok.
3. Bir örnek m=2,f=8. T otomatik olarak denenir. Sonucun gösterilmesi veya gizlenmesi, s işaretinden bağımsız eşit olasılıkla atanır. Bu örnek puanlanmaz.
4. Aynı sekiz kart yeni sırayla. Geri bildirim sona kadar yoktur. Oturumda toplam 32 seçim ve tek bir örnek vardır. Aynı kişinin karşılaştırmaları bağımsız kişiler gibi sayılmaz.

## Birincil karşılaştırma

Bir kişide dört ana kartta daha yüksek getirili seçeneğin seçilme oranının son ve ilk tur arasındaki farkı d olsun. Her s için sonuç gösterilen grubun d ortalamasından gösterilmeyen grubunki çıkarılır. İki s içindeki farkların aritmetik ortalaması tek ana sonuçtur. Pozitif değer, bilgi verilen grupta daha iyi uyumla tutarlıdır. İnsan örneğinin birimi kişi ve ilk tam oturumudur. Gruplar arası çıkarım için birden çok bağımsız kişi, açıklanmış örneklem gerekçesi, eksik veri ve önceden görülme denetimi gerekir. Dört koşuldan herhangi biri boşsa ana karşılaştırma raporlanamaz. Grup sonuçlarına bakıp örnek sayısı seçilmez. Yarıda kalan oturumlar ayrıca kaydedilmelidir. Mevcut deneme kişisel kullanım içindir. Katılımcı sayısı veya anlamlılık kararı bu yapay verilerden elde edilmez.

Kontrol kartlarındaki değişim ikincil bir gözlemdir. Ana puana katılmaz. Fiyatı ve kart sayısını kullanan basit bir algoritma aynı davranışı üretebilir. Bir etki bulunsa bile kişisel irade, özgürlük veya yaratıcı hakkında bir sonsal olasılık elde edilmez. Özellikle tek örneğin neden genellenebileceği insanlara açıklanmadıkça kusursuz uyum beklenmez.

## Örneklem seçiminin sınırı

Dört ana kart, kullanılan ücret ızgarası 0…16 tam sayıları içinde işareti kesin olarak tersine dönen ve örnek olarak gösterilmeyen tüm fiyatlardır. m=2 iken 5 ve 11 fiyatlarında ortamlardan birinde eşitlik vardır. 8 yalnız bilgilendirmede kullanılır. Kontrol kartları her iki tarafta birer puanlık net avantaj veya dezavantaja sahiptir. Tam ızgara ve tüm dışlamalar sonuç dosyasında kayıtlıdır. Bu özel seçimin amacı ortamları ayırmaktır. Bütün mümkün durumların sıklığını tahmin etmez.
