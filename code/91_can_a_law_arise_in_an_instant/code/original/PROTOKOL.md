# Makale 91 • İkinci sınama

20 Aralık 2026. Bu yerel çalışma planı yeni örnek çekilmeden önce donduruldu. Bir sicile gönderilmedi. Tohum 9103 ile yapılan önceki 128 satır kod denetimi olarak ayrı tutulur.

## Model

Arka plan biti u=0 madde (m=3/2), u=1 ışınım (m=2). Hedef biti g=0 farklı tür, g=1 aynı tür. Her iki bit her denemede yeniden, bağımsız ve eşit olasılıkla çekilir. Her iki yol da açıktır. Hızlar A=0,10 ve B=0,15. x ilk parçacıkların sağ kalan payıdır. x(1)=1 ve dx/da=−γ a^(m−1) x. Doğru yol, iki bağımsız çekilişin farklı (2x(1−x)) veya aynı (1−2x(1−x)) tür olma olasılığını hedefe göre yükseltendir. Eşitlikte A seçilir. Son ölçek çarpanı R'dir. Etiketler kapalı ifadeye başvurmadan 512 ve 2048 adımlı RK4 ile ayrı hesaplanır. Farklı etiket görülürse çalışma durdurulur ve bildirilir.

## Karar kuralları ve numune

Birincil karar verici iki yolun puanlarını x=exp[−γ (R^m−1)/m] üzerinden hesaplar. Denetim için daima A, u VEYA g, u özel VEYA g (XOR) ve eşik kuralı çalıştırılır. Bit 1 yol A anlamına gelir. Eşik kuralı farklı tür için (R^m−1)/m ≥ 5,623991486459236 ise A, değilse B seçer. Aynı türde cevap terslenir. Hiçbiri sonuçlardan sonra ayarlanmayacaktır.

Tek bir yeni rastgele tohum oluşturulup kaydedilir. Python Random ile sırayla üç bağımsız bit çifti dizisi üretilir. İlk 128 tur R=4, sonraki 128 tur R=3, son 128 tur R=5 kullanır. Her tur önce u sonra g çekilir. Kollar birleştirilmez. Tek birincil test ilk 128 turda kapalı ifadeyle çalışan karar vericinin en az 108 doğrusu olmasıdır. Aynı yön sınıfına karşı %1 tek taraflı eşik kullanılır. Her adım geçmişe koşullu olarak aynı yön varsayımını sağlamalıdır. Diğer karşılaştırmalar betimseldir. R=3 ve R=5’te aynı %75 sınırı varsayılmaz.

## Beklenti ve sınırlar

R=4’te iki farklı işlem aynı sonucu verebilir. R=3 ve R=5’te salt bit kuralı ölçeği görmez. Puan ve eşik kuralları ölçeğe erişir. Dört olası girdi çifti her ölçek için ayrıca eksiksiz taranır. Bu çalışma, belirli bir modelde kural karşılaştırmasıdır. Kozmolojik gözlem, insan deneyi, bilinç veya yaratıcı olasılığı değildir.
