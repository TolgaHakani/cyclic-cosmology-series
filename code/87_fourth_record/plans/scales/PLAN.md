# H87-09 · Çoklu aralıklar için iç hesap planı

19 Aralık 2026. H87-08 sonrası keşif çalışması. İlk araştırma notunun önceden belirlenmiş deneyinden ayrıdır. Analitik beklentiler ve Hype'ın önceki sayıları biliniyor.

Her bir modelde 2 000 000 bağımsız geçmiş. r=0,72, s=0,9, q=0,8, v=1. Açısal hız her adımda faza o adımın başındaki değeriyle girer. Faz yenilenmesi olasılığı 1−s. Gözlem zamanları 0, d, d+g ve 2d+g. Dış uzunluklar d=2,3,4,6. Orta boşluk g=0,4,8,16,32. g=0 için aynı anda iki ayrı hazırlama gerekir.

Sırasıyla sabit hız, hızın yenilenmede a=0,5 ile yeniden seçimi, yenilenmede a/2 ile yön değişimi, frekansın her adım sonunda σ=0,03 Gauss artışı ve yalnız yenilenmede yardımcı U açısının τ=0,03 Gauss artışıyla hareket ettiği durağan kontrol. PCG64 tohumları 87910–87914. Son kontrolde exp(iΩ)=(q+exp(iU))/(1+q exp(iU)).

Temel karşılaştırma −ln[D(16)/D(0)]/16. Ek ölçüler B, başlama zamanı 0 ve 16 olan ikili A ve 0–16 ile 16–32 hız farkı. Aynı modelde aynı geçmişleri tüm takvimlerde kullanıp eşleşik kovaryansı koru. Hesap denetiminde kuramdan 6 standart hata sapmayı inceleme uyarısı say. Sentetik faz hesabından bağımsız bir kolda d=6, t=0 veya 16 rastgele atansın. Tek yönlü %5 tam binom, 131 072 ham işaret ve PCG64 tohumları 87940–87944. Etki önceden hesaplanan dört d arasından d=6 için en yüksek. Bu bir doğrulayıcı ön kayıt değildir.
