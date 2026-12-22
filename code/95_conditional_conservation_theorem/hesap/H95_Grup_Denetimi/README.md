# H95 — 16 aday rezonans kanalı ve ortak korunum

21 Aralık 2026. İlk 16 adayla sınırlı ön hesap. Makalenin sonucu değildir; genişletilmiş tarama için üst klasördeki expanded95.py ve order7.py kullanılır. ζ=800 indirgenmiş 4B model, eksen simetrili çift dereceler ℓ=2,4,6,8,10,12 ve homojen kip (13 eylem). Tam 6B sonuç değildir.

- all16.py: frekans/twist matrisi; iki spektral çözünürlük.
- group95.py: 16 adayın en yakın fazları ve aktarım yönleri, lineer ve karma-tam-sayı programlama. Band toleransı (çevrimlik faz) 1e-6 ve 1e-5 tanısal seçimlerdir, fiziksel genişlik değildir. Sıfır eylemli tanıklar yalnız faz uygunluğu gösterir; genliği sıfır olan kanal gerçekten enerji aktarmayabilir.
- coef16.py: Taylor/Floquet izdüşümleri, iki kesim. Sıfırdan farklı izdüşüm rezonans dışındaki kanallar için koordinat bağımsız normal form katsayısı kanıtı değildir. Üçüncü/dördüncü dereceli potansiyel ve arka plan geri etkisi kullanılır.
- cert95.py: ağırlıkların rasyonel/tam sayı kontrolü ve serbest geçişler için yapay büyüme yolu. Fiziksel yörünge değildir.
- dynamics95.py: tüm 16 kanal açık, yalnız duyarlılık amaçlı Hamilton modeli. Katsayılar izdüşüm büyüklüğünden alınır, seçilen işaretler pozitiftir. Rezonans genişlikleri veya tam fiziksel kuplajlar olarak yorumlanamaz. Dört rastgele başlangıç (sabit tohum), 20000 çevrim, 401 çıktı. İki tolerans.
- kanallar.csv: mertebe, faz farkı, izdüşüm, 13 bileşenli aktarım vektörü. Eylem sırası: 0,2a,2b,4a,4b,6a,6b,8a,8b,10a,10b,12a,12b.

Yeniden üretim: Python 3, numpy scipy sympy. test95 alt klasöründe OPENBLAS_NUM_THREADS=1 ile sırasıyla python -B all16.py, group95.py, cert95.py, coef16.py, dynamics95.py. Grup taramasında küçük bağıl sayısal farklar gruplaştırma eşiklerinin uzağında sonuçları değiştirmez.

Analitik sonuç: Eylem I>=0; aktarım vektörü d; w>0 ve d·w=0 ise J=w·I korunur. Sabit aktif kanal birleşimi {1,2,4,9,11,13,14,16} için w=(9,4,11,8,8,7,4,4,13,13,8,4,8), max/min=13/4. Toplam I ≤1e-8 ve faz bandı 1e-6 veya 1e-5 koşulunda 16 aday arasından mümkün kanalların birleşimine bu ağırlık yeter. Hard cutoff modelinde toplam ilk eylem < 4e-8/13 ise ilk çıkış argümanı ile bölge içinde kalır. Diğer kanallar, model kalanı veya gerçek 6B etkileşimleri dahil değildir.

Serbest ardışık aktarım: ilk 15 kanal w=(27,79,227,95,118,130,227,64,475,96,464,27,652), 16 tek başına w=birler. Bir gidiş dönüş için kaba çarpan 652/27. Tüm 16 için tam sayı sertifikası cA=(1,45,0,...), c=(-11,10,40,0,-46,4,53,36,10,0,32,0,0,-11,34,-18). Uygun pozitif başlangıç ile yapay transfer dizisi tekrar edilebilir, ancak faz/enerji koşulları ile uyumlu olmak zorunda değildir.

Duyarlılık modeli: H=∑σ_i θ_i I_i + 1/2 I^T diag(σ)α T I + 2∑κ_c Re(z^r); burada negatif kuvvetler eşlenik ile temsil edilir ve κ=|izdüşüm|T/çıktı çokluğu. S=∑I, |dS/dn| ≤ ∑ 2|∑d_i|κ ∏ (|r_i|/p)^{|r_i|/2} (2S0)^{p/2} = C, S ≤ 2S0 bölgesinde. Bu modelde ilk çıkışa kadar S0/C çevrim alt sınırı (tam sayı aşağı yuvarlanır). Pozitif katsayılar ve kesilmiş Hamilton fonksiyonu varsayımına bağlıdır. Gerçek sistem için C ve sayısal üst sınır hesaplanmış değildir.
