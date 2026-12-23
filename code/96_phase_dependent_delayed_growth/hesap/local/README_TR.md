# Makale 96 · Yerel evrim ve dört boyutlu ortalamalar

**23 Aralık 2026 · Araştırma eki · TH-6th Dimension Oscillation**

Başlangıç profilleri daha önceki 32 kipli hesaptan alınır. Sonraki hareketi iç açı boyunca çözüyoruz. A ve B, farklı madde varsayımlarıyla kurulmuş iki ayrı modeldir. Bunların denklem ve zaman koordinatları ayrıdır. Hiçbirinde bir dış ölçek tepesini tam durumun dönüşü olarak saymıyoruz.

## Yeniden üretim

Arşivi yeni bir klasöre açın. İlk denetimi herhangi bir dosyayı yeniden üretmeden yapın. Linux üzerinde kullanılan ortam Python 3.12, NumPy 2.3.5, SciPy 1.17 ve Matplotlib 3.10.8 içerir. İlk üç sınama için C++ derleyicisi gerekmez.

    sha256sum --quiet -c SHA256SUMS
    python3 -B report.py
    python3 -B plots.py
    python3 -B runs.py --quick --jobs 3

İkinci komut, saklanan CSV kayıtlarını okur, iki parçayı ortak noktada karşılaştırıp birleştirir, summary_A.csv, summary_B.csv ve turns.csv dosyalarını yeniden yazar. Uç değer ve yakınlık sınamalarını uygular. Üçüncü komut olcek.pdf ve aki.pdf grafiklerini yeniler. PDF üst verileri derlemeye göre değişebilir. Son komut g512, front ve half koşularını yeni bir geçici dizinde sıfırdan üretir ve dizinin yolunu yazdırır. Bunları sırasıyla out/g512.csv, fdata/front.csv ve fdata/half.csv ile karşılaştırın. Farklı kitaplık sürümlerinde yuvarlama değişebilir.

Tam hesap için aşağıdaki komut yeni bir dizin açar. Uzun koşular ilk bölüm bittikten sonra son durumdan devam eder. Hesap süresi işlemciye bağlıdır.

    python3 -B runs.py --jobs 4

İsteğe bağlı kaba ağ denetimi aşağıdaki komutla yapılır. Sınamanın amacı iki düşük çözünürlüklü koşunun sayısal bozulmasını yeniden görmektir. Sonuç fiziksel tekillik olarak kullanılmamalıdır.

    python3 -B runs.py --coarse --jobs 2

Kök dizindeki k32.npz ve k32fine.npz doğrudan çalıştırmaya hazırdır. Bunları önceki IX hesabının arşivdeki girdilerinden yeniden çıkarmak için temiz bir kopyada aşağıdaki komutları çalıştırın. İlk iki dosyanın coeff ve params dizilerini önceki kopyayla karşılaştırın. Bu işlem önceki tüm 32 kip taramasını yeniden çalıştırmaz.

    g++ -O3 -std=c++17 -fPIC -shared IX/h96_flow/force.cpp -o IX/h96_flow/force.so
    python3 -B seed.py IX

Makale_96_Yerel_Evrim_TR.tex için XeLaTeX, Latin Modern Roman ve DejaVu Sans gerekir. Grafikler aynı dizindeyken iki kez derleyin.

    xelatex -interaction=nonstopmode -halt-on-error Makale_96_Yerel_Evrim_TR.tex

## Veri haritası

* runs.py dosyasındaki A, B ve M dizinleri, her koşunun ağını, zaman adımını, örnekleme sıklığını, filtre ve denklem parametrelerini tanımlar. A için evolve.py, B için flux.py, A'nın devamı için more.py kullanılır. Başlangıç verisini seed.py dönüştürür. IX yalnız bu dönüşümün gerektirdiği kaynakları ve girdileri kapsar.
* A ana serisi out/x768.csv ve out/more_x768.csv dosyalarındadır. İkinci dosyanın ilk kaydı t=120 ortak noktasını tekrarlar. report.py bu satırı bir kez sayar. Toplam 3401 ayrı kayıt vardır. out altındaki uzun koşuların NPZ dosyalarında son durum last anahtarıyla saklanır. x384 ve x512 ağ denetimidir. weaker daha zayıf filtre, xlam farklı kısıt terimidir. check384 iç geometrisi durağan tam çözümü sınar.
* B için fdata/half2.csv düzeltilmiş ortalamayı, front.csv, tight.csv ve stiff2.csv ise sırasıyla üç farklı başlangıç veya basınç seçiminde akı koşulunun bozulduğu aralıkları verir. summary_B.csv içindeki hata üst değerleri ilgili serinin en çok t=4'e kadar olan kayıtlarından, ilk ihlaller ise kayıtların tümünden gelir. Boş hücre, olayın o örneklerde görülmediğini belirtir. Durgun çerçeve koşulunun kaybından sonraki evrimin fiziksel yorumu açık kalır.
* bratio dış ölçeğin kendi başlangıcına oranıdır. area iç alanın denge alanına oranıdır. İlk grafikte area ayrıca ilk değerine bölünür. Yüzde değişim 100 × (1,00220768594 / 0,99629260914 − 1) ile hesaplanır. T, A'da iç kinetik terimin ağırlıklı ortalamasıdır. Ölçülen profil farkı bölüm 02'de tanımlıdır. Hconstraint ve Mconstraint ağırlıklı normlardır. Dönüş zamanları H'nin işaret değiştirdiği kayıt çiftlerinden doğrusal ara değerleme ile bulunur. Aralığın uçları turns.csv dosyasına ayrıca yazılır.
* A'da balance, iç enerjinin değişimi ile sayısal olarak tümleştirilen genişleme ve iş terimlerinin toplamıdır. integral_direct eski üstel kaynakların yeni hareket üzerinde ne kadar farklı bir ortalama verdiğini sınar. B'de c4_naive yerel genişleme varyansı ve eğrilik düzeltmesi çıkarılmış, c4 bu terimler dahil edilmiş Friedmann kalanı, total_balance bütünleşik enerji denetimidir. Bunlar zaman ve uzayda sürekli hata üst sınırları değildir.

## Uygulanan uzaysal denklemler

PDF'deki basınç, aktarım, korunum, ortalama ve kısıt denklemlerine ek olarak kodun yerel ivmelerini burada veriyoruz. Asal ℓ türevi, nokta ilgili modelin zaman türevidir. Aşağıdaki A harfi formüllerde dış uzay metrik çarpanıdır. Model A'da A=aN, model B'de A=a₀Weᵖ. Meridyen yönü ℓ, azimut φ'dir.

\[
 ds^2=-N^2 dt^2+A^2 d\Sigma_K^2+e^{2u}d\ell^2+R^2e^{2\nu}d\varphi^2,\qquad
 R=\sin\chi,\quad d\ell=Jd\chi,\quad J^2=1+63\sin^2\chi .
\]

\(W'=\kappa_W R\) ve uç değerleri 0,8 ile 1,2'dir. \(a_W=(\ln W)'\), \(D=R'/R\), \(\mathcal K=64/J^4\) ile
\[
 F=\mathcal K-2a_W D+3a_W^2,\qquad V=-4a_W D-6a_W^2 .
\]
Alan denkleminde \(B(f)=F(f)J(f)^2\), \(\mathcal D(f)=F(f)\sin^2 f\) ve \(V(f)\) kullanılır. Kodda açısal tek fonksiyon \(f-\chi\) olarak tutulur. Diğer kısaltmalar
\[
 \alpha=(\ln A)',\quad \eta=(\ln N)',\quad d=D+\nu',\quad U=N^2 e^{-2u},\quad
 L_b=\mathcal K-2D\nu'-(\nu')^2-\nu''+u'd,\quad
 K_1=UB(f')^2,\quad K_2=N^2 e^{-2\nu}\mathcal D/R^2
\]
biçimindedir. Formüllerdeki \(\eta\), runs.py içindeki basınç seçeneği eta ile karıştırılmamalıdır. \(C=(G-T)(n,n)\) için ivmelere katılan kısıt terimlerinde \(N^2 C\) kullanılır. İki modelde de
\[
 \ddot f+\Gamma\dot f
 =U[f''+(\eta+3\alpha+d-u')f']
 +\frac{B_{,f}}{2B}(U(f')^2-\dot f^2)
 -\frac{N^2}{B}\left(V_{,f}+\frac{e^{-2\nu}}{2R^2}\mathcal D_{,f}\right).
\]

**Akısız A** için \(\Gamma=3H\), \(\eta=\alpha\), \(P=P_r+P_L\). Basıncı belirleyen ek koşul kesit ortalamasına bağlıdır.
\[
 \ddot p+3H\dot p=U[\alpha'+(d-u')\alpha+4\alpha^2]
 +(N^2 V-P)/2-3(\dot H+k+2H^2)/2-\mathcal T/4-\lambda N^2 C/2,
\]
\[
 \ddot\sigma+3H\dot\sigma=(K_1-K_2)/2+2U[\alpha'+(\alpha-u'-d)\alpha].
\]

**Akılı B** için \(\Gamma=0\), \(S_x=\sum_i(1+w_i-2\beta)Y_i/4\), \(S_I=\sum_i(1-3w_i+2\beta)Y_i/4\), \(Z_f=N^2V/2+\lambda_fN^2 C\). Böylece
\[
 \ddot p=U[\alpha'+(d-u'+3\alpha+\eta)\alpha]-2KN^2/A^2+Z_f+S_x,
\]
\[
 \ddot u=U[-L_b+3(\alpha'-u'\alpha+\alpha^2)+\eta'-u'\eta+\eta^2]+Z_f+S_I+K_1,
 \qquad \ddot\nu=U[-L_b+3d\alpha+d\eta]+Z_f+S_I+K_2 .
\]
Ana katsayılar A için \(\lambda=1/2\), B için \(\lambda_f=1/8\). Bu ekler kısıt yüzeyinde sıfırdır. Bileşenlerin başlangıçta nasıl paylaştırıldığı ve hangi gözlemciye göre basınç tanımlandığı fiziksel sonuçları etkiler.

## Sınır

Bu bir sonlu süre ve eksenel simetri sınamasıdır. Başlangıç yüzeyindeki 32 kip verisini uzaysal olarak evrimleştirmek, bütün altı boyutlu pertürbasyonları kapsamaz. Düzgün çözüm varsa kısıtların korunması, çözümün sonsuza kadar düzgün kalacağını göstermez. Dış ölçeğin dönmesi de iç hareketin dönmesi için yeterli değildir.
