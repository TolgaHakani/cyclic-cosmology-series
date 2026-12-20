# Makale 87 · Sayısal denetim / Paper 87 · Numerical checks

Paketin ana dizininde Python 3.12.16 ile sınanan komutlar aşağıdadır. Bağımlılıkların kurulumundan sonra sayısal denetim çevrimdışı çalışır. `sh reproduce.sh` iki iç planı doğrular, on betiği geçici dizinde çalıştırır ve 27 CSV dosyasının adlarını ve baytlarını karşılaştırır. Kaydedilen tabloları değiştirmez.

Run these commands from the package root. The numerical audit runs offline once dependencies are installed. It checks both plan digests, executes ten scripts in a temporary directory and compares the names and bytes of all 27 CSV files. The archived tables remain untouched. Tested with Python 3.12.16.

    python3 -m pip install -r requirements.txt
    sh reproduce.sh

## Tablolar / Tables

Çıktılar `results/` altındadır. Aşağıda dosya adlarının `.csv` uzantısı atlanmıştır. All tables are in `results/`. The list omits the `.csv` extension.

| Betik / Script | Çıktılar / Outputs | Hesap / Calculation |
|---|---|---|
| check87.py | states, four, mixtures | Tam kesirle durumlar ve görünürlük / Exact state and visibility checks |
| pilot87.py | first, simulation, power | İlk ham işaretler, tekrarlar ve güç / Initial raw signs, replications and power |
| gap87.py | gaps, gap_power | Bekleme süreleri ve tasarım hesabı / Waiting times and projected power |
| one_axis.py | one_axis | Tek eksen ve yönlü sürüklenme / Single axis and directed drift |
| scales.py | curves, rates, pairs, contrast, curvature, raw_pair | Beş model, dört dış aralık ve ayrı ikili sınama / Five models, four outer intervals and a separate two-record test |
| extra.py | G, nodes, harmonics, discrete, pair_repeats, four_counts, matched_rate | Ağırlıklı varyans, kuadratür, sayımlar ve eşlenmiş hız / Weighted variance, quadrature, counts and matched rate |
| clock.py | dial, windows, dial_phase | Gösterge ayarı ve çalışma hızı / Display setting and running rate |
| dials.py | two_clocks | İki saatin karşılaştırması / Two-clock comparison |
| trace87.py | trace | Ortak durumlar ve Pauli ayarları / Trace distance and Pauli settings |
| review87.py | — | Saat geçmişleri, §8.2 ortalamaları ve üç model çifti; tablo yazmaz / Clock histories, Section 8.2 averages and three model pairs; writes no table |

## Yorum / Interpretation

- Veriler yapaydır. `plans/initial/` ilk işaret sınamasını, `plans/scales/` daha sonraki keşif hesabını belgeler. İki plan da iç kayıttır. Başlangıç koşuları, benzetim tekrarları ve kuramsal güç ayrı tutulur.
- `gaps` ile `curves` içinde aynı modelin bekleme süreleri ortak geçmişleri kullanır. `rates` ve `contrast` için eşleşik kovaryans hesaba katılır. `raw_pair` yeni geçmişler kullanır. `pair_repeats` ve `four_counts` binom sayımlarıdır. `fraction_positive` test gücü değildir.
- All data are synthetic. The internal plans distinguish the initial sign test from the later exploratory study. Retain the first runs separately from repeated counts and theoretical power.
- Within each model, waiting times in `gaps` and `curves` share histories. The reported rates and contrasts account for paired covariance. The `raw_pair` trial uses fresh histories. The `pair_repeats` and `four_counts` tables use binomial draws. The positive fraction alone gives no test power.
- Sayısal kitaplıklar ve platformlar arasında son basamaklar değişebilir. The last digits can vary across numerical libraries and platforms. `figures.py` and `clock_fig.py` are separate illustration steps.
