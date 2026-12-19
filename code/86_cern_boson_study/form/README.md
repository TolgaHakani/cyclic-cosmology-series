# H86 · Individual pilot / Bireysel pilot

Open H86_Experiment_EN.html or H86_Deney_Formu_TR.html locally. Both have the same design. The form runs offline. Reloading discards the session. At the end the user can download a CSV. The archive contains no participant data.

TR · İki form aynı tasarımı kullanır. HTML dosyasını tarayıcıda açın. Form çevrimdışı çalışır. Yenileme oturumu siler. Son ekranda CSV dosyasını indirebilirsiniz. Pakette katılımcı verisi yoktur.

## Exported rows / CSV satırları

| Steps | Phase | Number of choices |
|---|---|---:|
| 1–16 | Practice / Alıştırma | 16 |
| 17–26 | Before / Önce | 10 |
| 27 | Example / Örnek | 0 |
| 28–37 | After / Sonra | 10 |

The example uses m=2, f=8. The sign s and the example disclosure flag are assigned independently with equal probabilities once per session. Only the chosen score is revealed during practice. Both test phases withhold scores. In each phase, core accuracy uses four m=2 items at fees 6, 7, 9, 10. Guard accuracy uses two m=2 items at 4 and 12. The four original control items use m=1 or 3. Each phase is independently shuffled.

The primary change d is core accuracy after minus core accuracy before. Average the difference in mean d between disclosed and hidden sessions over the two signs, giving equal weight to each sign. The secondary descriptive score W is half core accuracy plus half guard accuracy in each phase. It excludes the original controls. For comparisons across signs, use equal sign weights. The individual post-example W is not a population threshold test.

TR · Ana değişim d, dört ana kartın son doğru seçim oranından ilk oranın çıkarılmasıyla bulunur. Her işaret için örneği gören ve görmeyen grupların ortalama d farkı alınır. İki fark eşit ağırlıkla birleştirilir. İkincil betimsel W puanı, her ölçümde ana kartlardaki doğru seçim oranıyla iki uç bedeldeki doğru seçim oranının ortalamasıdır. Diğer dört kontrol kartı buna girmez. Tek oturumdan nüfus düzeyinde çıkarım yapılamaz.

## Checks / Denetim

Use Python 3.10+ for analyze.py and Node.js 18+ for test.cjs. Run in this directory. The first command checks the two forms with a mock interface. The remaining commands write four synthetic examples into a fresh temporary directory and test the analyzer.

    node test.cjs
    examples=$(mktemp -d)
    node test.cjs "$examples"
    python3 -B analyze.py "$examples"/fixture_*.csv

Only verified, eligible first complete sessions from distinct volunteers may be supplied for descriptive analysis. The files have no participant identifiers, so independence, missing sessions and prior exposure must be checked separately. If any cell is empty the script reports no overall contrast. Do not combine the previous 32-choice exports with this 36-choice design.

TR · Betik farklı kişilerden uygunluğu doğrulanmış ilk tam oturumları gerektirir. Kimlik bilgisi tutulmadığından tekrar katılım, eksik oturumlar ve ön bilgi ayrıca incelenmelidir. Dört koşuldan herhangi biri boşsa grup karşılaştırması hesaplanmaz. Önceki 32 seçimlik form bu 36 seçimlik tasarımla birleştirilmemelidir.
