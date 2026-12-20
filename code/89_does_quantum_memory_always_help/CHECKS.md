# Denetim sırası / Verification guide

## 1. Blok modelinin eşiği / Block threshold

**TR** — Bölüm 5’te karmaşık bir işlem elemanından tek dalın puanına geçilir. Denklem (5.7) ve (5.8) açıyı cebirsel olarak ortadan kaldırır. İlk aralıkta altı matris koşulunun ilk dördü tekil olabildikleri için metinde doğrudan ispatlanır. Son ikisi için kapalı aralık hesabı yapılır. Orta parçada köşeler tam kesir, doğru parçaları dışbükey birleşimdir. Son parçada ilk çarpım bazına dönülür.

**EN** — The complex-branch reduction and the angle-independent sufficient conditions are derived in Section 5. In the first region the first four conditions have analytic proofs allowing singular matrices. The two remaining matrices are bounded by interval arithmetic. Exact vertices, affine interpolation and conjugation handle the middle region. The last region uses a direct determinant in the original product basis.

| File | Check |
|---|---|
| code/vertices.csv | Four rational inputs for Table 1. Terminating decimals are exact. |
| results/intervals.csv | Divide the interval endpoints and the six lower pivot bounds by 10¹². Indices run from 0 through 1023. |
| results/minors.csv | All 64 leading principal minors of the six matrices at the four vertices. |
| results/certificate.txt | Root bracket, minimum pivot, minimum minor, chord margins and final determinant margin. |

The smallest pivot lower bound is 0.037782130105. The smallest leading minor is 1033650544221/10¹⁶. The interval certificate uses integer endpoints and rounds outwards. Only the last two matrices of the first region need a strict positive margin.

## 2. Sıralı ölçüm / Sequential readout

**TR** — Dördüncü ölçüm sabit X’tir. Alıcı üçüncü kaydı işledikten sonra yalnız klasik sonuçları tutar. Bölüm 6’daki determinant özdeşliği iki birim çemberin rasyonel parametreleriyle doğrulanır. Paydalar kaldırılınca üç değişkende derece üst sınırları 8, 8 ve 4’tür. Tam kesirlerle 9 × 9 × 5 noktada eşitlik bu nedenle bir polinom özdeşliği verir. Sonucun geçerliliği örnekleme sıklığına dayanmaz.

**EN** — The last measurement is fixed to X. After processing the third record the receiver retains classical data only. In code/seqproof.py the two circles are parameterized rationally. Clearing denominators gives degree bounds 8, 8 and 4. Exact equality at the Cartesian product of 9, 9 and 5 distinct nodes therefore certifies the polynomial identity by interpolation. The omitted circle points follow by continuity. The result is recorded in results/seqproof.txt.

## 3. Doğrudan olasılıklar / Direct probabilities

**TR** — Üç kaynak ve on üç kanal katsayısı kullanılır. Her iki CSV aynı 39 durumu farklı ölçüm düzenlerinde işler. Bunlar model hesaplarıdır. Sonuçların karşılaştırılmasında mutlak hata sınırı 10⁻¹² olarak alınmıştır. T sıfır olduğunda normalize puan üzerinden bölme yapılmaz.

**EN** — The two CSV files cover the same 39 combinations of source and channel. Full four-qubit states are built by summing source paths. The Born-rule tests include all outcomes, use absolute tolerance 10⁻¹² and compare probabilities even for T = 0. The three sources are the reference case, the alternative of Section 7 and the reference with zero gap.

- results/born.csv contains the block measurement, the immediate first readout and the weak-measurement formula. P_X14 still allows waiting for record four at the receiver. The additional check of Equation (9.1) uses the full source matrices.
- results/seqborn.csv measures the Bell basis before X on record four. Its last sign only changes the decision labels. The code sums an unobserved Pauli mixture for the channel.
- P_best_tested compares the specified scheme with classical fallback. It does not optimize arbitrary protocols above threshold. Values printed in both CSV files are rounded to 12 places.

## 4. Eşit olmayan önseller / Unequal priors

**TR** — results/priors.csv içindeki nu, Y ve K yasalarının başlangıç olasılıklarının oranıdır. Makaledeki iki satıra ek olarak 99/100 ve 1 kontrolleri bulunur. Kanal bu bölümde kusursuzdur. Y yasası seçilmişse bir yenilenmede yön değiştirme olasılığı bütün satırlarda aynıdır.

**EN** — The probability ratio nu = π_Y/π_K changes the law selected at the start of a trial. The reversal probability conditional on Y at a renewal remains a₀/2. The channel in this part is noiseless. The numerical bounds in results/priors.csv are evaluated with exact fractions. The code tests positivity first and bisects only where necessary. Columns ending in _lb are rounded down, those ending in _ub up. Joint and classical probabilities are rounded to nearest. The last displayed digit can therefore differ even when exact values coincide. Equalities in Table 2 are checked before rounding.
