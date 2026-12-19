# Makale 84 · Paper 84

**Kısmi Bellek Bir Amacı Gösterir mi?** — Hata düzeltme, üçüncü kayıt ve çıkarımın sınırı  
**Does Partial Memory Reveal a Purpose?** — Error correction, a third record and the limits of inference

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25419558](https://doi.org/10.5281/zenodo.25419558)

## Türkçe

Bu klasör makaledeki sayıları ve iki tabloyu yeniden üretir. Hesap dört parçadan oluşur. Birincisi Makale 64 ve 83'ün doğrusal faz yanıtlarıyla, iki kaydın aynı geçmişten gelip gelmediğini sınayan ikili bir deneyi kurar. İkincisi eşit olası iki geçmiş ve koşullu bağımsız, simetrik okumalar için, iki zayıf kaydın en güvenilir kayda dayanan yanlış bir kararı düzeltebildiği sistemleri üçüncü kayda bakmadan ayıran eşiği verir. Üçüncüsü üçüncü kaydı seçen kuralları karşılaştırır: ilk aday (P), iki adayın büyüğü (M), düzeltme imkânını ödüllendiren eşik kuralı (D) ve doğruluğu ödüllendiren kuralın geçiş maliyeti pozitif taraftan sıfıra giderkenki sınırı (J). Dördüncüsü iki yanıltıcı etkiyi, yani mutlak algılama eşiğini ve hızları farklı sistemlerin karışımını ele alır. Birincil sıra sınaması 552 bağımsız çift kullanır. Bu sınama D ile J'yi ayırmaz. J karşılaştırması, dilim tablosu ve ilk iki kipteki sınama ilk deneyden sonra eklenmiştir. Bütün deneyler yapaydır. Hiçbir tabloda bir yaratıcıya atanmış olasılık yoktur.

## English

This folder reproduces the numbers and the two tables of the paper. The calculation has four parts. The first uses the linear phase responses of Papers 64 and 83 to set up a binary experiment that tests whether two records share a history. The second gives, for two equally likely histories and conditionally independent symmetric readouts, the threshold that identifies before the third record is revealed the systems in which two weak records can correct a wrong decision based on the most reliable one. The third compares rules that select the third record: the first candidate (P), the larger of two candidates (M), the threshold rule that rewards the availability of correction (D), and the limit of the rule that rewards accuracy as the switching cost tends to zero from above (J). The fourth treats two sources of misleading results, an absolute detection threshold and a mixture of systems with different rates. The primary rank test uses 552 independent pairs. That test does not separate D from J. The comparison with J, the table by band and the test on the first two modes were added after the primary experiment. All experiments are synthetic. No table assigns a probability to a creator.

## Çalıştırma / Running

Python 3 with NumPy, SciPy and Matplotlib, and a POSIX shell. requirements.txt pins NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8; the tables were also reproduced with Python 3.13, NumPy 2.5.3, SciPy 1.18.1 and Matplotlib 3.11.2, and with the Haswell and Nehalem kernels of OpenBLAS. Keep the folders code, data and results as they are and run in a writable copy. No network access is needed.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

The run rewrites the thirty CSV files in results and writes five figure files there (bounds.pdf, detect3.pdf, gain3.pdf, phase.pdf, selection.pdf). The figures belong to the working report and are not used in the paper or kept in this archive.

## Betikler / Scripts

- code/common.py, code/physics.py — the weights of Paper 64, Eq. (3.3), and the pair sum of Eq. (2.2). kernel.csv is the polynomial p(r) for four events; moments.csv holds 42 comparisons of two computations; power.csv gives the exact binomial tails; phase_run.csv gives the counts of the first 5000 selected sequences in four runs (NumPy default_rng, seeds 8401–8404). The count 718 comes from the first stream.
- code/compare.py — the single integral over a common r (Eq. 2.3): origin.csv, observer.csv, counts.csv, baseline.csv, mixture.csv and backup.csv.
- code/third_model.py, code/third.py — the threshold, the eligible group and the rank probability; design3.csv is Table 1 (gains are probabilities; multiply by 100 for percentage points). trials3.csv and pairs3.csv are the three primary runs (NumPy PCG64, seeds 84101, 84102, 84103 for P, D, M). phase_lr.csv gives the likelihood ratios of Section 2.1; phase_lower.csv gives a one-sided lower-tail rule from the working report.
- code/verify.py, code/verify3.py — independent checks. direct16.csv enumerates all 65536 direction sequences; example3.csv gives worked examples of the threshold; mc3.csv compares 24 summaries with one million systems drawn from exponential gaps (seed 84105); censor3.csv treats the detection threshold with 250000 pairs (seed 84106); projection3.csv is the residual of Section 6.
- code/mix3.py — mix3.csv: the mixture of two rates fitted afterwards to the eligible fraction and the rank probability of rule D, and the design with 363 new controls.
- code/alternatives.py — added after the primary experiment. profile3.csv is Table 2 (the last row is the whole eligible group); rejection3.csv gives the probability of K ≥ 296 under P, M, D, J and the mixture; first_two.csv gives the test on U = S/R at the stationary point and at the rounded value 0.211.
- code/order.py, code/poisson.py, code/baryon.py — checks from the preliminary study that the paper does not discuss: tests conditioned on the second mode (order_test.csv, order_simulation.csv, seed 8405; bonus.csv, bonus_run.csv, seed 8406; cutoff.csv) and a comparison of published baryon-density summaries (baryon_check.csv).
- code/figures.py — the five figures of the working report.

Some column names and comments keep symbols from earlier drafts. Z1, Z2, Z3 are the integrals written 𝓘_j in the paper; rate_high and weight_low are β and ρ; the threshold h of the paper is called b in PROTOKOL.md.

## Veri / Data

data/input64.csv holds the seven rows of variant A in Table 1 of Paper 64 (DOI 10.5281/zenodo.25279360) with n, c, b/(1−c), d and p; the four-event row is used in the main model. data/baryon.csv holds six published summaries of the baryon density with their sources and locators; it is read only by code/baryon.py and is not used in the paper. All other data are analytic or synthetic.

## Yöntem kaydı / Design record

PROTOKOL.md, üçüncü kipli ana örneklem üretilmeden önce alınan yerel yöntem kaydıdır ve PROTOKOL.sha256 ile denetlenir. Dışarıda tarihlenmiş bir ön kayıt değildir. Birincil karar, 552 çiftte en az 296 kazanım isteyen tek yönlü tam binom sınamasıdır.

PROTOKOL.md is the local design record written before the main sample with a third mode was generated; PROTOKOL.sha256 checks it. It is in Turkish and is not an externally dated preregistration. The primary decision is the one-sided exact binomial test that requires at least 296 wins in 552 pairs.

Code: MIT License. Text and tables: CC BY 4.0.
