# Makale 85 · Paper 85

**İlk Yeterli Kayıt Neden Değişir?** — Ortak faz, seçim kuralları ve tek okumayla sınama  
**Why Replace the First Sufficient Record?** — A shared phase, selection rules and a test with one reading per system

Tolga Hakani · Döngüsel Kozmoloji Serisi / Cyclic Cosmology Series · 2026  
DOI [10.5281/zenodo.25421878](https://doi.org/10.5281/zenodo.25421878)

## Türkçe

Bu klasör makaledeki sayıları, üç tabloyu ve Şekil 1'i yeniden üretir. Makale, her sistemden yalnızca bir seçilmiş kayıt gözlendiğinde seçim kuralının sınanıp sınanamayacağını sorar. Kurallar şunlardır: ilk aday (P), eşiği aşan ilk aday (D_n), ikinci aday ilkini ve eşiği geçerse geçiş (J) ve iki adayın büyüğü (M). İki eşik koşulu yalnızca D_n ile bağdaşmayan en küçük payı verir. Üçüncü bir koşul bu eşdeğerliği sıfırdan farklı her açıda bozar. Ortak fazdan türetilen iki aday için birincil yapay deneyde 1968 sistemde 689 başarı elde edildi. Ret için gereken eşik 691 idi. Aynı tasarımın 8000 tekrarında ret oranı %80,15'tir. Rastgele atama yapılamıyorsa belirli bir kalıcılık modeli altında gizli hız karışımlarını dengeleyen bir örnekleme kuralı verilir. Bütün deneyler yapaydır. Gerçek kozmolojik veri kullanılmadı. Hiçbir tabloda bir yaratıcıya atanmış olasılık yoktur. §7'deki (7.2) bağıntısı Makale 84'teki koşullu ağırlık λ₈₄ = P(𝒢 | ℋ) ile yaratıcı görüşünün önseli P(ℋ)'yi ayırır. İkisine de sayısal değer verilmedi. λ₈₄, §5.5'te ölçüm hatasının sınırı olarak kullanılan λ'dan ayrıdır.

## English

This folder reproduces the numbers, the three tables and Figure 1 of the paper. The paper asks whether a selection rule can be tested when only one selected record is observed per system. The rules are: the first candidate (P), the first candidate above threshold (D_n), a switch to the second candidate when it beats both the first and the threshold (J), and the larger of two candidates (M). Two threshold conditions give the smallest fraction of systems incompatible with D_n. A third condition breaks this equivalence at every nonzero angle. For two candidates derived from a shared phase, the primary synthetic experiment gave 689 successes in 1968 systems, below the rejection threshold of 691. Across 8000 repetitions of the same design, the rejection rate is 80.15%. When random assignment is unavailable, a sampling rule balances mixtures of latent rates under a specific retention model. All experiments are synthetic. No real cosmological data are used. No table assigns a probability to a creator. Equation (7.2) in Section 7 separates the conditional weight λ₈₄ = P(𝒢 | ℋ) of Paper 84 from the prior probability P(ℋ) of the creator hypothesis; neither is given a value. λ₈₄ is distinct from the λ used in Section 5.5 as a bound on measurement error.

## Çalıştırma / Running

Python 3 with NumPy, SciPy and Matplotlib, and a POSIX shell. requirements.txt pins NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 (run with Python 3.12.16); the tables were also reproduced unchanged with Python 3.13, NumPy 2.5.3, SciPy 1.18.1 and Matplotlib 3.11.2. Do not run Python with optimisation flags, which disable the assertions. Keep the folders as they are and run in a writable copy. No network access is needed.

    sha256sum -c SHA256SUMS.txt
    sh reproduce.sh
    sha256sum -c SHA256SUMS.txt

reproduce.sh checks PROTOKOL.md, rewrites the thirteen CSV files in results, writes Figure 1 as results/angle_TR.pdf and results/angle_EN.pdf, and finally runs check_text.py. The figure files are not in the SHA list. Last digits or page layout may differ with other fonts and library versions.

## Betikler / Scripts

- code/single.py — the primary single-read experiment (NumPy PCG64, seed 85201): single_observed.csv holds, for each of the 1968 systems, the selected squared score, the arm (0 low, 1 high, 2 control), the index and the success; single_first.csv gives the counts of four models on the same latent inputs. single_trials.csv and single_repeats.csv give the 8000 repetitions (seed 85202) and their summary; the four models in a row are correlated. right_angle.csv gives the right-angle design with a bounded measurement error (seed 85203): the true vector angle is shifted uniformly within [−arcsin λ, arcsin λ] and the amplitude is multiplied by cos(arcsin λ), so the relative error is at most λ.
- code/transport.py — 1052 separate linear programs for the finite coupling (transport.csv).
- code/phase_check.py — the variance of the raw phase responses and the bounds of the appendix (phase_check.csv), built from variant A of Table 1 in Paper 64.
- code/passive.py — the latent-rate experiment by numerical integration and by two million simulated systems: passive.csv, passive_components.csv, passive_check.csv. These are not combined with the primary phase experiment.
- code/checks.py — design thresholds, a replay of every record of the primary sample, arc overlaps at 101 angles and 88572 class sequences: design.csv, angles.csv, interval.csv. The interval is the two-sided exact binomial interval added after the primary decision. The script also checks the earlier archive.
- code/figures.py — Figure 1 in both languages from the same data.
- check_text.py — checks that the mathematics of H85_TR.tex and H85_EN.tex agree and that the three tables of the paper match the CSV files.

## Ön sınama / Preliminary test

old/H85_Sinamalar_R1.zip is the earlier calculation package with the preliminary test cited in Section 4.2 (a = 0.09, b = 0.49, G = 0.204; 311 systems with at least 118 successes, power 0.80096; the same row is in results/design.csv). Its first synthetic sample gave 19/30 and did not reach its own prespecified threshold. Extract it in a separate folder and run its own reproduce.sh to regenerate its 16 tables and 3 figures.

## Veri / Data

data/input64.csv holds the rows of variant A in Table 1 of Paper 64 (DOI 10.5281/zenodo.25279360). All other data are analytic or synthetic.

## Yöntem kaydı / Design record

PROTOKOL.md, yeni birincil örneklem üretilmeden önce, kuramsal tasarım görüldükten sonra yazılan yerel yöntem kaydıdır ve PROTOKOL.sha256 ile denetlenir. Dışarıda tarihlenmiş bir ön kayıt değildir. Birincil karar, 1968 sistemde en az 691 başarı isteyen tek yönlü tam binom sınamasıdır.

PROTOKOL.md is the local design record written before the new primary sample was generated and after the theoretical design was seen; PROTOKOL.sha256 checks it. It is in Turkish and is not an externally dated preregistration. The primary decision is the one-sided exact binomial test that requires at least 691 successes in 1968 systems.

Code: MIT License. Text and tables: CC BY 4.0.
