"""H96 I–IX. Arşivlerdeki kayıtları yeniden çözüm yapmadan karşılaştırır."""
import csv
import math
from io import BytesIO, StringIO
from zipfile import ZipFile

import numpy as np
from verifyarc import files


def denetle(kosul, ad):
    if not kosul:
        raise ValueError("Uyuşmayan kayıt: " + ad)


def yakin(a, b, ad):
    denetle(math.isclose(float(a), float(b), rel_tol=2e-10, abs_tol=2e-11), ad)


def tr(x, basamak=6):
    return f"{x:.{basamak}f}".replace(".", ",")


arsiv = dict(enumerate(files(), 1))


def satirlar(i, ad):
    with ZipFile(arsiv[i]) as z:
        yol, = [f for f in z.namelist() if f == ad or f.endswith("/" + ad)]
        return list(csv.DictReader(StringIO(z.read(yol).decode("utf-8-sig"))))


# I–III. İki farklı faz hesabının adayları ve potansiyel monomları.
def aday(i, ad):
    return {tuple(int(r[f"r{j}"]) for j in range(13)) for r in satirlar(i, ad)
            if float(r["entry"]) <= 1e-9}


a = aday(1, "candidates14.csv")
denetle(a == aday(3, "new_candidates.csv") and len(a) == 143, "faz taraması")
v = satirlar(2, "vertices.csv")
sayilar = [sum(int(r["degree"]) == p for r in v) for p in (3, 4)]
denetle(sayilar == [1912, 16670], "monomlar")
print("I–III   Faz bandında aynı 143 aday. Kübik ve dördüncü derece sayıları 1912 ve 16670.")

# IV–VI. Örneklenen enerji aktarımı, birincil bant ve durağan eyer.
r, = [r for r in satirlar(4, "comoving_energy.csv") if r["n"] == "12" and r["law"] == "fixed_area"]
tepe = float(r["peak_fraction"])
denetle(int(r["peak_cycle"]) == 69 and 0.99929 < tepe < 0.99930, "alan enerjisi")
b = satirlar(5, "bands.csv")
denetle(len(b) == 12 and all(not float(x["edge0"]) <= float(x["driver_freq"]) <=
        float(x["edge1"]) for x in b), "birincil bant")
u = [float(r["U"]) for r in satirlar(6, "barrier.csv") if r["modes"] == "24"]
denetle(len(u) == 2 and abs(u[0]-u[1]) < 2e-12 and min(u) > 0.0003022, "eyer")
print(f"IV–VI   Alan payı %{tr(100*tepe,5)}. Birincil bantta 0/12. Eyer düzeyi {tr(u[-1],10)}.")

# VII–VIII. C ailesinden s = 0,500 denge koluna geçiş.
c, = [r for r in satirlar(7, "family_12_120.csv") if r["j"] == "2"]
e, = satirlar(8, "equilibrium.csv")
yakin(c["D"], e["D"], "D")
yakin(float(c["L"])/2, e["Lambda"], "Lambda")
w = [float(r["omega"]) for r in satirlar(8, "h96d_balance/spectrum.csv")]
yakin(2*math.pi/w[3], e["Tplus"], "T+")
yakin(w[3]/w[0], e["R"], "frekans oranı")
print(f"VII–VIII   Frekans farkı {tr(w[1]-2*w[0],9)}. Göreli faz dönemi {tr(w[3]/(w[1]-2*w[0]),2)} T+.")


def tablo(ad):
    return satirlar(9, "h96f_32/" + ad + ".csv")


def seri(ad, son=1056):
    yol = "H96_Dokuzuncu_Hesap/h96f_32/audit/" + ad + ".npz"
    with ZipFile(arsiv[9]) as z, np.load(BytesIO(z.read(yol)), allow_pickle=False) as d:
        t, s, r = (d[k][:16*son+1] for k in ("t", "S", "R"))
    denetle(t.size == 16*son+1 and t.shape == s.shape == r.shape
            and np.allclose(t, np.arange(t.size)/16, atol=1e-9, rtol=0)
            and np.isfinite(s+r).all(), ad)
    return t, s, r


# Yalnız 12 kipteki iki büyük genliğin ilk aşım örnekleri ve indirgemeden gelen B.
model = {}
for row in tablo("delay_fit"):
    sl, B = int(row["sl"]), float(row["B"])
    x1, x2 = float(row["x1"]), float(row["x2"])
    def ilk12(x):
        t, s, _ = seri(f"p{sl}_{round(x*1e6):05d}")
        return t[np.flatnonzero(s > 2)[0]]
    t1, t2 = ilk12(x1), ilk12(x2)
    xc = x1 - (x2-x1)/math.expm1((t1-t2)/B)
    yakin(xc, row["xfit"], "gecikme uyumu")
    model[sl] = B, xc, t1 + B*math.log((x1-xc)/1e-5)

# IX. Örnek zamanı, sürekli zamanda kök araması anlamına gelmez.
hatalar, sayi, asim, cikis = [], 0, 0, 0
print("IX   32 kip ve 1056 T+ içinde örneklenmiş değerler")
print("Kayıt       S tepe    R tepe    İlk S>2    S>2 örneği    Öngörü − ilk (T+)")
test = tablo("test32")
denetle(len({r["name"] for r in test}) == len(test) == 6, "altı başlangıç")
for row in test:
    ad, x, sl = row["name"], float(row["xi"]), int(row["sl"])
    t, s, r = seri(ad)
    j = np.flatnonzero(s > 2)
    sayi += j.size
    asim += int(bool(j.size))
    n = np.count_nonzero((r[:-1] <= .25) & (r[1:] > .25))
    cikis += n
    denetle(n == int(row["out25"]), ad + " R çıkışı")
    yakin(r.max(), row["Rmax"], ad)
    for son in (528, 672, 840, 1056):
        yakin(s[:16*son+1].max(), row[f"peak{son}"], ad)
    B, xc, C = model[sl]
    denetle(bool(j.size) == bool(row["first2"]) == (x > xc), ad + " aşım")
    ilk = hata = "—"
    if j.size:
        t0 = t[j[0]]
        yakin(t0, row["first2"], ad)
        err = C - B*math.log((x-xc)/1e-5) - t0
        sonuc, = [q for q in tablo("delay_results") if q["k"] == "32"
                  and int(q["sl"]) == sl and float(q["xi"]) == x]
        yakin(err, sonuc["error"], ad + " zaman farkı")
        ilk, hata = tr(t0, 4), tr(err)
        hatalar.append(abs(err))
    print(f"{ad}  {tr(s.max()):>8}  {tr(r.max()):>8}  {ilk:>9}   {j.size:>8}        {hata:>10}")
denetle((asim, cikis, sayi) == (3, 2, 9697), "aşım sayıları")
mae = np.mean(hatalar)
yakin(mae, 13.2860264927, "ortalama mutlak hata")
print(f"S>2 görülen {asim}/6 koşuda toplam {sayi} örnek. R>0,25 için {cikis} çıkış.")
print(f"Üç zaman öngörüsünün ortalama mutlak hatası {tr(mae)} T+.")

# İki farklı süre boyunca tepe farkı ve karşıt fazda eşlenmiş başlangıç normu.
k24, k32, ters = [seri(ad, 1200)[1] for ad in ("k24", "k32", "k32matched")]
for son in (1056, 1200):
    a, b, m = [s[:16*son+1].max() for s in (k24, k32, ters)]
    ref, = [r for r in tablo("resolution") if r["ref"] == "k24"
            and r["other"] == "k32" and int(r["end"]) == son]
    yakin(100*(b/a-1), ref["peak_pct"], "24→32")
    print(f"{son} T+   S tepe 24→32   {tr(a)} → {tr(b)}. Karşıt fazda eşlenmiş 32 kip {tr(m)}.")
denetle(abs(k32.max()-8.94006739) < 1e-8 and abs(ters.max()-1.23297334) < 1e-8, "tepeler")
p = {q["name"]: float(q["N0"]) for q in tablo("summary")}
denetle(abs(p["k32"]/p["k32matched"]-1) < 3e-12, "eşlenmiş N0")
print("Kayıt denetimi geçti. Hareket denklemleri bu betikte yeniden çözülmedi.")
