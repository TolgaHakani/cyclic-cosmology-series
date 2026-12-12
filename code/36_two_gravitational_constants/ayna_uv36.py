"""Makale 36 surum 2 / Paper 36 version 2 — ayna pozitif gerilimli (UV) branda.
Makale 45 (H45, doi:10.5281/zenodo.24969486) aynayi pozitif gerilimli brana, bizi negatif gerilimli
brana yerlestirir. Makale 36'nin bagintilari ayna bukulme orani a ile yazilmisti (a = w, ayna IR).
Ayna UV'de a = 1/w olur. Kararli radyon icin (hafif radyon dali Makale 44 ve 45 ile dislandi):
   G_N(ayna)/G_N(biz) = a^2 = 1/w^2
   T_yerel = x T / a = x T w,   zayif donma ve doteryum darbogazi: iki_g.Yp(x, a)
   1 + z'_rek = 1091 a / x = 1091 / (w x)
   Chandrasekhar/Jeans parcacik sayisi ~ G_N^{-3/2} -> x w^3;  Eddington buyume zamani ~ 1/G_N -> x w^2
Cikti: ayna_uv36_cikti.txt
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from iki_g import Yp

out = []
p = out.append
p("Ayna UV branda (a = 1/w), kararli radyon")
p("  w      G_N(ayna)/G_N(biz)  Chandrasekhar x  Eddington zamani x")
for w in (0.21, 0.25, 0.30, 0.347):
    p(f"  {w:<6} {1/w**2:8.1f}            {w**3:.4f}          {w**2:.3f}")
p("\nAyna helyum kesri Y'(x, a=1/w)  [bizim Y_p = %.3f; Makale 29 (a=1): x=0.2 -> 0.709]" % Yp(1, 1)[0])
for w in (0.21, 0.25, 0.30, 0.347):
    row = []
    for x in (0.1, 0.2, w):
        row.append(f"x={x:.3f}: {Yp(x, 1/w)[0]:.3f}")
    p(f"  w={w:<6} " + "  ".join(row))
p("\nAyna yeniden birlesme 1+z'_rek = 1091/(w x)  (bizimki 1091)")
for w in (0.21, 0.30, 0.347):
    p(f"  w={w}: " + "  ".join(f"x={x:.2f}: z'={1091/(w*x)-1:.0f}" for x in (0.1, 0.2, w)))
open("ayna_uv36_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
