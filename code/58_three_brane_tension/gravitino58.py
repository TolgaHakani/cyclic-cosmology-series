# -*- coding: utf-8 -*-
"""gravitino58.py — İlk ateşte ısıl dengeye giren gravitino: pencere taraması (mertebe tahmini; Makale 55'in formülleri).
Y_3/2 ≈ 4e-3;  Γ ≈ m³/(4 M_P²);  T_boz ≈ 0,5 (Γ M_P)^{1/2};  T_baskın = (4/3) m Y;  D = T_baskın/T_boz (entropi seyreltmesi).
BBN: ömür τ = 1/Γ ≲ 1 s.  LSP (gravitino başına bir tane): Y = (3/4) T_boz/m (yok oluş yok) ya da yok oluşla Y_ann = H/(⟨σv⟩ s) (T_boz'da);
Ω h² = m_LSP min(Y, Y_ann) · 2,74e8 GeV⁻¹ (T_boz < m_LSP/20 ise); T_boz > m_LSP/20 ise LSP yeniden ısıllaşır: Ω h² ≈ 0,12 · 3e-26/⟨σv⟩.  Baryon: seyreltmeden önce gereken η = 6,1e-10 · D."""
import numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
MP = 2.435e18; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def gstar(T): return 10.75 if T < 0.1 else (61.75 if T < 1 else (86.25 if T < 80 else 106.75))
p_("m32 [GeV] :  τ [s] ;  T_boz [GeV] ;  D ;  gereken η_önce ;  ΔN (e-kat bütçesi) ;  Ω h² = 0,12 için m_LSP (yok oluşsuz) ;  Ω h² (m_LSP = 100 GeV / 1 TeV; ⟨σv⟩ = 3e-26 ve 1e-24 cm³/s)")
for m in (2e4, 5e4, 1e5, 1e6, 1e7, 1e8, 1e10, 1e13, 2e15):
    G = m**3/(4*MP**2); tau = 6.582e-25/G; Td = 0.5*np.sqrt(G*MP); Tdom = (4/3)*m*4e-3; D = max(1.0, Tdom/Td); Yd = 0.75*Td/m if D > 1 else 4e-3
    g = gstar(Td); Hd = np.sqrt(np.pi**2*g/90)*Td**2/MP; sd = (2*np.pi**2/45)*g*Td**3; om = []
    for ml in (100.0, 1000.0):
        for sv in (3e-26, 1e-24):
            Ya = Hd/((sv/1.167e-17)*sd); om.append(ml*min(Yd, Ya)*2.74e8 if Td < ml/20 else 0.12*3e-26/sv)
    p_(f"  {m:.0e} : {tau:8.1e} ; {Td:8.1e} ; {D:8.1e} ; {6.1e-10*D:8.1e} ; {-np.log(D)/3:+5.1f} ; {0.12/(Yd*2.74e8):8.1e} GeV ; " + " / ".join(f"{o:.1e}" for o in om))
open(os.path.join(here, "gravitino58_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
