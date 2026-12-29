"""O ³P 與 O⁺ ⁴S 的 CCSD(T) 總能量，即「放更多格子、更多張圖」。需要另外安裝 pyscf。

    python oxygen_correlation.py aug-cc-pwcvqz      # 全部電子，約 2 分鐘；aug-cc-pwcv5z 約 15 分鐘
    python oxygen_correlation.py unc-cc-pcvqz x2c   # 加入純量相對論（X2C），和同基底不加的結果相減
    python oxygen_correlation.py cc-pvtz frozen     # 固定 1s
    python oxygen_correlation.py cc-pvtz fci        # 固定 1s，所有的圖都放進來（約 1 分鐘）

輸出的欄位和 data/oxygen_correlation.csv 相同，單位 Hartree。
"""
import sys

IRREPS = {0: {"Ag": 4, "B1u": (1, 1), "B2u": (1, 0), "B3u": (1, 0)},
          1: {"Ag": 4, "B1u": (1, 0), "B2u": (1, 0), "B3u": (1, 0)}}


def total(basis, charge, mode=""):
    from pyscf import cc, fci, gto, mcscf, scf
    mol = gto.M(atom="O", charge=charge, spin=2 + charge, basis=basis, symmetry="D2h", verbose=0, max_memory=8000)

    def run(kind, guess=None):
        mf = kind(mol).x2c() if mode == "x2c" else kind(mol)
        mf.irrep_nelec, mf.conv_tol = IRREPS[charge], 1e-11
        mf.kernel(guess)
        assert mf.converged
        return mf

    ro = run(scf.ROHF)
    if mode == "fci":
        ne = (4, 2 - charge)
        cas = mcscf.CASCI(ro, mol.nao - 1, ne)
        cas.fcisolver = fci.direct_spin1_symm.FCI(mol)
        cas.fcisolver.wfnsym = ("B1g", "Au")[charge]
        cas.fcisolver.conv_tol, cas.fcisolver.max_cycle = 1e-9, 60
        return ro.e_tot, cas.kernel()[0]
    u = run(scf.UHF, ro.make_rdm1())
    c = cc.UCCSD(u, frozen=1 if mode == "frozen" else None)
    c.conv_tol, c.max_cycle = 1e-9, 100
    eris = c.ao2mo()                                           # 積分只轉換一次
    c.kernel(eris=eris)
    assert c.converged
    return u.e_tot, c.e_tot + c.ccsd_t(eris=eris)


if __name__ == "__main__":
    basis, mode = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else ""
    (a, b), (c, d) = total(basis, 0, mode), total(basis, 1, mode)
    print(basis, mode, *(f"{x:.6f}" for x in (a, c, b, d)), sep=",")
    print(f"# 游離能：一張圖 {(c - a) * 27.211386245981:.4f} eV，全部 {(d - b) * 27.211386245981:.4f} eV")
