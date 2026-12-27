"""以二項式係數為基底計算氦，並與高斯函數對照。"""
from yao_orbitals.atoms import SINGLET, TRIPLET, binomial_shape, gaussian_shape, helium, helium_hf

for name, shape in (("二項式", binomial_shape), ("高斯", gaussian_shape)):
    print(name)
    print("  同一軌域，5 個函數", round(helium_hf([40857, 11432, 3012, 677, 102], shape=shape), 5))
    print("  單重態 s, sp, spd, spdf", [round(e, 5) for e in helium(SINGLET, h=0.005, shape=shape)])
    print("  三重態 s, sp, spd", [round(e, 5) for e in helium(TRIPLET, h=0.01, rmax=40, triplet=True, shape=shape)])
