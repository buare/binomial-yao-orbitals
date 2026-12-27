"""印出二項式到高斯的收斂表。"""
from yao_orbitals.gaussian import overlap, total_variation

print("| n | 分布的總變差 | s 型重疊 | p 型重疊 | d 型重疊 |\n| --- | --- | --- | --- | --- |")
for n in (2, 6, 10, 14, 50, 200, 1000):
    print(f"| {n} | {total_variation(n):.5f} | {overlap(n, 's'):.6f} | {overlap(n, 'p'):.6f} | {overlap(n, 'd'):.6f} |")
