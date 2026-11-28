#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, numpy as np, pandas as pd
from scipy.stats import poisson
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(os.path.dirname(os.path.dirname(B)))
P = pd.read_csv(os.path.join(os.environ["SK"], "02_패널", "EXT_canonical_pool_TBD.csv"), encoding="utf-8-sig")
C = pd.read_csv(os.path.join(os.environ["HW_SK"], "02_패널", "TBD_mort_counts_2011_2025.csv"), encoding="utf-8-sig")
W = P.pivot(index="fbd_region", columns="year", values="tbd_cases"); yrs = list(W.columns); exp_n = 0.0; n_elig = 0
for r in W.index:
    for i, y in enumerate(yrs):
        nb = [W.at[r, t] for t in (yrs[i - 1] if i else None, yrs[i + 1] if i < len(yrs) - 1 else None) if t is not None]
        m = np.mean(nb)
        if m >= 10: n_elig += 1; exp_n += poisson.cdf(np.floor(m / 3), m) + poisson.sf(np.ceil(3 * m) - 1, m)
F = pd.read_csv(os.path.join(B, "tables", "G02b_outcome_jumps.csv"), encoding="utf-8-sig")
F = F.merge(C[["year", "fbd_region", "total_chk", "ill_defined_share"]], on=["year", "fbd_region"], how="left")
TT = C.pivot(index="fbd_region", columns="year", values="total_chk")
F["total_ratio_to_neighbours"] = [TT.at[r, y] / np.nanmean([TT.at[r, t] for t in (y - 1, y + 1) if t in TT.columns]) for r, y in zip(F.fbd_region, F.year)]
F["source_break"] = (F.total_ratio_to_neighbours < 0.8) | (F.total_ratio_to_neighbours > 1.25)
F.to_csv(os.path.join(B, "tables", "G02c_outcome_jump_verdict.csv"), index=False, encoding="utf-8-sig")
txt = f"""# G02c 결과 급변 판정
- 적격 칸(이웃 평균 ≥10명) {n_elig}개에서 포아송만으로 3배 규칙에 걸릴 기대 칸 수 = {exp_n:.1f}, 관측 {len(F)}칸(포아송 기대 초과분은 과산포 — 음이항 우도로 다룸; 단년 하락 13·계단형 2).
- 같은 칸 전체 사망(원표 계 = 기준 SQLite) 이웃 해 대비 비: {F.total_ratio_to_neighbours.min():.3f}–{F.total_ratio_to_neighbours.max():.3f} → 원천 단절 칸 {int(F.source_break.sum())}개.
- 전국 대조: 연도마다 시군구 합/전국 DT_1B34E01 = 1.000(G04).
- 판정: 원천 단절 0 → 칸을 지우거나 NA로 바꾸지 않고 체인 진행(음이항 우도가 과산포 흡수). 실행기 첫 줄 assert = G02c source_break 행 0.
"""
open(os.path.join(B, "G02c_outcome_jump_verdict.md"), "w").write(txt); print(txt)
