#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); AN = os.path.dirname(B); ROOT = os.path.dirname(os.path.dirname(AN)); T = os.path.join(B, "tables")
P = pd.read_csv(os.path.join(ROOT, "02_패널", "EXT_canonical_pool_TBD.csv"), encoding="utf-8-sig", dtype={"sigungu_cd": str})
P["rate"] = P.tbd_cases / P.tbd_pop * 1e5
VARS = [c for c in P.columns if c not in ("year", "fbd_region", "sigungu_cd", "tb_notif_sir")]
yrs = list(range(2011, 2025)); rows = []
for v in VARS:
    W = P.pivot(index="fbd_region", columns="year", values=v)
    for r in W.index:
        s = W.loc[r]
        for i, y in enumerate(yrs):
            x = s[y]
            if pd.isna(x): continue
            prv = [t for t in yrs if t < y and not pd.isna(s[t])]; nxt = [t for t in yrs if t > y and not pd.isna(s[t])]
            p = s[prv[-1]] if prv else np.nan; q = s[nxt[0]] if nxt else np.nan
            fl = []
            if prv and nxt and p > 0 and q > 0:
                m = (p + q) / 2
                if x < 0.2 * m or x > 5 * m: fl.append("a_이웃평균0.2/5배")
                if (x >= 3 * p and x >= 3 * q) or (x <= p / 3 and x <= q / 3): fl.append("b_앞뒤둘다3배")
            if prv and p > 0 and (x >= 3 * p or x <= p / 3) and nxt and (q >= 3 * p or q <= p / 3): fl.append("c_3배계단유지")
            if (not prv or not nxt) and (p if prv else q) > 0:
                o = p if prv else q
                if x >= 3 * o or x <= o / 3: fl.append("d_끝단3배")
            if x == 0: fl.append("zero")
            if fl: rows.append(dict(var=v, fbd_region=r, year=y, value=x, prev=p, next=q, flags=";".join(fl)))
J = pd.DataFrame(rows); J.to_csv(os.path.join(T, "G02_cell_jump_flags.csv"), index=False, encoding="utf-8-sig")
print("[G02] 플래그 칸:", len(J)); print(J.groupby("var").flags.apply(lambda s: s.str.split(";").explode().value_counts().to_dict()).to_string()[:3000])
BL = P.pivot(index="fbd_region", columns="year", values="basic_livelihood_rate"); ref = (BL[2020] + BL[2024]) / 2
viol = [(r, y, BL.at[r, y], ref[r]) for r in BL.index for y in (2021, 2022, 2023) if BL.at[r, y] < 0.2 * ref[r] or BL.at[r, y] > 5 * ref[r]]
print("[G04] 수급률 2021–23 규칙 위반 칸:", len(viol), viol[:5])
BD = P[P.fbd_region.str.contains("군위|세종|청주|부천")].sort_values(["fbd_region", "year"])
BD.to_csv(os.path.join(T, "G05_경계변경4곳_전변수_시계열.csv"), index=False, encoding="utf-8-sig")
gw = P[P.fbd_region.str.contains("군위")].set_index("year")
G5 = pd.DataFrame({v: [gw.at[2022, v], gw.at[2023, v], gw.at[2024, v], gw.at[2023, v] / ((gw.at[2022, v] + gw.at[2024, v]) / 2) if (gw.at[2022, v] + gw.at[2024, v]) else np.nan] for v in VARS}, index=["2022", "2023", "2024", "2023/이웃평균"]).T
G5.to_csv(os.path.join(T, "G05_군위2023_전변수.csv"), encoding="utf-8-sig"); print("[G05] 군위 2023/이웃평균 0.67–1.5 밖:\n", G5[(G5["2023/이웃평균"] < 0.67) | (G5["2023/이웃평균"] > 1.5)].round(3).to_string())
print("[G05] 세종 행", int(P.fbd_region.str.contains("세종").sum()), "개(14 기대)")
U = []
for v in VARS:
    g = P.groupby("year")[v]; med = g.median(); wm = P.groupby("year").apply(lambda d: np.average(d[v], weights=d.population))
    jump = (wm / wm.shift()).dropna(); z0 = P[P[v] == 0].groupby("year").size()
    U.append(dict(var=v, min=P[v].min(), median=P[v].median(), max=P[v].max(), wmean_2011=wm.iloc[0], wmean_2024=wm.iloc[-1], max_yoy_ratio=jump.max(), min_yoy_ratio=jump.min(),
                  yoy_break_years=";".join(str(y) for y, r_ in jump.items() if r_ > 1.3 or r_ < 0.77), zero_cells=int((P[v] == 0).sum()), zero_years=";".join(f"{y}:{n}" for y, n in z0.items()), over100=int((P[v] > 100).sum())))
U = pd.DataFrame(U); U.to_csv(os.path.join(T, "G06_단위분모_연도단절.csv"), index=False, encoding="utf-8-sig"); print("[G06]\n", U.round(3).to_string())
J["_cases_eligible"] = False
for idx, r_ in J[J["var"].isin(["tbd_cases", "rate"])].iterrows():
    nb = [v_ for v_ in (r_.prev, r_.next) if not pd.isna(v_)]
    J.at[idx, "_cases_eligible"] = (r_["var"] == "tbd_cases") and len(nb) > 0 and np.mean(nb) >= 10 and "zero" != r_.flags
JC = J[J._cases_eligible]; JC.to_csv(os.path.join(T, "G02b_outcome_jumps.csv"), index=False, encoding="utf-8-sig")
print("[G02b] 결과 급변(이웃 평균 ≥10명) 칸:", len(JC)); print(JC.to_string()[:2000])
J2 = J[~J["var"].isin(["tbd_cases", "rate"])].copy(); J2 = pd.concat([J2, JC.assign(var="tbd_cases")]) if len(JC) else J2
J2.drop(columns=["_cases_eligible"]).to_csv(os.path.join(T, "G02_cell_jump_flags.csv"), index=False, encoding="utf-8-sig")
json.dump(dict(n_flag=int(len(J)), bl_violations=len(viol), cases_jump_cells=int(len(JC))), open(os.path.join(T, "G_summary.json"), "w"))
