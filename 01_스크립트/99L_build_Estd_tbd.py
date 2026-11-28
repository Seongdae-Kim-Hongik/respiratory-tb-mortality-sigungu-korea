#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, sys, sqlite3, importlib.util, unicodedata, hashlib, json
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
SK = os.environ["SK"]; L = os.environ["L"]; SER = os.path.join(os.environ["HW_SK"], "01_스크립트"); SPAN = os.path.join(os.environ["HW_SK"], "02_패널")
DB = os.environ["DB"]; os.environ.setdefault("ST_FBDZIP", os.path.expanduser("~/sk_popfix"))
def _load(nm, f):
    s = importlib.util.spec_from_file_location(nm, os.path.join(SER, f)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
m38 = _load("m38", "38_build_Estd_all.py"); cw = _load("cw", "40_region_crosswalk.py")
YEARS = list(range(2011, 2025)); SEXES = ["남자", "여자"]; BANDS18 = [f"{lo}-{lo+4}" for lo in range(0, 85, 5)] + ["85+"]
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
base = pd.read_sql("select year, key, fbd_region, sigungu_cd from disease_panel where tag='PERIO'", con); base["fbd_region"] = base.fbd_region.map(NFC); base["key"] = base.key.map(NFC)
assert len(base) == 3206; PKEYS = set(base.key)
C = pd.read_csv(os.path.join(SPAN, "TBD_mort_counts_2011_2025.csv"), encoding="utf-8-sig"); C["fbd_region"] = C.fbd_region.map(NFC)
RY = pd.read_sql('select year, fbd_region, "mort__전체사망_deaths" as total from region_year where year between 2011 and 2025', con); RY["fbd_region"] = RY.fbd_region.map(NFC)
chk = C.merge(RY, on=["year", "fbd_region"], validate="one_to_one"); assert len(chk) == 3435 and (chk.total_chk == chk.total).all(), "원표 계 ≠ 기준 SQLite 전체 사망"
SIDO_HDR = {k for k in cw.SIDO_STD if len(k) >= 3 and (k.endswith("시") or k.endswith("도"))}
FIVE = [f"{lo}-{lo+4}세" for lo in range(0, 85, 5)]; OLD85 = ["85-89세", "90-94세", "95-99세", "100세 이상"]; EXTRA = {("충청북도", "청원군"): "충청북도|청주시"}; rows = []
for y in YEARS:
    d = pd.read_csv(os.path.join(m38.FBDZIP, f"{y}.csv"), encoding="cp949", dtype=str)
    d["행정구역별"] = d["행정구역별"].map(NFC).str.strip(); d["연령별"] = d["연령별"].map(NFC).str.strip()
    for s in SEXES: d[s] = pd.to_numeric(d[s].str.replace(",", ""), errors="coerce")
    sido = None; city = None; blocks = (d["행정구역별"] != d["행정구역별"].shift()).cumsum()
    for _, g in d.groupby(blocks, sort=False):
        nm = g["행정구역별"].iat[0]
        if nm == "전국": continue
        if nm in SIDO_HDR:
            sido = nm; city = None
            if nm != "세종특별자치시": continue
            g = g.drop_duplicates("연령별")
        sg = nm.split("-")[-1]
        if sg.endswith("시"): city = sg
        elif sg.endswith("구") and city is not None and cw.sido_std(sido) not in ("서울시", "부산시", "대구시", "인천시", "광주시", "대전시", "울산시"): continue
        else: city = None
        key = EXTRA.get((cw.sido_std(sido), sg), cw.make_key(sido, sg))
        if key not in PKEYS and key.endswith("군") and key[:-1] + "시" in PKEYS: key = key[:-1] + "시"
        for s in SEXES:
            a = g.set_index("연령별")[s]
            if pd.isna(a.get("계", np.nan)): continue
            f = a.reindex(FIVE); o = a.reindex(OLD85).fillna(0); assert f.notna().all(), (y, nm, s)
            rows.append({"year": y, "sex": s, "key": NFC(key), **{b: f[b + "세"] for b in BANDS18[:-1]}, "85+": o.sum()})
POP = pd.DataFrame(rows).groupby(["year", "key", "sex"], as_index=False).sum(numeric_only=True)
cwk = NFC(base[base.fbd_region == NFC("경상남도창원시")].key.iat[0]); cwn = POP[(POP.key == cwk) & (POP.year == 2023)][BANDS18].sum().sum()
assert abs(cwn - 1009038) < 1, cwn
N = pd.read_csv(os.path.join(os.environ["HW_SK"], "00_원천", "D_사망_인구_암", "DT_1B34E01_national_long.csv"), encoding="utf-8-sig")
CAUSE = "호흡기 결핵 (A15-A16)"; N = N[(N.cause == CAUSE) & (N.item == "사망자수") & N.year.between(2011, 2024)]
def nat_band(a):
    a = a.replace(" ", "")
    if a in ("0세", "1-4세"): return "0-4"
    if a in ("85-89세", "90세이상"): return "85+"
    if a.endswith("세") and "-" in a:
        lo, hi = a[:-1].split("-")
        if int(hi) - int(lo) == 4 and int(lo) <= 80: return f"{lo}-{hi}"
    return None
N["band"] = N.age.map(nat_band)
Z = N[N.sex.isin(SEXES) & N.band.notna()].groupby(["year", "sex", "band"]).value.sum().unstack()[BANDS18]
NATPOP = POP.groupby(["year", "sex"])[BANDS18].sum(); rate = Z / NATPOP
nat_tot = N[(N.sex == "계") & (N.age == "계")].groupby("year").value.sum()
unk = nat_tot - Z.groupby(level="year").sum().sum(1)
ZA = Z.groupby(level="year").sum(); rate_age = ZA / NATPOP.groupby(level="year").sum()
P = base.merge(C[["year", "fbd_region", "tbd_deaths", "ill_defined_share"]], on=["year", "fbd_region"], how="left", validate="one_to_one").rename(columns={"tbd_deaths": "cases"})
assert P.cases.notna().all() and (P.cases >= 0).all()
r = (P.groupby("year").cases.sum() / nat_tot).round(4); assert ((r > 0.99) & (r <= 1.0001)).all(), r
E = np.zeros(len(P)); off = np.zeros(len(P)); PA = np.zeros((len(P), 18)); Esx = np.zeros(len(P))
nat_sex_rate = Z.sum(1) / NATPOP.sum(1)
for s in SEXES:
    X = P[["year", "key"]].merge(POP[POP.sex == s], on=["year", "key"], how="left", validate="one_to_one"); assert X[BANDS18].notna().all().all()
    E += (X[BANDS18].values * rate.xs(s, level="sex").loc[X.year.values].values).sum(1); off += X[BANDS18].values.sum(1); PA += X[BANDS18].values
    Esx += X[BANDS18].values.sum(1) * nat_sex_rate.xs(s, level="sex").loc[X.year.values].values
Eage = (PA * rate_age.loc[P.year.values].values).sum(1)
def resc(v):
    v = pd.Series(v, index=P.index); return v * P.year.map(P.groupby("year").cases.sum()) / v.groupby(P.year).transform("sum")
P["offset"] = off; P["E_std"] = resc(E); P["E_age"] = resc(Eage); P["E_sex"] = resc(Esx); P["E_crude"] = resc(off)
RP = pd.read_sql("select year, fbd_region, population from region_year where year between 2011 and 2024", con); RP["fbd_region"] = RP.fbd_region.map(NFC)
P = P.merge(RP, on=["year", "fbd_region"], validate="one_to_one"); pr = P.offset / P.population
for c in ["E_std", "E_age", "E_sex", "E_crude"]: assert np.allclose(P.groupby("year")[c].sum(), P.groupby("year").cases.sum()) and (P[c] > 0).all(), c
B = pd.read_csv(os.path.join(SPAN, "TBD_Estd25.csv"), encoding="utf-8-sig"); B["fbd_region"] = B.fbd_region.map(NFC); B = B[B.year <= 2024]
Q = P.merge(B[["year", "fbd_region", "cases", "E_std", "offset"]].rename(columns={"cases": "cases_b", "E_std": "E_b", "offset": "off_b"}), on=["year", "fbd_region"], validate="one_to_one")
assert (Q.cases == Q.cases_b).all()
rs = (Q.E_std / Q.E_b); ra = (Q.E_age / Q.E_b); rx = (Q.E_sex / Q.E_b)
G = os.path.join(L, "gate"); os.makedirs(os.path.join(G, "tables"), exist_ok=True)
txt = f"""# G04 E 표준화 축 판정
- 기준 표 = 시리즈 02_패널/TBD_Estd25.csv(E_std, 2011–2024 3,206칸). 이 빌더가 원천(주민등록 성×18연령 인구·DT_1B34E01 전국 율)으로 다시 만든 판과 칸별 비.
- 성×18연령 E / 기준 E: 최소 {rs.min():.6f} · 중앙 {rs.median():.6f} · 최대 {rs.max():.6f}
- 연령만(18구간) E / 기준 E: 최소 {ra.min():.4f} · 중앙 {ra.median():.4f} · 최대 {ra.max():.4f}
- 성별만 E / 기준 E: 최소 {rx.min():.4f} · 중앙 {rx.median():.4f} · 최대 {rx.max():.4f}
- 분모(주민등록 성×연령 합)/기준 SQLite 인구: 최소 {pr.min():.4f} · 최대 {pr.max():.4f}
- 판정: 실제 축 = {'성×18연령(비 1.000000)' if abs(rs - 1).max() < 1e-6 else '확인 필요(비 1 아님)'}. 원고에는 성×18연령으로 쓰고, 연령만 E(sage)·성별만 E(sexE)·조 E(sc)를 민감도로 둔다.
- 전국 연도 합 대조: 시군구 합/전국 {r.min()}–{r.max()}; 전국 연령 미상 사망 연도별 {unk.astype(int).to_dict()}(전국 율 계산에서 제외).
- 연도별 사망: {P.groupby('year').cases.sum().astype(int).to_dict()} · 0칸 {(P.cases == 0).sum()}/3206
"""
open(os.path.join(G, "G04_E_axis_check.md"), "w").write(txt); print(txt)
out = os.path.join(SK, "02_패널", "TBD_Estd3.csv")
P[["year", "fbd_region", "key", "sigungu_cd", "offset", "cases", "E_std", "E_age", "E_sex", "E_crude", "ill_defined_share"]].to_csv(out, index=False, encoding="utf-8-sig")
json.dump({"tbd_deaths_by_year": P.groupby("year").cases.sum().astype(int).to_dict(), "national_by_year": nat_tot.astype(int).to_dict(), "zero_cells": int((P.cases == 0).sum()),
           "total_deaths": int(P.cases.sum()), "sha256": hashlib.sha256(open(out, "rb").read()).hexdigest()}, open(os.path.join(SK, "02_패널", "numbers_tbd_source.json"), "w"), ensure_ascii=False, indent=1, default=int)
print("저장", out, P.shape)
